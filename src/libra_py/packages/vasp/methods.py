# *********************************************************************************
# * Copyright (C) 2026 Diana M. Castaneda Bagatella, Dil K. Limbu,
# *                    Farnaz A. Shakib
# *
# * This file is designed for integration with the Libra code
# * (https://github.com/Quantum-Dynamics-Hub/libra-code) and distributed under
# * the terms of the GNU General Public License as published by the Free Software
# * Foundation, either version 3 of the License, or (at your option) any later
# * version.
# *
# * This module is distributed in the hope that it will be useful, but WITHOUT
# * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# * FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# *********************************************************************************
"""
.. module:: methods
   :platform: Unix, Windows
   :synopsis: This module implements functions for interfacing VASP periodic DFT
       calculations with Libra's Non-Adiabatic Molecular Dynamics (NBRA-TSH)
       workflows. It handles all pre-FSSH stages internally so user workflow
       scripts remain minimal: merged AIMD snapshot extraction and single-point
       preparation/SLURM submission (``run_vasp_step2`` with ``istep``, ``fstep``,
       ``max_concurrent``, and ``run_slurm``), condensed single-pass evaluation
       of time-overlap matrices (S_ij), non-adiabatic couplings (NACs), and
       adiabatic vibronic Hamiltonians (H_vib) (``run_vasp_step3`` /
       ``run_vasp_nbra_step2_3``), OUTCAR band indexing, and loading into Libra
       C++ CMATRIX objects.

.. moduleauthor:: Diana M. Castaneda Bagatella, Dil K. Limbu, Farnaz A. Shakib
"""

import glob
import json
import os
import re
import subprocess
import sys
import numpy as np
import scipy.sparse as sp

try:
    from liblibra_core import CMATRIX
    from libra_py import units
    HAS_LIBRA = True
    FS2AU = units.fs2au
    EV2HA = 1.0 / units.au2ev
except ImportError:
    HAS_LIBRA = False
    FS2AU = 41.341374575751
    EV2HA = 1.0 / 27.211386245988


def _check_input(params, default_params, critical_params):
    """Validates required keys and populates defaults in ``params`` in-place."""
    for key in critical_params:
        if key not in params:
            raise KeyError(f"Critical parameter '{key}' is missing from params.")
    for key, val in default_params.items():
        if key not in params:
            params[key] = val
    return params


def _sorted_snap_dirs_with_indices(struct_dir, prefix="snap_", istep=None, fstep=None):
    """Returns numerically sorted ``(index, path)`` pairs matching ``^<prefix><int>$``."""
    pattern = re.compile(rf"^{re.escape(prefix)}(\d+)$")
    matched = []
    for path in glob.glob(os.path.join(glob.escape(struct_dir), f"{prefix}*")):
        if not os.path.isdir(path):
            continue
        m = pattern.match(os.path.basename(path))
        if m:
            idx = int(m.group(1))
            if istep is not None and idx < int(istep):
                continue
            if fstep is not None and idx > int(fstep):
                continue
            matched.append((idx, path))
    matched.sort(key=lambda item: item[0])
    return matched


def _sorted_snap_dirs(struct_dir, prefix="snap_", istep=None, fstep=None):
    """Returns numerically sorted snapshot subdirectories matching ``^<prefix><int>$``."""
    return [
        path
        for _, path in _sorted_snap_dirs_with_indices(
            struct_dir, prefix=prefix, istep=istep, fstep=fstep
        )
    ]


def _close_vaspwfc(wfc):
    """Safely closes the underlying binary WAVECAR file handle in ``pyvaspwfc``."""
    fh = getattr(wfc, "_wfc", None)
    if fh is not None and not fh.closed:
        fh.close()


def snap_dir_name(step, ndigits_pad=3, prefix="snap_"):
    """Formats a snapshot directory name with zero-padded indices."""
    return f"{prefix}{step:0{ndigits_pad}d}"


def discover_structures(base_dir=".", required_file=None):
    """Dynamically discovers structure subdirectories without hardcoded names."""
    if not os.path.isdir(base_dir):
        raise FileNotFoundError(f"Base directory does not exist: {base_dir}")

    structures = []
    for entry in sorted(os.listdir(base_dir)):
        full_path = os.path.join(base_dir, entry)
        if not os.path.isdir(full_path):
            continue
        if required_file is not None:
            pattern = os.path.join(glob.escape(full_path), required_file)
            if not glob.glob(pattern):
                continue
        structures.append(entry)
    return structures


def submit_slurm_job(
    script_path, submit_cmd="sbatch", dependency_job_id=None, export_vars=None
):
    """Submits a SLURM batch script and returns the assigned Job ID."""
    if not os.path.isfile(script_path):
        raise FileNotFoundError(f"SLURM submission script not found: {script_path}")

    cmd = [submit_cmd]
    if os.path.basename(submit_cmd) == "sbatch":
        cmd.append("--parsable")
        if dependency_job_id:
            cmd.append(f"--dependency=afterok:{dependency_job_id}")
        if export_vars:
            pairs = ",".join(f"{k}={v}" for k, v in export_vars.items())
            cmd.append(f"--export=ALL,{pairs}")
    cmd.append(script_path)

    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    if not lines:
        return ""
    return lines[-1].split(";")[0].strip()


def extract_xdatcar_snapshots(params):
    """Extracts nuclear geometries from a VASP ``XDATCAR`` trajectory."""
    try:
        from ase.io import read, write
    except ImportError as exc:
        raise ImportError(
            "ASE is required for extract_xdatcar_snapshots(). "
            "Install it via 'conda install -c conda-forge ase'."
        ) from exc

    critical_params = ["xdatcar_file"]
    default_params = {
        "output_dir": ".",
        "n_snapshots": 1000,
        "istep": None,
        "fstep": None,
        "stride": 1,
        "start_index": None,
        "slice_index": None,
        "ndigits_pad": 3,
        "prefix": "snap_",
    }
    _check_input(params, default_params, critical_params)

    xdatcar_file = params["xdatcar_file"]
    if not os.path.exists(xdatcar_file):
        raise FileNotFoundError(f"XDATCAR file not found: {xdatcar_file}")

    slice_str = params["slice_index"]
    if slice_str is not None:
        start_idx = 0 if params["start_index"] is None else int(params["start_index"])
    elif params["istep"] is not None or params["fstep"] is not None:
        if params["fstep"] is None:
            raise ValueError(
                "Both 'istep' and 'fstep' must be provided when selecting a frame range."
            )
        istep = 0 if params["istep"] is None else int(params["istep"])
        fstep = int(params["fstep"])
        stride = int(params["stride"])
        if istep < 0 or fstep < istep:
            raise ValueError(
                f"Invalid frame range: istep={istep}, fstep={fstep} "
                "(requires 0 <= istep <= fstep)."
            )
        if stride < 1:
            raise ValueError(f"stride must be >= 1 (got {stride}).")
        slice_str = (
            f"{istep}:{fstep + 1}"
            if stride == 1
            else f"{istep}:{fstep + 1}:{stride}"
        )
        start_idx = istep if params["start_index"] is None else int(params["start_index"])
    else:
        slice_str = f"-{int(params['n_snapshots'])}:"
        start_idx = 0 if params["start_index"] is None else int(params["start_index"])

    os.makedirs(params["output_dir"], exist_ok=True)
    trajectory = read(xdatcar_file, index=slice_str)
    if not isinstance(trajectory, list):
        trajectory = [trajectory]
    if len(trajectory) == 0:
        raise ValueError(
            f"No frames matched selection '{slice_str}' in {xdatcar_file}."
        )

    for i, atoms in enumerate(trajectory):
        folder = os.path.join(
            params["output_dir"],
            snap_dir_name(start_idx + i, params["ndigits_pad"], params["prefix"]),
        )
        os.makedirs(folder, exist_ok=True)
        write(os.path.join(folder, "POSCAR"), atoms, format="vasp")

    return len(trajectory)


def generate_kpoints_gamma(output_path="KPOINTS_SP"):
    """Writes a Gamma-point-only VASP ``KPOINTS`` file for NBRA single-point runs."""
    content = (
        "Gamma-point only\n"
        "0\n"
        "Gamma\n"
        "1 1 1\n"
        "0 0 0\n"
    )
    with open(output_path, "w", encoding="utf-8") as fh:
        fh.write(content)
    return output_path


def vasp_input_static(params):
    """Generates a VASP ``INCAR`` file configured for single-point ``WAVECAR`` output."""
    critical_params = []
    default_params = {
        "output_path": "INCAR_SP",
        "template_incar": None,
        "encut": 500,
        "ediff": "1E-06",
        "nelm": 100,
        "ismear": 0,
        "sigma": 0.05,
        "algo": "Normal",
        "ncore": 8,
        "extra_tags": {},
    }
    _check_input(params, default_params, critical_params)

    mandatory_sp_tags = {
        "ISTART": "0",
        "ICHARG": "2",
        "ISYM": "0",
        "IBRION": "-1",
        "NSW": "0",
        "LWAVE": ".TRUE.",
        "LCHARG": ".FALSE.",
    }

    if params["template_incar"] is not None:
        with open(params["template_incar"], "r", encoding="utf-8") as fh:
            lines = fh.readlines()

        all_overrides = {**mandatory_sp_tags, **params["extra_tags"]}
        updated_keys = set()
        new_lines = []
        for line in lines:
            stripped = line.strip()
            replaced = False
            for key, val in all_overrides.items():
                if re.match(rf"^{re.escape(key)}\s*=", stripped, flags=re.IGNORECASE):
                    new_lines.append(f"{key} = {val}\n")
                    updated_keys.add(key)
                    replaced = True
                    break
            if not replaced:
                new_lines.append(line)

        missing_tags = [k for k in all_overrides if k not in updated_keys]
        if missing_tags:
            new_lines.append("\n! --- LIBRA SINGLE-POINT OVERRIDES ---\n")
            for key in missing_tags:
                new_lines.append(f"{key} = {all_overrides[key]}\n")

        with open(params["output_path"], "w", encoding="utf-8") as fh:
            fh.writelines(new_lines)
        return params["output_path"]

    lines = [
        "! Global Parameters\n",
        "ISTART = 0\n",
        "ICHARG = 2\n",
        "LREAL  = Auto\n",
        f"ENCUT  = {params['encut']}\n",
        "PREC   = Normal\n",
        f"ISMEAR = {params['ismear']}\n",
        f"SIGMA  = {params['sigma']}\n",
        "ISYM   = 0\n\n",
        "! Electronic Relaxation\n",
        f"NELM   = {params['nelm']}\n",
        f"EDIFF  = {params['ediff']}\n",
        f"ALGO   = {params['algo']}\n",
        f"NCORE  = {params['ncore']}\n\n",
        "! Single-Point Settings for Libra\n",
        "IBRION = -1\n",
        "NSW    = 0\n",
        "LWAVE  = .TRUE.\n",
        "LCHARG = .FALSE.\n",
    ]

    if params["extra_tags"]:
        lines.append("\n! System-Specific Parameters\n")
        for key, val in params["extra_tags"].items():
            lines.append(f"{key} = {val}\n")

    with open(params["output_path"], "w", encoding="utf-8") as fh:
        fh.writelines(lines)
    return params["output_path"]


def vasp_distribute_slurm(params):
    """Generates (and optionally submits) a throttled SLURM Job Array script."""
    critical_params = [
        "struct_dir",
        "potcar_path",
        "incar_path",
        "kpoints_path",
        "vasp_exe",
    ]
    default_params = {
        "output_script": "submit_sp.sh",
        "job_name": "VASP_SP",
        "istep": 0,
        "fstep": 999,
        "max_concurrent": 20,
        "nodes": 1,
        "ntasks_per_node": 32,
        "mem_per_cpu": "2000M",
        "time_limit": "12:00:00",
        "partition": "general",
        "account": "",
        "qos": "",
        "module_commands": [],
        "mpi_launcher": "mpirun -np $SLURM_NTASKS",
        "ndigits_pad": 3,
        "prefix": "snap_",
        "run_slurm": False,
        "submit_cmd": "sbatch",
    }
    _check_input(params, default_params, critical_params)

    header = [
        "#!/bin/bash\n",
        f"#SBATCH --job-name={params['job_name']}\n",
        f"#SBATCH --array={params['istep']}-{params['fstep']}%{params['max_concurrent']}\n",
        f"#SBATCH --nodes={params['nodes']}\n",
        f"#SBATCH --ntasks-per-node={params['ntasks_per_node']}\n",
        f"#SBATCH --mem-per-cpu={params['mem_per_cpu']}\n",
        f"#SBATCH --time={params['time_limit']}\n",
        f"#SBATCH --partition={params['partition']}\n",
    ]
    if params["account"]:
        header.append(f"#SBATCH --account={params['account']}\n")
    if params["qos"]:
        header.append(f"#SBATCH --qos={params['qos']}\n")

    body = ["\n"]
    for cmd in params["module_commands"]:
        body.append(f"{cmd}\n")

    struct_abs = os.path.abspath(params["struct_dir"])
    potcar_abs = os.path.abspath(params["potcar_path"])
    incar_abs = os.path.abspath(params["incar_path"])
    kpoints_abs = os.path.abspath(params["kpoints_path"])
    pad = int(params["ndigits_pad"])
    prefix = params["prefix"]

    body.extend([
        f'\nSNAP_ID=$(printf "%0{pad}d" $SLURM_ARRAY_TASK_ID)\n',
        f'WORK_DIR="{struct_abs}/{prefix}${{SNAP_ID}}"\n',
        'cd "$WORK_DIR" || exit 1\n\n',
        f'cp "{potcar_abs}" ./POTCAR\n',
        f'cp "{incar_abs}" ./INCAR\n',
        f'cp "{kpoints_abs}" ./KPOINTS\n\n',
        f"{params['mpi_launcher']} {params['vasp_exe']} > vasp.out\n",
    ])

    with open(params["output_script"], "w", encoding="utf-8") as fh:
        fh.writelines(header + body)
    os.chmod(params["output_script"], 0o755)

    if params["run_slurm"]:
        job_id = submit_slurm_job(
            params["output_script"], submit_cmd=params["submit_cmd"]
        )
        params["job_id"] = job_id
        print(
            f"[VASP-Libra] Submitted SLURM Job Array '{params['job_name']}' "
            f"({params['output_script']}) -> Job ID: {job_id}"
        )
    else:
        params["job_id"] = None

    return params["output_script"]


def run_vasp_step2(params):
    """Unified Step 2 driver: extracts AIMD snapshots, prepares VASP SP inputs, and submits SLURM."""
    critical_params = ["aimd_dir", "vasp_exe", "istep", "fstep"]
    default_params = {
        "work_dir": ".",
        "structures": None,
        "stride": 1,
        "start_index": None,
        "ndigits_pad": 3,
        "prefix": "snap_",
        "kpoints_path": None,
        "xdatcar_name": "XDATCAR",
        "potcar_name": "POTCAR",
        "check_potcar": True,
        "template_incar": None,
        "encut": 500,
        "ediff": "1E-06",
        "nelm": 100,
        "ismear": 0,
        "sigma": 0.05,
        "algo": "Normal",
        "ncore": 8,
        "extra_tags": {},
        "max_concurrent": 20,
        "nodes": 1,
        "ntasks_per_node": 32,
        "mem_per_cpu": "2000M",
        "time_limit": "12:00:00",
        "partition": "general",
        "account": "",
        "qos": "",
        "module_commands": [],
        "mpi_launcher": "mpirun -np $SLURM_NTASKS",
        "run_slurm": False,
        "submit_cmd": "sbatch",
    }
    _check_input(params, default_params, critical_params)

    istep = int(params["istep"])
    fstep = int(params["fstep"])
    stride = int(params["stride"])
    if istep < 0 or fstep < istep:
        raise ValueError(
            f"Invalid frame range: istep={istep}, fstep={fstep} (requires 0 <= istep <= fstep)."
        )
    if stride < 1:
        raise ValueError(f"stride must be >= 1 (got {stride}).")

    aimd_dir = os.path.abspath(params["aimd_dir"])
    work_dir = os.path.abspath(params["work_dir"])
    os.makedirs(work_dir, exist_ok=True)

    structures = params["structures"] or discover_structures(
        aimd_dir, required_file=params["xdatcar_name"]
    )
    if not structures:
        raise RuntimeError(
            f"No structure subdirectories with '{params['xdatcar_name']}' found in {aimd_dir}."
        )

    kpoints_path = params["kpoints_path"] or os.path.join(work_dir, "KPOINTS_SP")
    generate_kpoints_gamma(kpoints_path)
    print(f"[Step 2] Structures: {structures} | KPOINTS: {kpoints_path}")

    results = {}
    for struct in structures:
        xdatcar_file = os.path.join(aimd_dir, struct, params["xdatcar_name"])
        potcar_file = os.path.join(aimd_dir, struct, params["potcar_name"])
        if params["check_potcar"] and not os.path.isfile(potcar_file):
            raise FileNotFoundError(f"POTCAR file not found for {struct}: {potcar_file}")

        struct_dir = os.path.join(work_dir, struct)
        n_snaps = extract_xdatcar_snapshots({
            "xdatcar_file": xdatcar_file,
            "output_dir": struct_dir,
            "istep": istep,
            "fstep": fstep,
            "stride": stride,
            "start_index": params["start_index"],
            "ndigits_pad": params["ndigits_pad"],
            "prefix": params["prefix"],
        })

        start_idx = istep if params["start_index"] is None else int(params["start_index"])
        end_idx = start_idx + n_snaps - 1
        first_lbl = snap_dir_name(start_idx, params["ndigits_pad"], params["prefix"])
        last_lbl = snap_dir_name(end_idx, params["ndigits_pad"], params["prefix"])

        extra = params["extra_tags"]
        if isinstance(extra, dict) and struct in extra and isinstance(extra[struct], dict):
            struct_extra = extra[struct]
        else:
            struct_extra = extra

        incar_path = os.path.join(work_dir, f"INCAR_{struct}")
        vasp_input_static({
            "output_path": incar_path,
            "template_incar": params["template_incar"],
            "encut": params["encut"],
            "ediff": params["ediff"],
            "nelm": params["nelm"],
            "ismear": params["ismear"],
            "sigma": params["sigma"],
            "algo": params["algo"],
            "ncore": params["ncore"],
            "extra_tags": struct_extra,
        })

        slurm_params = {
            "struct_dir": struct_dir,
            "potcar_path": potcar_file,
            "incar_path": incar_path,
            "kpoints_path": kpoints_path,
            "vasp_exe": params["vasp_exe"],
            "output_script": os.path.join(work_dir, f"submit_sp_{struct}.sh"),
            "job_name": f"SP_{struct}",
            "istep": start_idx,
            "fstep": end_idx,
            "max_concurrent": params["max_concurrent"],
            "nodes": params["nodes"],
            "ntasks_per_node": params["ntasks_per_node"],
            "mem_per_cpu": params["mem_per_cpu"],
            "time_limit": params["time_limit"],
            "partition": params["partition"],
            "account": params["account"],
            "qos": params["qos"],
            "module_commands": params["module_commands"],
            "mpi_launcher": params["mpi_launcher"],
            "ndigits_pad": params["ndigits_pad"],
            "prefix": params["prefix"],
            "run_slurm": params["run_slurm"],
            "submit_cmd": params["submit_cmd"],
        }
        script_path = vasp_distribute_slurm(slurm_params)

        print(
            f"[Step 2] {struct}: extracted {n_snaps} snapshots ({first_lbl} .. {last_lbl}), "
            f"generated {os.path.basename(incar_path)} & {os.path.basename(script_path)} "
            f"(array={start_idx}-{end_idx}%{params['max_concurrent']}, run_slurm={params['run_slurm']})"
        )

        results[struct] = {
            "n_snapshots": n_snaps,
            "istep": start_idx,
            "fstep": end_idx,
            "struct_dir": struct_dir,
            "incar": incar_path,
            "kpoints": kpoints_path,
            "slurm_script": script_path,
            "job_id": slurm_params["job_id"],
        }

    return results


def verify_wavecars(
    struct_dir,
    expected_count=None,
    prefix="snap_",
    istep=None,
    fstep=None,
    ndigits_pad=3,
):
    """Verifies that ``WAVECAR`` files exist and are non-empty across snapshots."""
    valid_count = 0
    missing = []

    if istep is not None and fstep is not None:
        istep_i, fstep_i = int(istep), int(fstep)
        if fstep_i < istep_i:
            raise ValueError(f"fstep ({fstep_i}) must be >= istep ({istep_i}).")
        found_map = dict(
            _sorted_snap_dirs_with_indices(
                struct_dir, prefix=prefix, istep=istep_i, fstep=fstep_i
            )
        )
        for idx in range(istep_i, fstep_i + 1):
            sdir = found_map.get(idx)
            wfc_path = os.path.join(sdir, "WAVECAR") if sdir is not None else ""
            if sdir is not None and os.path.isfile(wfc_path) and os.path.getsize(wfc_path) > 0:
                valid_count += 1
            else:
                missing.append(
                    snap_dir_name(idx, ndigits_pad=ndigits_pad, prefix=prefix)
                )
        exp = (fstep_i - istep_i + 1) if expected_count is None else expected_count
    else:
        snap_dirs = _sorted_snap_dirs(
            struct_dir, prefix=prefix, istep=istep, fstep=fstep
        )
        for sdir in snap_dirs:
            wfc_path = os.path.join(sdir, "WAVECAR")
            if os.path.isfile(wfc_path) and os.path.getsize(wfc_path) > 0:
                valid_count += 1
            else:
                missing.append(os.path.basename(sdir))
        exp = expected_count

    if exp is not None and valid_count != exp:
        print(
            f"[WARNING] {struct_dir}: found {valid_count}/{exp} "
            f"valid WAVECAR files. Missing/empty: {len(missing)}"
        )
    return valid_count, missing


def _read_single_wavecar_slice(wfc, bmin, bmax, ispin=1, ikpt=1, norm_wfc=False):
    """Reads eigenvalues and plane-wave coefficients for ``[bmin, bmax]`` once."""
    if ispin < 1 or ispin > wfc._nspin:
        raise ValueError(
            f"Requested ispin={ispin} is out of range for WAVECAR with _nspin={wfc._nspin}."
        )
    if ikpt < 1 or ikpt > wfc._nkpts:
        raise ValueError(
            f"Requested ikpt={ikpt} is out of range for WAVECAR with _nkpts={wfc._nkpts}."
        )
    if bmin < 1 or bmax > wfc._nbands or bmin > bmax:
        raise ValueError(
            f"Invalid active band window [{bmin}, {bmax}] for WAVECAR with _nbands={wfc._nbands}."
        )

    bands = range(bmin, bmax + 1)
    energies = np.array(
        [wfc._bands[ispin - 1][ikpt - 1][b - 1] for b in bands], dtype=np.float64
    )
    coeffs = [
        wfc.readBandCoeff(ispin=ispin, ikpt=ikpt, iband=b, norm=norm_wfc)
        for b in bands
    ]
    return energies, coeffs


def _compute_overlap_from_coeffs(coeffs_t0, coeffs_t1):
    """Evaluates S_ij = <Psi_i(t) | Psi_j(t+dt)> using BLAS matrix multiplication."""
    n_states = len(coeffs_t0)
    lengths_0 = {len(c) for c in coeffs_t0}
    lengths_1 = {len(c) for c in coeffs_t1}

    if len(lengths_0) == 1 and lengths_0 == lengths_1:
        C0 = np.vstack(coeffs_t0)
        C1 = np.vstack(coeffs_t1)
        return np.conj(C0) @ C1.T

    print(
        "[WARNING] Plane-wave vector lengths differ between consecutive snapshots "
        "(expected identical G-grid for constant-volume NVT). Falling back to truncated vdot."
    )
    S_ij = np.zeros((n_states, n_states), dtype=np.complex128)
    for i in range(n_states):
        c0 = coeffs_t0[i]
        for j in range(n_states):
            c1 = coeffs_t1[j]
            min_len = min(len(c0), len(c1))
            S_ij[i, j] = np.vdot(c0[:min_len], c1[:min_len])
    return S_ij


def read_vasp_energies_and_overlaps(
    wfc_t0, wfc_t1, bmin, bmax, ispin=1, ikpt=1, norm_wfc=False
):
    """Computes Kohn-Sham eigenvalues and time-overlap matrix S_ij in memory."""
    E_t0, coeffs_t0 = _read_single_wavecar_slice(
        wfc_t0, bmin, bmax, ispin=ispin, ikpt=ikpt, norm_wfc=norm_wfc
    )
    E_t1, coeffs_t1 = _read_single_wavecar_slice(
        wfc_t1, bmin, bmax, ispin=ispin, ikpt=ikpt, norm_wfc=norm_wfc
    )
    S_ij = _compute_overlap_from_coeffs(coeffs_t0, coeffs_t1)
    return E_t0, E_t1, S_ij


def compute_nac_and_hvib(E_t0, E_t1, S_ij, dt_fs):
    """Builds the anti-Hermitian NAC matrix and Hermitian vibronic Hamiltonian."""
    dt_au = float(dt_fs) * FS2AU
    E_mid_ha = 0.5 * (E_t0 + E_t1) * EV2HA

    NAC = (S_ij - np.conj(S_ij.T)) / (2.0 * dt_au)
    H_vib = -1j * NAC
    np.fill_diagonal(H_vib, E_mid_ha)
    np.fill_diagonal(NAC, 0.0 + 0.0j)

    return NAC, H_vib


def run_vasp_nbra_step2_3(params):
    """Condensed single-pass NBRA Step 2 + Step 3 driver for VASP ``WAVECAR``s."""
    critical_params = ["struct_dir", "bmin", "bmax"]
    default_params = {
        "istep": None,
        "fstep": None,
        "dt": 1.0,
        "ispin": 1,
        "ikpt": 1,
        "lgamma": False,
        "norm_wfc": False,
        "res_dir": None,
        "pyvaspwfc_path": None,
        "save_ascii": True,
        "save_npz": False,
        "prefix": "snap_",
        "print_freq": 10,
    }
    _check_input(params, default_params, critical_params)

    if params["pyvaspwfc_path"] is not None:
        if params["pyvaspwfc_path"] not in sys.path:
            sys.path.append(params["pyvaspwfc_path"])

    try:
        from vaspwfc import vaspwfc
    except ImportError as exc:
        raise ImportError(
            "pyvaspwfc is required for run_vasp_nbra_step2_3(). "
            "Clone https://github.com/QijingZheng/pyvaspwfc and provide "
            "'pyvaspwfc_path' in params."
        ) from exc

    struct_dir = params["struct_dir"]
    res_dir = params["res_dir"] or os.path.join(struct_dir, "res")
    os.makedirs(res_dir, exist_ok=True)

    istep_req = None if params["istep"] is None else int(params["istep"])
    fstep_req = None if params["fstep"] is None else int(params["fstep"])
    if istep_req is not None and fstep_req is not None and fstep_req <= istep_req:
        raise ValueError(
            f"fstep ({fstep_req}) must be strictly greater than istep ({istep_req}) "
            "so at least one adjacent snapshot pair exists."
        )

    snap_items = _sorted_snap_dirs_with_indices(
        struct_dir, prefix=params["prefix"], istep=istep_req, fstep=fstep_req
    )
    if len(snap_items) < 2:
        raise RuntimeError(
            f"At least 2 snapshot directories are required in {struct_dir} "
            f"(requested range: istep={istep_req}, fstep={fstep_req})."
        )

    snap_indices = [idx for idx, _ in snap_items]
    snap_dirs = [path for _, path in snap_items]

    if istep_req is not None and snap_indices[0] != istep_req:
        raise RuntimeError(
            f"Requested istep={istep_req} not found in {struct_dir} "
            f"(first available index in range: {snap_indices[0]})."
        )
    if fstep_req is not None and snap_indices[-1] != fstep_req:
        raise RuntimeError(
            f"Requested fstep={fstep_req} not found in {struct_dir} "
            f"(last available index in range: {snap_indices[-1]})."
        )
    for k in range(len(snap_indices) - 1):
        if snap_indices[k + 1] != snap_indices[k] + 1:
            raise RuntimeError(
                f"Non-contiguous snapshot directories in {struct_dir}: "
                f"missing snapshot(s) between {snap_indices[k]} and {snap_indices[k + 1]}."
            )

    num_steps = len(snap_dirs) - 1
    bmin = int(params["bmin"])
    bmax_req = int(params["bmax"])
    ispin = int(params["ispin"])
    ikpt = int(params["ikpt"])
    lgamma = bool(params["lgamma"])
    norm_wfc = bool(params["norm_wfc"])

    wfc_0 = vaspwfc(os.path.join(snap_dirs[0], "WAVECAR"), lgamma=lgamma)
    try:
        bmax = min(bmax_req, wfc_0._nbands)
        n_states = bmax - bmin + 1
        print(
            f"[VASP-Libra] Snapshots {snap_indices[0]}..{snap_indices[-1]} | "
            f"Active window: bands {bmin}..{bmax} "
            f"(NSTATES = {n_states}, NSTEPS = {num_steps}, lgamma = {lgamma}, norm_wfc = {norm_wfc})"
        )
        E_prev, coeffs_prev = _read_single_wavecar_slice(
            wfc_0, bmin, bmax, ispin=ispin, ikpt=ikpt, norm_wfc=norm_wfc
        )
    finally:
        _close_vaspwfc(wfc_0)

    for i in range(num_steps):
        step_idx = snap_indices[i]
        next_idx = snap_indices[i + 1]

        wfc_next = vaspwfc(os.path.join(snap_dirs[i + 1], "WAVECAR"), lgamma=lgamma)
        try:
            E_next, coeffs_next = _read_single_wavecar_slice(
                wfc_next, bmin, bmax, ispin=ispin, ikpt=ikpt, norm_wfc=norm_wfc
            )
        finally:
            _close_vaspwfc(wfc_next)

        S_ij = _compute_overlap_from_coeffs(coeffs_prev, coeffs_next)
        _, H_vib = compute_nac_and_hvib(E_prev, E_next, S_ij, params["dt"])

        if params["save_ascii"]:
            np.savetxt(os.path.join(res_dir, f"E_{step_idx}.txt"), E_prev, fmt="%18.10e")
            if i == num_steps - 1:
                np.savetxt(
                    os.path.join(res_dir, f"E_{next_idx}.txt"), E_next, fmt="%18.10e"
                )
            np.savetxt(
                os.path.join(res_dir, f"S_{step_idx}_{next_idx}_re"),
                S_ij.real,
                fmt="%18.10e",
            )
            np.savetxt(
                os.path.join(res_dir, f"S_{step_idx}_{next_idx}_im"),
                S_ij.imag,
                fmt="%18.10e",
            )
            np.savetxt(
                os.path.join(res_dir, f"hvib_{step_idx}_re"),
                H_vib.real,
                fmt="%18.10e",
            )
            np.savetxt(
                os.path.join(res_dir, f"hvib_{step_idx}_im"),
                H_vib.imag,
                fmt="%18.10e",
            )

        if params["save_npz"]:
            sp.save_npz(
                os.path.join(res_dir, f"St_ks_{step_idx}.npz"), sp.csc_matrix(S_ij)
            )
            sp.save_npz(
                os.path.join(res_dir, f"Hvib_ks_{step_idx}.npz"), sp.csc_matrix(H_vib)
            )

        E_prev, coeffs_prev = E_next, coeffs_next

        if params["print_freq"] > 0 and (
            i % params["print_freq"] == 0 or i == num_steps - 1
        ):
            print(f"  Processed step {i + 1}/{num_steps} (pair {step_idx} -> {next_idx})")

    return {
        "istep": snap_indices[0],
        "fstep": snap_indices[-1],
        "nsteps": num_steps,
        "nstates": n_states,
        "bmin": bmin,
        "bmax": bmax,
        "res_dir": res_dir,
    }


def run_vasp_step3(params):
    """High-level Step 3 driver handling WAVECAR checks, OUTCAR indexing, NACs/Hvib, and verification."""
    critical_params = []
    default_params = {
        "work_dir": ".",
        "structures": None,
        "istep": None,
        "fstep": None,
        "bmin": None,
        "bmax": None,
        "vbm_minus": 5,
        "vbm_plus": 15,
        "dt": 1.0,
        "ispin": 1,
        "ikpt": 1,
        "lgamma": False,
        "norm_wfc": False,
        "res_dir": None,
        "pyvaspwfc_path": None,
        "save_ascii": True,
        "save_npz": True,
        "prefix": "snap_",
        "ndigits_pad": 3,
        "print_freq": 10,
        "save_metadata": True,
    }
    _check_input(params, default_params, critical_params)

    work_dir = os.path.abspath(params["work_dir"])
    structures = params["structures"] or discover_structures(
        work_dir, required_file=f"{params['prefix']}*"
    )
    if not structures:
        raise RuntimeError(
            f"No structure subdirectories with '{params['prefix']}*' found in {work_dir}."
        )

    print(f"[Step 3] Discovered structures: {structures}")
    results = {}

    for struct in structures:
        struct_dir = os.path.join(work_dir, struct)
        istep = params["istep"]
        fstep = params["fstep"]

        valid, missing = verify_wavecars(
            struct_dir,
            prefix=params["prefix"],
            istep=istep,
            fstep=fstep,
            ndigits_pad=params["ndigits_pad"],
        )
        print(f"[Step 3] {struct}: valid WAVECARs = {valid}, missing = {missing}")
        if valid < 2 or missing:
            raise RuntimeError(
                f"Incomplete WAVECARs for {struct} (range {istep}..{fstep}): missing {missing}"
            )

        snap_items = _sorted_snap_dirs_with_indices(
            struct_dir, prefix=params["prefix"], istep=istep, fstep=fstep
        )
        first_snap_dir = snap_items[0][1]
        outcar_0 = os.path.join(first_snap_dir, "OUTCAR")

        info = None
        vbm = None
        if os.path.isfile(outcar_0):
            info = read_vasp_outcar_info(
                outcar_0, ispin=params["ispin"], ikpt=params["ikpt"]
            )
            vbm = info["vbm_band_occ"] or info["vbm_band_closed_shell"]

        if params["bmin"] is not None and params["bmax"] is not None:
            bmin = int(params["bmin"])
            bmax = int(params["bmax"])
        else:
            if info is None or vbm is None or not info["bands"]:
                raise RuntimeError(
                    f"Cannot auto-detect active window for {struct}: "
                    "OUTCAR missing or incomplete. Please provide explicit 'bmin' and 'bmax'."
                )
            max_band = info["bands"][-1]["band"]
            bmin = (
                int(params["bmin"])
                if params["bmin"] is not None
                else max(1, vbm - int(params["vbm_minus"]))
            )
            bmax = (
                int(params["bmax"])
                if params["bmax"] is not None
                else min(max_band, vbm + int(params["vbm_plus"]))
            )

        if info is not None:
            print(
                f"[Step 3] {struct} OUTCAR: NELECT={info['nelect']} | "
                f"ISPIN={info['ispin_outcar']} | VBM={vbm} | "
                f"Active window=[{bmin}, {bmax}] ({bmax - bmin + 1} states)"
            )

        res_dir = (
            params["res_dir"]
            if (params["res_dir"] is not None and len(structures) == 1)
            else os.path.join(struct_dir, "res")
        )
        summary = run_vasp_nbra_step2_3({
            "struct_dir": struct_dir,
            "bmin": bmin,
            "bmax": bmax,
            "istep": istep,
            "fstep": fstep,
            "dt": params["dt"],
            "ispin": params["ispin"],
            "ikpt": params["ikpt"],
            "lgamma": params["lgamma"],
            "norm_wfc": params["norm_wfc"],
            "res_dir": res_dir,
            "pyvaspwfc_path": params["pyvaspwfc_path"],
            "save_ascii": params["save_ascii"],
            "save_npz": params["save_npz"],
            "prefix": params["prefix"],
            "print_freq": params["print_freq"],
        })

        if params["save_ascii"]:
            n_re, n_im = verify_hvib_files(
                summary["res_dir"],
                expected_steps=summary["nsteps"],
                fmt="ascii",
                istep=summary["istep"],
                fstep=summary["fstep"],
            )
            print(f"[Step 3] {struct}: verified ASCII hvib = ({n_re}, {n_im})")
        if params["save_npz"]:
            n_npz, _ = verify_hvib_files(
                summary["res_dir"],
                expected_steps=summary["nsteps"],
                fmt="npz",
                istep=summary["istep"],
                fstep=summary["fstep"],
            )
            print(f"[Step 3] {struct}: verified NPZ Hvib = {n_npz}")

        meta = {
            "struct": struct,
            "istep": summary["istep"],
            "fstep": summary["fstep"],
            "nelect": info["nelect"] if info is not None else None,
            "ispin": info["ispin_outcar"] if info is not None else params["ispin"],
            "vbm_band": vbm,
            "cbm_band": (vbm + 1) if vbm is not None else None,
            "bmin": summary["bmin"],
            "bmax": summary["bmax"],
            "nstates": summary["nstates"],
            "nsteps": summary["nsteps"],
            "dt_fs": float(params["dt"]),
            "res_dir": summary["res_dir"],
        }
        if params["save_metadata"]:
            meta_path = os.path.join(summary["res_dir"], "active_space_info.json")
            with open(meta_path, "w", encoding="utf-8") as fh:
                json.dump(meta, fh, indent=2)
            meta["metadata_file"] = meta_path

        print(f"[Step 3] Completed successfully for {struct}: {summary}")
        results[struct] = meta

    return results


def read_vasp_outcar_info(outcar_file, bmin=None, bmax=None, ispin=1, ikpt=1):
    """Parses VASP ``OUTCAR`` to extract ``NELECT``, ``ISPIN``, VBM, and band occupations."""
    if not os.path.isfile(outcar_file):
        raise FileNotFoundError(f"OUTCAR file not found: {outcar_file}")

    nelect = None
    ispin_outcar = 1
    current_spin = 1
    current_kpt = None
    in_band_block = False

    all_blocks = {}
    current_entries = []

    with open(outcar_file, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if nelect is None and "NELECT" in line:
                match = re.search(r"NELECT\s*=\s*([0-9.+-Ee]+)", line)
                if match:
                    nelect = float(match.group(1))
            if "ISPIN" in line:
                m_sp = re.search(r"ISPIN\s*=\s*(\d+)", line)
                if m_sp:
                    ispin_outcar = int(m_sp.group(1))

            m_spin = re.search(r"spin component\s+(\d+)", line)
            if m_spin:
                current_spin = int(m_spin.group(1))
                in_band_block = False
                continue

            m_kpt = re.search(r"k-point\s+(\d+)\s*:", line)
            if m_kpt:
                current_kpt = int(m_kpt.group(1))
                in_band_block = False
                continue

            if "band No." in line and "band energies" in line and "occupation" in line:
                in_band_block = True
                current_entries = []
                continue

            if in_band_block:
                parts = line.split()
                if len(parts) == 3:
                    try:
                        current_entries.append({
                            "band": int(parts[0]),
                            "energy_ev": float(parts[1]),
                            "occupation": float(parts[2]),
                        })
                        continue
                    except ValueError:
                        pass
                in_band_block = False
                if current_kpt is not None and current_entries:
                    all_blocks[(current_spin, current_kpt)] = current_entries

    if in_band_block and current_kpt is not None and current_entries:
        all_blocks[(current_spin, current_kpt)] = current_entries

    selected = all_blocks.get((int(ispin), int(ikpt)), [])
    occ_threshold = 0.5 if ispin_outcar == 2 else 1.0
    occupied = [b["band"] for b in selected if b["occupation"] >= occ_threshold]
    vbm_band_occ = max(occupied) if occupied else None

    filtered = []
    for entry in selected:
        b_idx = entry["band"]
        if (bmin is None or b_idx >= bmin) and (bmax is None or b_idx <= bmax):
            item = dict(entry)
            if bmin is not None:
                item["libra_index"] = b_idx - bmin
            filtered.append(item)

    vbm_closed = int(round(nelect / 2.0)) if nelect is not None else None
    return {
        "nelect": nelect,
        "ispin_outcar": ispin_outcar,
        "vbm_band_closed_shell": vbm_closed,
        "vbm_band_occ": vbm_band_occ,
        "bands": filtered,
    }


def verify_hvib_files(res_dir, expected_steps=None, fmt="auto", istep=None, fstep=None):
    """Verifies that all vibronic Hamiltonian files were generated in ``res_dir``."""
    if istep is not None and fstep is not None:
        istep_i, fstep_i = int(istep), int(fstep)
        if fstep_i <= istep_i:
            raise ValueError(f"fstep ({fstep_i}) must be > istep ({istep_i}).")
        step_range = range(istep_i, fstep_i)
        n_re = sum(
            os.path.isfile(os.path.join(res_dir, f"hvib_{i}_re")) for i in step_range
        )
        n_im = sum(
            os.path.isfile(os.path.join(res_dir, f"hvib_{i}_im")) for i in step_range
        )
        n_npz = sum(
            os.path.isfile(os.path.join(res_dir, f"Hvib_ks_{i}.npz")) for i in step_range
        )
        exp = (fstep_i - istep_i) if expected_steps is None else expected_steps
    else:
        n_re = len(glob.glob(os.path.join(glob.escape(res_dir), "hvib_*_re")))
        n_im = len(glob.glob(os.path.join(glob.escape(res_dir), "hvib_*_im")))
        n_npz = len(glob.glob(os.path.join(glob.escape(res_dir), "Hvib_ks_*.npz")))
        exp = expected_steps

    use_npz = (fmt == "npz") or (fmt == "auto" and n_re == 0 and n_npz > 0)
    if use_npz:
        if exp is not None and n_npz != exp:
            print(
                f"[WARNING] {res_dir}: found {n_npz} Hvib_ks_*.npz files "
                f"(expected {exp})."
            )
        return n_npz, n_npz

    if exp is not None and (n_re != exp or n_im != exp):
        print(
            f"[WARNING] {res_dir}: found {n_re} real and {n_im} imag hvib files "
            f"(expected {exp})."
        )
    return n_re, n_im


def load_vasp_matrices_for_libra(params):
    """Loads VASP-derived matrices into native Libra C++ ``CMATRIX`` lists."""
    if not HAS_LIBRA:
        raise ImportError(
            "liblibra_core is required to construct CMATRIX objects. "
            "Activate your Libra conda environment and export PYTHONPATH to libra/_build/src."
        )

    critical_params = ["res_dir", "fstep"]
    default_params = {"istep": 0, "nstates": None, "format": "auto"}
    _check_input(params, default_params, critical_params)

    res_dir = params["res_dir"]
    istep = int(params["istep"])
    fstep = int(params["fstep"])
    nsteps = fstep - istep
    if nsteps <= 0:
        raise ValueError(f"fstep ({fstep}) must be strictly greater than istep ({istep}).")

    fmt = params["format"].lower()
    has_ascii = os.path.isfile(os.path.join(res_dir, f"hvib_{istep}_re"))
    has_npz = os.path.isfile(os.path.join(res_dir, f"Hvib_ks_{istep}.npz"))

    if fmt == "auto":
        if has_ascii:
            fmt = "ascii"
        elif has_npz:
            fmt = "npz"
        else:
            raise FileNotFoundError(
                f"Neither ASCII (hvib_{istep}_re) nor NPZ (Hvib_ks_{istep}.npz) "
                f"files found in {res_dir}."
            )

    if fmt == "npz":
        sample_hvib = sp.load_npz(os.path.join(res_dir, f"Hvib_ks_{istep}.npz")).toarray()
        max_nstates = sample_hvib.shape[0]
    else:
        sample_e = np.atleast_1d(np.loadtxt(os.path.join(res_dir, f"E_{istep}.txt")))
        max_nstates = len(sample_e)

    nstates = (
        max_nstates
        if params["nstates"] is None
        else min(int(params["nstates"]), max_nstates)
    )

    St_adi, Ham_adi, Hvib_adi, NAC_adi, Basis_transform = [], [], [], [], []

    for i in range(istep, fstep):
        if fmt == "npz":
            hvib_arr = sp.load_npz(
                os.path.join(res_dir, f"Hvib_ks_{i}.npz")
            ).toarray()[:nstates, :nstates]
            st_arr = sp.load_npz(
                os.path.join(res_dir, f"St_ks_{i}.npz")
            ).toarray()[:nstates, :nstates]
            E_mid_ha = np.real(np.diag(hvib_arr))
        else:
            E_t0 = np.atleast_1d(np.loadtxt(os.path.join(res_dir, f"E_{i}.txt")))[:nstates]
            E_t1 = np.atleast_1d(np.loadtxt(os.path.join(res_dir, f"E_{i + 1}.txt")))[:nstates]
            E_mid_ha = 0.5 * (E_t0 + E_t1) * EV2HA

            hvib_re = np.atleast_2d(np.loadtxt(os.path.join(res_dir, f"hvib_{i}_re")))[:nstates, :nstates]
            hvib_im = np.atleast_2d(np.loadtxt(os.path.join(res_dir, f"hvib_{i}_im")))[:nstates, :nstates]
            hvib_arr = hvib_re + 1j * hvib_im

            S_re = np.atleast_2d(np.loadtxt(os.path.join(res_dir, f"S_{i}_{i + 1}_re")))[:nstates, :nstates]
            S_im = np.atleast_2d(np.loadtxt(os.path.join(res_dir, f"S_{i}_{i + 1}_im")))[:nstates, :nstates]
            st_arr = S_re + 1j * S_im

        ham = CMATRIX(nstates, nstates)
        hvib = CMATRIX(nstates, nstates)
        nac = CMATRIX(nstates, nstates)
        st = CMATRIX(nstates, nstates)

        for a in range(nstates):
            ham.set(a, a, complex(float(E_mid_ha[a]), 0.0))
            for b in range(nstates):
                val = complex(hvib_arr[a, b])
                hvib.set(a, b, val)
                if a != b:
                    nac.set(a, b, val * 1j)
                else:
                    nac.set(a, b, 0.0 + 0.0j)
                st.set(a, b, complex(st_arr[a, b]))

        bas = CMATRIX(nstates, nstates)
        bas.identity()

        Ham_adi.append(ham)
        Hvib_adi.append(hvib)
        NAC_adi.append(nac)
        St_adi.append(st)
        Basis_transform.append(bas)

    return nsteps, nstates, St_adi, Ham_adi, Hvib_adi, NAC_adi, Basis_transform
