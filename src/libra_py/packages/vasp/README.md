# VASP-Libra Interface (`libra_py.packages.vasp`)

A modular, system-agnostic Python interface bridging the **Vienna Ab initio Simulation Package (VASP)** with the **Libra** quantum dynamics library for Non-Adiabatic Molecular Dynamics (NBRA-TSH) in periodic systems.

All pre-FSSH workflow logic is handled inside `libra_py.packages.vasp.methods`, keeping user scripts minimal:
1. **Step 2 (`run_vasp_step2`):** Merges AIMD snapshot extraction (`snap_<istep>` .. `snap_<fstep>` with `POSCAR`) with static single-point setup (`KPOINTS_SP`, `INCAR_<struct>`, `submit_sp_<struct>.sh`) and automatic SLURM Job Array submission (`run_slurm = True`).
2. **Step 3 (`run_vasp_step3` / `run_vasp_nbra_step2_3`):** Verifies `WAVECAR` files in `[istep, fstep]`, parses `OUTCAR` (`NELECT`, `ISPIN`, `VBM`), evaluates BLAS-accelerated time-overlaps ($S_{ij}$), HST NACs ($d_{ij}$), and vibronic Hamiltonians ($H^{\text{vib}}_{ij}$) in atomic units, verifies outputs, and writes `active_space_info.json`.
3. **Pre-FSSH Bridge (`load_vasp_matrices_for_libra`):** Loads ASCII or sparse `.npz` matrices into native Libra C++ `CMATRIX` lists.

## Minimal Workflow Example

### Step 2 (`step2_sp.py`)
```python
from libra_py.packages.vasp import methods as vasp_methods

vasp_methods.run_vasp_step2({
    "aimd_dir": "AIMD",
    "istep": 101,
    "fstep": 110,
    "max_concurrent": 20,
    "run_slurm": True,
    "encut": 500,
    "ediff": "1E-06",
    "ncore": 8,
    "extra_tags": {"IVDW": 11},
    "vasp_exe": "/path/to/vasp_std",
    "ntasks_per_node": 32,
    "partition": "general",
})
```

### Step 3 (`step3_nacs.py`)
```python
from libra_py.packages.vasp import methods as vasp_methods

vasp_methods.run_vasp_step3({
    "istep": 101,
    "fstep": 110,
    "dt": 1.0,
    "vbm_minus": 5,
    "vbm_plus": 15,
    "pyvaspwfc_path": "./pyvaspwfc_source",
    "save_ascii": True,
    "save_npz": True,
})
```
