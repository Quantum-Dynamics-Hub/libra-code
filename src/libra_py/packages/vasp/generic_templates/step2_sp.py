"""Step 2 (Pre-FSSH): Extract AIMD snapshots [istep..fstep], prepare VASP SP, and submit SLURM.

Generic user template for libra_py.packages.vasp.methods.run_vasp_step2().
Replace placeholder paths and HPC parameters with your local cluster settings.
"""
from libra_py.packages.vasp import methods as vasp_methods

params = {
    "aimd_dir": "./AIMD",               # Directory containing <structure>/XDATCAR and POTCAR
    "istep": 0,                         # First 0-based AIMD frame index (inclusive)
    "fstep": 99,                        # Last 0-based AIMD frame index (inclusive)
    "max_concurrent": 20,               # Max simultaneous SLURM array tasks
    "run_slurm": True,                  # Set False to inspect generated scripts before submitting
    # VASP static single-point parameters
    "encut": 500,
    "ediff": "1E-06",
    "nelm": 100,
    "ncore": 8,
    "extra_tags": {
        # Add optional system-specific INCAR tags here, e.g.:
        # "IVDW": 11,
        # "ISPIN": 1,
    },
    # HPC / SLURM parameters
    "vasp_exe": "/path/to/vasp_std",    # Path to your VASP executable
    "nodes": 1,
    "ntasks_per_node": 32,
    "mem_per_cpu": "2000M",
    "time_limit": "12:00:00",
    "partition": "general",
    "account": "",                      # Optional SLURM account
    "qos": "",                          # Optional SLURM QoS
    "module_commands": [
        # Add your cluster module commands here, e.g.:
        # "module purge",
        # "module load intel mpi",
    ],
}

vasp_methods.run_vasp_step2(params)
