"""Step 3 (Pre-FSSH): Verify WAVECARs, inspect OUTCAR, and compute S_ij, NACs, and H_vib.

Generic user template for libra_py.packages.vasp.methods.run_vasp_step3().
"""
from libra_py.packages.vasp import methods as vasp_methods

params = {
    "istep": 0,                         # First snapshot index (inclusive), matching Step 2
    "fstep": 99,                        # Last snapshot index (inclusive), matching Step 2
    "dt": 1.0,                          # AIMD time step (POTIM) in fs
    "vbm_minus": 5,                     # Auto active window [VBM - vbm_minus, VBM + vbm_plus]
    "vbm_plus": 15,                     # (Or pass explicit "bmin": ..., "bmax": ...)
    "ispin": 1,                         # 1-based spin channel
    "ikpt": 1,                          # 1-based k-point index
    "lgamma": False,                    # Set True if WAVECAR was generated with vasp_gam
    "norm_wfc": False,
    "pyvaspwfc_path": "./pyvaspwfc_source",
    "save_ascii": True,
    "save_npz": True,
    "print_freq": 10,
}

vasp_methods.run_vasp_step3(params)
