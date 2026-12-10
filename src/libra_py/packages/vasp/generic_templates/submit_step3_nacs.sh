#!/bin/bash
#SBATCH --job-name=Libra_Step3_NAC
#SBATCH -o step3_nacs.output
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=12:00:00
#SBATCH --partition=general

set -eo pipefail

# Activate your Conda environment containing Libra, ASE, NumPy, and SciPy
# source /path/to/miniconda3/etc/profile.d/conda.sh
# conda activate <your_libra_env>

# Point PYTHONPATH and LD_LIBRARY_PATH to your compiled Libra build
export LIBRA_BUILD="/path/to/libra/_build/src"
export PYTHONPATH="${LIBRA_BUILD}:${PYTHONPATH:-}"
export LD_LIBRARY_PATH="${LIBRA_BUILD}:${LD_LIBRARY_PATH:-}"

python -u -W ignore step3_nacs.py
