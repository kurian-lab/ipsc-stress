#!/usr/bin/env bash
#SBATCH --job-name=ReCo
#SBATCH --partition=fuchs
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=100G
#SBATCH --time=4:00:00
#SBATCH --output=logs/reco_read_count.log
#SBATCH --error=logs/reco_read_count.err

set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

# Conda hooks may reference unset variables such as JAVA_HOME.
set +u
source "$HOME/anaconda3/etc/profile.d/conda.sh"

conda activate reco38

python reco_counts.py