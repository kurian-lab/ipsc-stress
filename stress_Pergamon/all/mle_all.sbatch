#!/usr/bin/env bash
#SBATCH --job-name=mageck_mle_all
#SBATCH --partition=fuchs
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=mageck_mle_all-%j.log

set -euo pipefail

set +u
source "$HOME/anaconda3/etc/profile.d/conda.sh"

conda activate reco38

project_dir="/home/fuchs/agmisc/martinez/ipsc-stress"

analysis_dir="$project_dir/stress_Pergamon/all"
design="$analysis_dir/design_matrix.tsv"
source_counts="$project_dir/processed_Pergamon/all_guidecounts_hgnc.tsv"
output_dir=${OUTPUT_DIR:-"$analysis_dir/output"}
counts="$output_dir/mageck_counts.tsv"
threads=${SLURM_CPUS_PER_TASK:-1}

if [[ $# -gt 1 || ( $# -eq 1 && $1 != --prepare-only ) ]]; then
    echo "Usage: $0 [--prepare-only]" >&2
    exit 2
fi

for input_file in "$design" "$source_counts"; do
    if [[ ! -f "$input_file" ]]; then
        echo "Input file not found: $input_file. Check PROJECT_DIR." >&2
        exit 1
    fi
done

mkdir -p "$output_dir"
# MAGeCK expects guide and gene first, then only numeric sample columns.
python3 - "$design" "$source_counts" "$counts" <<'PY'
import csv
import sys

matrix_path, source_path, output_path = sys.argv[1:]
with open(matrix_path, newline="") as handle:
    design = csv.reader(handle, delimiter="\t")
    next(design)
    samples = [row[0] for row in design]

with open(source_path, newline="") as source:
    reader = csv.DictReader(source, delimiter="\t")
    missing = set(["Guide", "Gene", *samples]) - set(reader.fieldnames or [])
    if missing:
        sys.exit(f"Missing count columns: {', '.join(sorted(missing))}")
    totals = [0] * len(samples)
    detected = [0] * len(samples)
    with open(output_path, "w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["sgRNA", "Gene", *samples])
        for row in reader:
            counts = [int(row[sample]) for sample in samples]
            if any(count < 0 for count in counts):
                sys.exit(f"Negative read count for {row['Guide']}")
            for i, count in enumerate(counts):
                totals[i] += count
                detected[i] += count > 0
            writer.writerow([row["Guide"], row["Gene"], *counts])

print("Sample\tTotal counted reads\tGuides with nonzero counts")
for sample, total, nonzero in zip(samples, totals, detected):
    print(f"{sample}\t{total}\t{nonzero}")
    if total == 0:
        sys.exit(f"Cannot normalize sample with no reads: {sample}")
PY

if [[ ${1:-} == --prepare-only ]]; then
    exit 0
fi

if [[ -n ${MAGECK_ENV:-} ]]; then
    mageck_cmd=(conda run --no-capture-output -n "$MAGECK_ENV" mageck)
else
    if ! command -v mageck >/dev/null; then
        echo "MAGeCK not found. Activate its environment before submission or set MAGECK_ENV." >&2
        exit 127
    fi
    mageck_cmd=(mageck)
fi

# MAGeCK parallelizes the fit; avoid nested BLAS thread pools.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"${mageck_cmd[@]}" mle \
    --count-table "$counts" \
    --design-matrix "$design" \
    --output-prefix "$output_dir/mle_all" \
    --norm-method median \
    --threads "$threads"
