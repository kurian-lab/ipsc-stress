#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_dir=$(cd -- "$script_dir/../.." && pwd)
counts="$project_dir/processed_Pergamon/all_guidecounts_hgnc.tsv"
output_dir="$script_dir/output"
drugz_script=${DRUGZ_SCRIPT:-"$project_dir/../drugz/drugz.py"}
python_bin=${DRUGZ_PYTHON:-python3}

mkdir -p "$output_dir"

compare() {
    local earlier=$1 later=$2
    local prefix="$output_dir/WT_${later}_vs_${earlier}"

    # DrugZ pairs samples by position: rep1 with rep1, rep2 with rep2.
    "$python_bin" "$drugz_script" \
        -i "$counts" \
        -o "${prefix}_drugz.tsv" \
        -f "${prefix}_foldchange.tsv" \
        -c "WT_rep1_${earlier},WT_rep2_${earlier}" \
        -x "WT_rep1_${later},WT_rep2_${later}"
}

compare pulse_1 pulse_2
compare pulse_1 end_point
compare pulse_2 end_point
