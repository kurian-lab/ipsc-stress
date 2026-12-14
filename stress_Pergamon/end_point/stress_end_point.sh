#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/end_point/WT_SA/

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/end_point/WT_SA/WT_SA_end_point_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/end_point/WT_SA/WT_SA_end_point_foldchange.tsv \
    -c WT_rep1_end_point,WT_rep2_end_point \
    -x SA_rep1_end_point,SA_rep2_end_point
