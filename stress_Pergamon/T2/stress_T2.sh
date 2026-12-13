#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T2/WT_SA/

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T2/WT_SA/WT_SA_T2_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T2/WT_SA/WT_SA_T2_foldchange.tsv \
    -c WT_rep1_T2,WT_rep2_T2 \
    -x SA_rep1_T2,SA_rep2_T2
