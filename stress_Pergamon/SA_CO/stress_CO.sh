#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/SA_CO/output

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/SA_CO/output/SA_CO_T1_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/SA_CO/output/SA_CO_T1_foldchange.tsv \
    -c SA_rep1_T1,SA_rep2_T1 \
    -x CO_rep1_T1,CO_rep2_T1

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/SA_CO/output/SA_CO_T2_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/SA_CO/output/SA_CO_T2_foldchange.tsv \
    -c SA_rep1_T2 \
    -x CO_rep1_T2
   