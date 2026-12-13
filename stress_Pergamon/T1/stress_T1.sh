#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_SA/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_CO/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/SA_CO/

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_SA/WT_SA_T1_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_SA/WT_SA_T1_foldchange.tsv \
    -c WT_rep1_T1,WT_rep2_T1 \
    -x SA_rep1_T1,SA_rep2_T1

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_CO/WT_CO_T1_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/WT_CO/WT_CO_T1_foldchange.tsv \
    -c WT_rep1_T1 \
    -x CO_rep1_T1
   
python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/SA_CO/SA_CO_T1_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T1/SA_CO/SA_CO_T1_foldchange.tsv \
    -c SA_rep1_T1 \
    -x CO_rep1_T1
