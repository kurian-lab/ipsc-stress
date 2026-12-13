#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_SA/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_CO/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/SA_CO/

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_SA/WT_SA_T0_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_SA/WT_SA_T0_foldchange.tsv \
    -c WT_rep1_T0,WT_rep2_T0 \
    -x SA_rep1_T0,SA_rep2_T0

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_CO/WT_CO_T0_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/WT_CO/WT_CO_T0_foldchange.tsv \
    -c WT_rep1_T0,WT_rep2_T0 \
    -x CO_rep1_T0,CO_rep2_T0
   
python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/SA_CO/SA_CO_T0_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/T0/SA_CO/SA_CO_T0_foldchange.tsv \
    -c SA_rep1_T0,SA_rep2_T0 \
    -x CO_rep1_T0,CO_rep2_T0
