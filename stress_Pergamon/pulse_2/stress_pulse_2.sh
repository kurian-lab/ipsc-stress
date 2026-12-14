#!/usr/bin/env bash
set -euo pipefail

mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_SA/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_CO/
mkdir -p /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/SA_CO/

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_SA/WT_SA_pulse_2_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_SA/WT_SA_pulse_2_foldchange.tsv \
    -c WT_rep1_pulse_2,WT_rep2_pulse_2 \
    -x SA_rep1_pulse_2,SA_rep2_pulse_2

python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_CO/WT_CO_pulse_2_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/WT_CO/WT_CO_pulse_2_foldchange.tsv \
    -c WT_rep1_pulse_2 \
    -x CO_rep1_pulse_2
   
python3 /home/fuchs/agmisc/martinez/drugz/drugz.py \
    -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/all_guidecounts_hgnc.tsv \
    -o /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/SA_CO/SA_CO_pulse_2_drugz.tsv \
    -f /home/fuchs/agmisc/martinez/ipsc-stress/stress_Pergamon/pulse_2/SA_CO/SA_CO_pulse_2_foldchange.tsv \
    -c SA_rep1_pulse_2 \
    -x CO_rep1_pulse_2
