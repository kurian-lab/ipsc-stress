#!/usr/bin/env bash
# BAGEL2: Pergamon library (control) vs WT_rep1 + WT_rep2 from end_point
# Usage: bash run_BAGEL.sh counts_lib_wt.tsv outdir
# Clone BAGEL in a parent folder: https://github.com/hart-lab/bagel 
# Needs: python3 with numpy, pandas, scipy, scikit-learn, click

BAGEL_PATH="/home/fuchs/agmisc/martinez/bagel"
OUTPUT_PATH="/home/fuchs/agmisc/martinez/ipsc-stress/essentiality_Pergamon/lib_WT_end_point"


# --- compatibility patches for NumPy >= 2 (skip if you use numpy<2); idempotent
sed -i 's/np\.in1d/np.isin/g' "$BAGEL_PATH/BAGEL.py"
sed -i 's/xmax = round_to_hundredth(subx\[f\])/xmax = float(round_to_hundredth(subx[f][0]))/' "$BAGEL_PATH/BAGEL.py"
sed -i 's/xmin = round_to_hundredth(min(x\[f\]))/xmin = float(round_to_hundredth(min(x[f])))/' "$BAGEL_PATH/BAGEL.py"

# 1) fold changes vs the library (default pseudocount 5)
python3 "$BAGEL_PATH/BAGEL.py" fc -i /home/fuchs/agmisc/martinez/ipsc-stress/processed_Pergamon/WT_guidecounts.tsv -o "$OUTPUT_PATH/lib_WT" -c Pergamon_Lib

# 2) Bayes factors, trained on core-essential CEGv2 / non-essential NEGv1 (seed fixed for reproducibility)
python3 "$BAGEL_PATH/BAGEL.py" bf -i "$OUTPUT_PATH/lib_WT.foldchange" -o "$OUTPUT_PATH/lib_WT_bf" -e "$BAGEL_PATH/CEGv2.txt" -n "$BAGEL_PATH/NEGv1.txt" -c WT_rep1_end_point,WT_rep2_end_point -s 42

# 3) precision / recall / FDR table against the reference sets
python3 "$BAGEL_PATH/BAGEL.py" pr -i "$OUTPUT_PATH/lib_WT_bf" -o "$OUTPUT_PATH/lib_WT_pr" -e "$BAGEL_PATH/CEGv2.txt" -n "$BAGEL_PATH/NEGv1.txt"

echo "done!"