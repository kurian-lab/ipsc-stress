## Shared plot colors

Alexandria dataset: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\iPSCs-SAXL_LFC.gene_summary.csv"

All four benchmark comparison plots read `plot_colors.json` next to the scripts.
Edit that file to update colors without changing Python code:

- `essential`: `#b781bf`
- `nonessential`: `#d3d3d3` — background/other genes
- `essential_reference`: `#d62728` — essential-reference genes in correlation (red)
- `nonessential_reference`: `#1f77b4` — NEGv1 reference genes in correlation (blue)
- `dataset_1`: `#f05d5e` — first dataset (`--benchmark-path`)
- `dataset_2`: `#0f7173` — second dataset (`--wt-path`)

The original correlation plot highlights `--essential-path` genes in red and
`--nonessential-path` genes (default `NEGv1.txt`) in blue; all other shared genes
remain gray. Essential highlighting takes precedence if references overlap.
The FDR-colored correlation is unchanged. Bland–Altman still uses purple for
essential-reference genes and gray for all others.
Correlation also shows five slate-grey KDE contours across all shared genes,
without a histogram. KDE is skipped for fewer than three or collinear points.

Correlation additionally writes `*_correlation_fdr.png` when both input CSVs
contain FDR values. It keeps the same shared genes, coordinates, axes, KDE, and
Pearson correlation, with four groups at FDR ≤ 0.1:

- Both datasets: `essential` palette color (this plot does not encode essentiality).
- A only (`--benchmark-path`): `dataset_1`.
- B only (`--wt-path`): `dataset_2`.
- Neither dataset: `nonessential`.

A sole FDR column is auto-detected. For files with multiple FDR columns, select
explicitly, e.g. `--benchmark-fdr-column 'neg|fdr' --wt-fdr-column NE_neg_FDR`.
Duplicate HGNC IDs are significant if any source row passes the threshold
(minimum FDR); FDRs are not averaged or interpreted as combined estimates.
Missing, invalid, or ambiguous FDRs skip the additional plot with a message,
without affecting the original plots. `export_saxl_gene_summary()` retains all
SAXL columns, including FDRs, and renames `neg|lfc` to `mean_foldchange`.
Regenerate older reduced SAXL exports to include FDR values.
Violin fills and ROC curves use the same dataset colors regardless of display labels.
Violins independently include every source gene entry with a finite LFC,
including entries without HGNC IDs. They do not filter by essentiality, intersect
gene sets, or average entries sharing an HGNC ID. This applies to both the
pairwise plot and `violin_all.py`; counts describe source entries, not unique
HGNC genes. Any control entries present in the source tables are retained.
Fills use 15% opacity, with no individual gene dots. `--essential-path` still
applies to the other reference-based plots, but does not filter violins.
Neutral axes and reference lines are unchanged.


### Integrated loss- and gain-of-function screens define a core network governing human embryonic stem cell behavior (https://doi.org/10.1101/gad.349048.121)

Knockout screen

The CRISPR library comprised 18,166 genes with five gRNAs per gene and was subdivided into three pools (P1, P2, and P3). To keep the screen size manageable, we screened P1/P3 and P2 separately. CRISPR and ORF libraries were screened at a low multiplicity of infection (0.2–0.3) and at a representation of 500.

Evaluating the number of “essential genes” identified in the hESC CRISPR proliferation screen, we noticed that their number appeared to be relatively small in comparison with similar screens in somatic cell lines. 

Data: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\supp_gad.349048.121_Supplemental_Table_S1__CRISPR_Proliferation.csv"

### Parallel genome-scale CRISPR-Cas9 screens uncouple human pluripotent stem cell identity versus fitness (https://doi.org/10.1038/s41467-024-53284-4)

Knockout screen

Two technical replicates were sequenced per condition. Technical replicate reproducibility was assessed by Pearson correlation test of number of reads per individual gRNA between technical replicates of the same condition.
Read count normalization was performed to median number of reads per sample as part of MAGeCK analysis.
Genes were ranked by gRNA read count using the MAGeCK (modelbased analysis of genome-wide CRISPR-Cas9 knockout) RRA algorithm32 using MAGeCK 0.5.9.4 default RRA parameters. In each screen, pro-pluripotency hits were defined as genes with 150 lowest ranked RRA scores (OCT4-GFPlo enrichment), anti-pluripotency hits were defined as genes with 150 lowest ranked RRA scores (OCT4-GFPhi enrichment). Pluripotency scores calculated per screen per gene = log10(RRA score OCT4-GFPhi enrichment) - log10(RRA score OCT4GFPlo enrichment). Log2(Fold Change OCT4-GFPhi / OCT4-GFPlo) (LFC) was calculated per gene using MAGeCK 0.5.9.4 default parameters.

 MAGeCK analysis of NE, DE, E8, and E6 screens. Sheets 1-4 results from MAGeCK  32 analysis of NE, DE, E8, and E6 screens. Data were analyzed with MAGeCK  0.5.9.4 default RRA parameters. Sheet 5 top gene-sets as determined by RRA score. Sheets 6-  9 NE, DE, E8, and E6 screen gRNA raw counts.  

NE: neuroectoderm 
DE: endoderm 
E8: Essential 8 medium conditions
E6: Essential 6 medium conditions

Data:
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\41467_2024_53284_MOESM4_ESM_DE_MAGeCK.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\41467_2024_53284_MOESM4_ESM_E6_MAGeCK.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\41467_2024_53284_MOESM4_ESM_E8_MAGeCK.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\41467_2024_53284_MOESM4_ESM_NE_MAGeCK.csv"

The LFC are got by codnition comparison, rather to the library.  


### Comparative landscape of genetic dependencies in human and chimpanzee stem cells (https://doi.org/10.1016/j.cell.2023.05.043)

Data: https://github.com/tdfair/ComparativeLandscapeGeneticDependencies

Human embryonic cell line H1 (WiCell), human induced pluripotent stem cell lines (20961B, 21792A, 23555A, 28126B, WTC11).
To validate genome-wide screens, a Comparative Essential Validation (CEV-v1) sgRNA library consisting of 9,692 sgRNAs targeting 963 candidate species-specific essential or proliferation suppressor genes was constructed.
sgRNA counts were then processed using MAGeCK47 test (–norm-method control –remove-zero control –gene-test-fdr-threshold 0.10 –remove-zero-threshold 50 –gene-lfc-method alphamean) and separately using a custom analysis method inspired by MAGeCK. Briefly, sgRNA counts were normalized by the median ratio method. Mean-variance modeling was performed with non-targeting sgRNAs as the control group, and sample mean and variance values were used to parameterize a negative binomial distribution (Figure S1B). P-values were then calculated for each sgRNA based on the tail probability of the negative binomial and P-value cut-offs were chosen such that 95% of non-targeting sgRNAs were not significant.


20961 RS and TF: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\20961RS_CEV-v1.gene_summary.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\20961TF_CEV-v1.gene_summary.csv"

21792: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\21792_CEV-v1.gene_summary.csv"

23555 RS and TF: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\23555RS_CEV-v1.gene_summary.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\23555TF_CEV-v1.gene_summary.csv"

28126 RS and TF: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\28126TF_CEV-v1.gene_summary.csv"
"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\28126RS_CEV-v1.gene_summary.csv"

WTC11:"\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\wtc11_hCRISPRI-v2.gene_summary.csv"

```
Where the paper states it
On PDF page 27, printed page e8, under “Data analysis for pooled genome-wide CRISPRi screens”, the authors report:
“sgRNA counts were then processed using MAGeCK test …”
with these parameters:
--norm-method control
--remove-zero control
--gene-test-fdr-threshold 0.10
--remove-zero-threshold 50
--gene-lfc-method alphamean
The crucial option is --gene-lfc-method alphamean.
How alphamean produces exact zeros
Unlike averaging all guides targeting a gene, alphamean averages the fold changes of guides that pass MAGeCK’s internal alpha/ranking cutoff, separately for negative and positive selection.
The MAGeCK documentation explicitly states:
“the gene LFC will be set to 0 if no sgRNA is in front of the alpha cutoff.”
Consequently:
No guides pass the negative-selection cutoff
                    ↓
             neg|goodsgrna = 0
                    ↓
                neg|lfc = 0
That zero is an algorithm-assigned value—not necessarily the measured average fold change of all guides. Passing this internal guide cutoff is also not the same as passing your final gene-level FDR ≤ 0.1 threshold.
This matches your data: every original WTC11 row with neg|lfc = 0 also had neg|goodsgrna = 0, and the zeros were already present before our CSV export.
What your horizontal line means
For genes depleted in SAXL but lying at WTC11 = 0, the appropriate interpretation is:
SAXL reports depletion, whereas the WTC11 MAGeCK analysis retained no guides for calculating the negative-selection alphamean effect and therefore reported zero.
It does not establish that:
WTC11 guide abundances were unchanged.
The gene has absolutely no fitness effect in WTC11.
The gene is biologically essential only in SAXL.
Some genes may genuinely differ between the screens, but this reporting convention prevents the zero-valued gene summary alone from establishing that difference.
It also explains the diagonal in Bland–Altman: when WTC11 is zero, the plotted difference equals −2 × the plotted mean.
```

### Comparative CRISPRi screens reveal a human stem cell dependence on mRNA translation-coupled quality control (https://doi.org/10.1038/s41594-025-01616-3)

Knockdown screen

Define the essentiality of 262 genes encoding core and regulatory mRNA translation machinery components with CRISPR interference (CRISPRi) screens. In human induced pluripotent stem cells (hiPS cells) and hiPS cell-derived neural and cardiac cells.

For defining gene essentiality, gene-averaged log2 fold changes of genes with two alternative TSSs were collapsed by choosing the stronger magnitude effect with a Mann–Whitney P value ≤ 0.1. For comparison of shared essential genes, datasets from CRISPR-inferred common essential genes in DepMap 23Q4 and genome-wide CRISPRi screens in WTC11 hiPS cells35 and in WTC11 hiPS cell-derived neurons36 (false discovery rate (FDR) ≤ 0.1) were subset for the 262 genes targeted in our screens and the overlap was visualized with UpSetR version 1.4.0 in R version 4.2.2.

Data: "\\wsl.localhost\Ubuntu-24.04\home\millan\data\crispr_benchmark\Rodschinka_2025_NatStructMolBiol_Fig.1d.csv"



### Datasets

Alexandria screen
/home/fuchs/agmisc/martinez/ipsc-stress/processed_Alexandria/iPSCs-SAXL_LFC.gene_summary.txt

supp_gad.349048.121_Supplemental_Table_S1__CRISPR_Proliferation.csv  
'Naxerova et al. 2021'

41467_2024_53284_MOESM4_ESM_NE_MAGeCK.csv 
Rosen et al. 2024 (NE) 

41467_2024_53284_MOESM4_ESM_DE_MAGeCK.csv 
Rosen et al. 2024 (DE)

41467_2024_53284_MOESM4_ESM_E6_MAGeCK.csv 
Rosen et al. 2024 (E6)

41467_2024_53284_MOESM4_ESM_E8_MAGeCK.csv 
Rosen et al. 2024 (E8)

h1_hCRISPRI-v2.gene_summary.csv 
R. She and T. Fair et al. 2023 (H1)

wtc11_hCRISPRI-v2.gene_summary.csv 
R. She and T. Fair et al. 2023 (WTC11)

ScreenGeneEffect_DepMap_mean_gene_effect.csv
DepMap Public 26Q3
