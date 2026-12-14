#!/usr/bin/env python3
"""Overlay the three pairwise WT DrugZ comparisons in one volcano plot."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


OUTPUT_DIR = Path(__file__).resolve().parent / "output"
COMPARISONS = (("pulse_2", "pulse_1"), ("end_point", "pulse_1"), ("end_point", "pulse_2"))
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
LFC_THRESHOLD = -3.0


def load_comparison(input_dir: Path, later: str, earlier: str) -> pd.DataFrame:
    prefix = f"WT_{later}_vs_{earlier}"
    results = pd.read_csv(input_dir / f"{prefix}_drugz.tsv", sep="\t")
    guides = pd.read_csv(
        input_dir / f"{prefix}_foldchange.tsv", sep="\t",
        usecols=["GENE", "fc_0", "fc_1"],
    )
    guide_lfc = guides[["fc_0", "fc_1"]].mean(axis=1, skipna=False)
    if not np.isfinite(guide_lfc.to_numpy(dtype=float)).all():
        raise ValueError(f"{prefix}: expected finite fold changes for both replicates")
    gene_lfc = guide_lfc.groupby(guides["GENE"]).mean()
    results = results.join(gene_lfc.rename("Mean LFC"), on="GENE", validate="one_to_one")

    columns = ["Mean LFC", "normZ", "fdr_synth", "fdr_supp"]
    if results.empty or not np.isfinite(results[columns].to_numpy(dtype=float)).all():
        raise ValueError(f"{prefix}: expected finite fold changes, normZ scores and FDRs")
    # The DrugZ score defines the test direction; mean LFC is the plotted effect size.
    results["FDR"] = np.where(results["normZ"] < 0, results["fdr_synth"], results["fdr_supp"])
    if not results["FDR"].between(0, 1).all():
        raise ValueError(f"{prefix}: FDRs must be between zero and one")
    return results


def plot_volcano(input_dir: Path, output_path: Path, labels_per_comparison: int = 10) -> None:
    if labels_per_comparison < 0:
        raise ValueError("Number of labels must be nonnegative")

    tables = [load_comparison(input_dir, later, earlier) for later, earlier in COMPARISONS]
    all_fdr = pd.concat([table["FDR"] for table in tables])
    positive_fdr = all_fdr[all_fdr > 0]
    floor = positive_fdr.min() if not positive_fdr.empty else np.finfo(float).tiny

    figure, axis = plt.subplots(figsize=(10, 7), constrained_layout=True)
    try:
        for (later, earlier), table, color in zip(COMPARISONS, tables, ("C0", "C1", "C2")):
            y = -np.log10(table["FDR"].clip(lower=floor))
            hits = table["Mean LFC"].le(LFC_THRESHOLD)
            axis.scatter(
                table.loc[~hits, "Mean LFC"], y[~hits],
                s=7, color="0.5", alpha=0.15, linewidths=0, rasterized=True, zorder=1,
            )
            axis.scatter(
                table.loc[hits, "Mean LFC"], y[hits],
                s=28, color=color, alpha=0.9, linewidths=0, zorder=3,
                label=(
                    f"{TIMEPOINT_LABELS[later]} vs {TIMEPOINT_LABELS[earlier]} "
                    f"({hits.sum():,} genes meet cutoff)"
                ),
            )
            ranked = table.loc[hits].sort_values(["FDR", "Mean LFC", "GENE"])
            for offset, (index, gene) in enumerate(ranked.head(labels_per_comparison).iterrows()):
                axis.annotate(
                    gene["GENE"],
                    (gene["Mean LFC"], y.at[index]),
                    xytext=(-12, 12 + offset * 14),
                    textcoords="offset points",
                    ha="right",
                    fontsize=8,
                    arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6},
                )

        axis.axvline(0, color="0.5", linestyle=":", linewidth=0.8)
        axis.axvline(LFC_THRESHOLD, color="0.5", linestyle="--", linewidth=0.8)
        axis.text(LFC_THRESHOLD, 0.98, f"LFC = {LFC_THRESHOLD:g}",
                  transform=axis.get_xaxis_transform(), ha="center", va="top", fontsize=8)
        axis.set(
            title="DrugZ: WT pairwise timepoint comparisons",
            xlabel="Mean gene log₂ fold change (later / earlier)",
            ylabel="−log₁₀(direction-specific FDR)",
        )
        axis.margins(x=0.15, y=0.25)
        axis.set_ylim(bottom=-0.05)
        axis.legend(title=f"Comparison (gray: LFC > {LFC_THRESHOLD:g})", frameon=False)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "WT_all_volcano.png")

    parser.add_argument(
        "--labels", type=int, default=10,
        help="Maximum labels per comparison among genes meeting the LFC cutoff (0 disables labels)",
    )
    args = parser.parse_args()
    plot_volcano(args.input_dir, args.output, args.labels)
    print(f"Saved volcano plot to {args.output}")
