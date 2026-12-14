#!/usr/bin/env python3
"""Overlay the three pairwise SA DrugZ comparisons in one volcano plot."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


OUTPUT_DIR = Path(__file__).resolve().parent / "output"
COMPARISONS = (("pulse_2", "pulse_1"), ("end_point", "pulse_1"), ("end_point", "pulse_2"))
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}


def load_comparison(input_dir: Path, later: str, earlier: str) -> pd.DataFrame:
    prefix = f"SA_{later}_vs_{earlier}"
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


def plot_volcano(
    input_dir: Path, output_path: Path, fdr_threshold: float, labels_per_direction: int = 10
) -> None:
    if not 0 < fdr_threshold < 1:
        raise ValueError("FDR threshold must be between zero and one")
    if labels_per_direction < 0:
        raise ValueError("Number of labels must be nonnegative")

    tables = [load_comparison(input_dir, later, earlier) for later, earlier in COMPARISONS]
    all_fdr = pd.concat([table["FDR"] for table in tables])
    positive_fdr = all_fdr[all_fdr > 0]
    floor = fdr_threshold / 10
    if not positive_fdr.empty:
        floor = min(floor, positive_fdr.min())
    threshold_y = -np.log10(fdr_threshold)

    figure, axis = plt.subplots(figsize=(10, 7), constrained_layout=True)
    try:
        for (later, earlier), table, color in zip(COMPARISONS, tables, ("C0", "C1", "C2")):
            y = -np.log10(table["FDR"].clip(lower=floor))
            hits = table["FDR"] <= fdr_threshold
            axis.scatter(
                table.loc[~hits, "Mean LFC"], y[~hits],
                s=7, color="0.5", alpha=0.15, linewidths=0, rasterized=True, zorder=1,
            )
            axis.scatter(
                table.loc[hits, "Mean LFC"], y[hits],
                s=28, color=color, alpha=0.9, linewidths=0, zorder=3,
                label=(
                    f"{TIMEPOINT_LABELS[later]} vs {TIMEPOINT_LABELS[earlier]} "
                    f"({hits.sum():,} hits)"
                ),
            )
            for depletion in (True, False):
                direction = (table["normZ"] < 0) == depletion
                ranked = table.loc[hits & direction].copy()
                ranked["Absolute LFC"] = ranked["Mean LFC"].abs()
                ranked = ranked.sort_values(["FDR", "Absolute LFC"], ascending=[True, False])
                for offset, (index, gene) in enumerate(ranked.head(labels_per_direction).iterrows()):
                    left = gene["Mean LFC"] < 0
                    axis.annotate(
                        gene["GENE"],
                        (gene["Mean LFC"], y.at[index]),
                        xytext=(-12 if left else 12, 12 + offset * 14),
                        textcoords="offset points",
                        ha="right" if left else "left",
                        fontsize=8,
                        arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6},
                    )

        axis.axvline(0, color="0.5", linestyle="--", linewidth=0.8)
        axis.axhline(threshold_y, color="0.5", linestyle="--", linewidth=0.8)
        axis.text(0.02, threshold_y, f"FDR = {fdr_threshold:g}",
                  transform=axis.get_yaxis_transform(), va="bottom")
        axis.set(
            title="DrugZ: SA pairwise timepoint comparisons",
            xlabel="Mean gene log₂ fold change (later / earlier)",
            ylabel="−log₁₀(direction-specific FDR)",
        )
        axis.margins(x=0.15, y=0.25)
        axis.set_ylim(bottom=-0.05)
        axis.legend(
            title="Comparison (gray: not significant)", frameon=False,
            loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "SA_all_volcano.png")
    parser.add_argument("--fdr", type=float, default=0.2)
    parser.add_argument(
        "--labels", type=int, default=10,
        help="Maximum labels per significant direction and comparison (0 disables labels)",
    )
    args = parser.parse_args()
    plot_volcano(args.input_dir, args.output, args.fdr, args.labels)
    print(f"Saved volcano plot to {args.output}")
