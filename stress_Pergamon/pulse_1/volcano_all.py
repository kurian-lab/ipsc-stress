#!/usr/bin/env python3
"""Overlay WT vs SA, WT vs CO, and SA vs CO at pulse_1 in one volcano plot."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from volcano_plot import BASE, COMPARISONS, load_comparison

CONTROLS = {
    "CONTROL_C_AAVS1",
    "SuperCutter",
    "LacZ",
    "Non-Targeting-Control",
    "EGFP",
    "luciferase",
}
OUTPUT_PATH = BASE / "pulse_1_combined_volcano.png"
DEFAULT_LFC_THRESHOLD = 3.0
STYLES = (("C0", "o"), ("C1", "^"), ("C2", "D"))


def plot_combined(
    input_dir: Path = BASE,
    output_path: Path = OUTPUT_PATH,
    lfc_threshold: float = DEFAULT_LFC_THRESHOLD,
    labels_per_direction: int = 3,
) -> Path:
    if not np.isfinite(lfc_threshold) or lfc_threshold <= 0:
        raise ValueError("LFC threshold must be finite and positive")
    if labels_per_direction < 0:
        raise ValueError("Number of labels must be nonnegative")

    tables = [
        load_comparison(
            input_dir / directory / f"{directory}_pulse_1_drugz.tsv",
            input_dir / directory / f"{directory}_pulse_1_foldchange.tsv",
        )
        for _, directory, _, _ in COMPARISONS
    ]
    tables = [table.loc[~table["GENE"].isin(CONTROLS)] for table in tables]
    fdrs = pd.concat([table["FDR"] for table in tables])
    positive_fdr = fdrs[fdrs > 0]
    floor = positive_fdr.min() if not positive_fdr.empty else np.finfo(float).tiny

    figure, axis = plt.subplots(figsize=(11, 7), constrained_layout=True)
    try:
        label_offsets = {True: 0, False: 0}
        for (comparison, _, _, _), table, (color, marker) in zip(
            COMPARISONS, tables, STYLES
        ):
            y = -np.log10(table["FDR"].clip(lower=floor))
            hits = table["Mean LFC"].abs().ge(lfc_threshold)
            axis.scatter(
                table.loc[~hits, "Mean LFC"], y[~hits],
                s=7, color="0.5", alpha=0.15, linewidths=0, rasterized=True, zorder=1,
            )
            axis.scatter(
                table.loc[hits, "Mean LFC"], y[hits],
                s=30, color=color, marker=marker, alpha=0.85, linewidths=0, zorder=3,
                label=comparison,
            )
            for left, side in ((True, table["Mean LFC"] < 0), (False, table["Mean LFC"] > 0)):
                ranked = table.loc[hits & side].assign(
                    abs_lfc=lambda frame: frame["Mean LFC"].abs()
                ).sort_values(["FDR", "abs_lfc"], ascending=[True, False])
                for index, gene in ranked.head(labels_per_direction).iterrows():
                    axis.annotate(
                        gene["GENE"], (gene["Mean LFC"], y.at[index]),
                        xytext=(-12 if left else 12, 10 + 12 * label_offsets[left]),
                        textcoords="offset points", ha="right" if left else "left",
                        fontsize=8, color=color,
                        arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6},
                    )
                    label_offsets[left] += 1

        axis.axvline(0, color="0.5", linestyle=":", linewidth=0.8)
        for cutoff in (-lfc_threshold, lfc_threshold):
            axis.axvline(cutoff, color="0.5", linestyle="--", linewidth=0.8)
            axis.text(cutoff, 0.98, f"LFC = {cutoff:g}", transform=axis.get_xaxis_transform(),
                      ha="center", va="top", fontsize=8)
        axis.set(
            title="DrugZ: pulse_1 comparison overlay",
            xlabel="Mean gene log₂ fold change (treatment / control)",
            ylabel="−log₁₀(direction-specific FDR)",
        )
        axis.margins(x=0.2, y=0.28)
        axis.set_ylim(bottom=-0.05)
        axis.legend(
            title="Comparison", frameon=False,
            loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0,
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
    finally:
        plt.close(figure)
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=BASE)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--lfc", type=float, default=DEFAULT_LFC_THRESHOLD,
                        help="Absolute LFC cutoff for highlighting genes (default: %(default)g)")
    parser.add_argument("--labels", type=int, default=3,
                        help="Maximum labels per direction and comparison (0 disables labels)")
    args = parser.parse_args()
    print(f"Saved volcano plot to {plot_combined(args.input_dir, args.output, args.lfc, args.labels)}")
