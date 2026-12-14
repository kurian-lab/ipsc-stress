#!/usr/bin/env python3
"""Compare Alexandria and Pergamon gene fold changes using shared HGNC IDs."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns


TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
BASE = Path(__file__).resolve().parent
PROJECT = BASE.parent.parent
COLORS = {
    "Essential genes": "#d62728",
    "Non-essential genes": "#1f77b4",
    "Other genes": "#d3d3d3",
}
CONTOUR_COLOR = "#778899"


def read_lfc_table(path, value_columns):
    """Read annotated fold changes, excluding unmapped HGNC identifiers."""
    table = pd.read_csv(path, sep="\t", usecols=["HGNC_ID", *value_columns])
    table["HGNC_ID"] = table["HGNC_ID"].astype("string").str.strip()
    table = table.loc[table["HGNC_ID"].notna() & table["HGNC_ID"].ne("")].copy()
    table[value_columns] = table[value_columns].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(table[value_columns].to_numpy(dtype=float)).all():
        raise ValueError(f"{path}: mapped rows contain missing or nonfinite fold changes")
    return table


def read_reference_ids(path):
    """Read HGNC identifiers for an essential/nonessential reference set."""
    table = pd.read_csv(path, sep="\t", usecols=["HGNC_ID"], dtype=str)
    return set(table["HGNC_ID"].dropna().str.strip()) - {""}


def plot_correlations(
    alexandria_path=PROJECT / "processed_Alexandria/iPSCs-SAXL_LFC.gene_summary_hgnc.txt",
    pergamon_dir=PROJECT / "essentiality_Pergamon",
    essential_path="/home/fuchs/agmisc/martinez/bagel/CEGv2.txt",
    non_essential_path="/home/fuchs/agmisc/martinez/bagel/NEGv1.txt",
    output_path=BASE / "output/alexandria_pergamon_correlations.png",
) -> Path:
    """Save one correlation panel per timepoint, with one point per HGNC ID.

    Use Alexandria neg|lfc and Pergamon LFCs averaged across both replicates
    and guides. Collapse duplicate HGNC IDs by their mean before matching.
    Colors indicate BAGEL reference membership, not screen significance.
    """
    alexandria = read_lfc_table(alexandria_path, ["neg|lfc"])
    alexandria = alexandria.groupby("HGNC_ID")["neg|lfc"].mean().rename("Alexandria")
    essentials = read_reference_ids(essential_path)
    nonessentials = read_reference_ids(non_essential_path)

    comparisons = []
    for timepoint in ("pulse_1", "pulse_2", "end_point"):
        path = Path(pergamon_dir) / f"lib_WT_{timepoint}" / "lib_WT_hgnc.foldchange"
        columns = [f"WT_rep1_{timepoint}", f"WT_rep2_{timepoint}"]
        pergamon = read_lfc_table(path, columns)
        pergamon["Pergamon"] = pergamon[columns].mean(axis=1)
        pergamon = pergamon.groupby("HGNC_ID")["Pergamon"].mean()
        shared = alexandria.to_frame().join(pergamon, how="inner")
        if len(shared) < 3 or (shared.nunique() < 2).any():
            raise ValueError(f"{TIMEPOINT_LABELS[timepoint]}: insufficient shared, variable gene fold changes")
        shared["Category"] = "Other genes"
        shared.loc[shared.index.isin(nonessentials), "Category"] = "Non-essential genes"
        shared.loc[shared.index.isin(essentials), "Category"] = "Essential genes"
        correlation = shared["Alexandria"].corr(shared["Pergamon"], method="pearson")
        comparisons.append((timepoint, shared, correlation))
        print(f"{TIMEPOINT_LABELS[timepoint]}: {len(shared):,} shared HGNC IDs; Pearson r = {correlation:.3f}")

    minimum = min(frame[["Alexandria", "Pergamon"]].min().min() for _, frame, _ in comparisons)
    maximum = max(frame[["Alexandria", "Pergamon"]].max().max() for _, frame, _ in comparisons)
    padding = (maximum - minimum) * 0.05
    limits = (minimum - padding, maximum + padding)
    figure, axes = plt.subplots(
        1, 3, figsize=(18, 7), sharex=True, sharey=True, constrained_layout=True
    )
    for axis, (timepoint, shared, correlation) in zip(axes, comparisons):
        for category in ("Other genes", "Non-essential genes", "Essential genes"):
            subset = shared.loc[shared["Category"] == category]
            sns.scatterplot(
                data=subset, x="Alexandria", y="Pergamon", ax=axis,
                color=COLORS[category], s=10, linewidth=0,
                alpha=0.35 if category == "Other genes" else 0.8,
                rasterized=True, legend=False,
            )
        # A two-dimensional KDE requires a nonsingular covariance matrix.
        if np.linalg.matrix_rank(shared[["Alexandria", "Pergamon"]].cov()) == 2:
            sns.kdeplot(
                data=shared, x="Alexandria", y="Pergamon", ax=axis,
                color=CONTOUR_COLOR, levels=5, linewidths=1,
                gridsize=80, cut=0, zorder=3,
            )
        axis.axhline(0, color="grey", linestyle="--", linewidth=0.7)
        axis.axvline(0, color="grey", linestyle="--", linewidth=0.7)
        axis.plot(limits, limits, color="grey", linestyle="--", linewidth=0.7)
        axis.set(xlim=limits, ylim=limits, aspect="equal")
        axis.set_title(f"Alexandria vs Pergamon {TIMEPOINT_LABELS[timepoint]}")
        axis.set_xlabel("Alexandria (log2 fold change)")
        axis.set_ylabel(f"Pergamon {TIMEPOINT_LABELS[timepoint]} (log2 fold change)")
        reference_count = int(shared.index.isin(essentials).sum())
        axis.text(
            0.04, 0.96,
            f"Shared genes: {len(shared):,}\nPearson r: {correlation:.3f}\n"
            f"Shared reference essentials: {reference_count:,}",
            transform=axis.transAxes, ha="left", va="top", fontsize=9,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8},
        )
        sns.despine(ax=axis)

    handles = [
        Line2D([], [], marker="o", linestyle="none", color=color, label=label, markersize=5)
        for label, color in COLORS.items()
    ]
    handles.append(Line2D([], [], color=CONTOUR_COLOR, label="KDE density contours"))
    figure.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.02),
        ncol=4, frameon=False, fontsize=9,
    )
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return output_path


if __name__ == "__main__":
    print(f"Saved correlation plots to {plot_correlations()}")
