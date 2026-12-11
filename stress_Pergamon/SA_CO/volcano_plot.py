#!/usr/bin/env python3
"""Plot mean gene fold changes and DrugZ FDR for CO versus SA at T1–T2."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
COLORS = {
    "Not significant": "#c8d3da",
    "Depleted in CO": "#bc556f",
    "Enriched in CO": "#6da9b9",
}


def plot_volcano(
    input_path=BASE / "output/SA_CO_T1_drugz.tsv",
    output_path=BASE / "output/SA_CO_T1_volcano.png",
    fdr_threshold=0.2,
    labels_per_direction=5,
    foldchange_path=BASE / "output/SA_CO_T1_foldchange.tsv",
    timepoint="T1",
    axis=None,
) -> Path:
    """Plot gene LFCs averaged over replicates and guides against DrugZ FDR."""
    if not 0 < fdr_threshold < 1:
        raise ValueError("FDR threshold must be between zero and one")
    if labels_per_direction < 0:
        raise ValueError("Number of labels must be nonnegative")
    table = pd.read_csv(input_path, sep="\t")
    required = {"GENE", "fdr_synth", "fdr_supp"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    foldchanges = pd.read_csv(foldchange_path, sep="\t")
    fc_columns = [
        column for column in foldchanges.columns
        if column.startswith("fc_") and column[3:].isdigit()
    ]
    if "GENE" not in foldchanges.columns or not fc_columns:
        raise ValueError("Fold-change table requires GENE and at least one fc_<replicate> column")
    foldchanges[fc_columns] = foldchanges[fc_columns].apply(pd.to_numeric, errors="raise")
    if foldchanges["GENE"].isna().any() or not np.isfinite(
        foldchanges[fc_columns].to_numpy(dtype=float)
    ).all():
        raise ValueError("Guide fold changes must contain gene names and finite replicate LFC values")
    foldchanges["Mean LFC"] = foldchanges[fc_columns].mean(axis=1)
    gene_lfc = foldchanges.groupby("GENE", as_index=False)["Mean LFC"].mean()
    table = table.merge(gene_lfc, on="GENE", how="left", validate="one_to_one")
    numeric_columns = ["Mean LFC", "fdr_synth", "fdr_supp"]
    table[numeric_columns] = table[numeric_columns].apply(pd.to_numeric, errors="raise")
    if table.empty or not np.isfinite(table[numeric_columns].to_numpy(dtype=float)).all():
        raise ValueError("Every DrugZ gene must have a finite mean LFC and FDR values")
    if not table[["fdr_synth", "fdr_supp"]].apply(lambda values: values.between(0, 1)).all().all():
        raise ValueError("FDR values must be between zero and one")

    table["FDR"] = np.where(table["Mean LFC"] < 0, table["fdr_synth"], table["fdr_supp"])
    # Bound exact zero FDRs at the smallest positive reported value for plotting.
    positive_fdr = table.loc[table["FDR"] > 0, "FDR"]
    floor = min(float(positive_fdr.min()), fdr_threshold / 10) if not positive_fdr.empty else 1e-300
    table["Significance"] = -np.log10(table["FDR"].clip(lower=floor))
    table["Category"] = "Not significant"
    table.loc[(table["Mean LFC"] < 0) & (table["FDR"] <= fdr_threshold), "Category"] = "Depleted in CO"
    table.loc[(table["Mean LFC"] > 0) & (table["FDR"] <= fdr_threshold), "Category"] = "Enriched in CO"

    standalone = axis is None
    if standalone:
        figure, axis = plt.subplots(figsize=(9, 7), constrained_layout=True)
    for category, color in COLORS.items():
        subset = table.loc[table["Category"] == category]
        sns.scatterplot(
            data=subset, x="Mean LFC", y="Significance", ax=axis,
            color=color, s=14 if category == "Not significant" else 28,
            alpha=0.45 if category == "Not significant" else 0.9,
            linewidth=0, label=f"{category} (n={len(subset):,})", rasterized=True,
        )
    axis.axvline(0, color="grey", linestyle="--", linewidth=0.8)
    threshold_y = -np.log10(fdr_threshold)
    axis.axhline(threshold_y, color="grey", linestyle="--", linewidth=0.8)
    axis.text(
        0.02, threshold_y, f"FDR = {fdr_threshold:g}",
        transform=axis.get_yaxis_transform(), va="bottom", fontsize=8,
    )
    for category in ("Depleted in CO", "Enriched in CO"):
        hits = table.loc[table["Category"] == category].copy()
        hits["Absolute LFC"] = hits["Mean LFC"].abs()
        hits = hits.sort_values(["FDR", "Absolute LFC"], ascending=[True, False])
        for offset, (_, gene) in enumerate(hits.head(labels_per_direction).iterrows()):
            left = gene["Mean LFC"] < 0
            axis.annotate(
                gene["GENE"], (gene["Mean LFC"], gene["Significance"]),
                xytext=(-12 if left else 12, 12 + offset * 14),
                textcoords="offset points", ha="right" if left else "left",
                fontsize=8, arrowprops={"arrowstyle": "-", "color": COLORS[category], "lw": 0.6},
            )
    axis.set_title(f"DrugZ: CO vs SA at {timepoint}\nDirection-specific FDR ≤ {fdr_threshold:g}")
    axis.set_xlabel("Mean gene log2 fold change (CO / SA)")
    axis.set_ylabel("−log10(direction-specific FDR)")
    axis.margins(x=0.2, y=0.25)
    axis.legend(frameon=False, fontsize=9, loc="upper right")
    sns.despine(ax=axis)
    output_path = Path(output_path)
    if standalone:
        axis.set_ylim(bottom=-0.05)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close(figure)
    print(f"{timepoint}:\n{table['Category'].value_counts().to_string()}")
    return output_path


def plot_all_timepoints(
    input_dir=BASE / "output",
    output_path=BASE / "output/SA_CO_T1_T2_volcano.png",
    fdr_threshold=0.1,
    labels_per_direction=5,
) -> Path:
    """Save T1 and T2 volcano panels, with CO as treatment and SA as control."""
    input_dir = Path(input_dir)
    timepoints = ("T1", "T2")
    missing = [
        input_dir / f"SA_CO_{timepoint}_{suffix}.tsv"
        for timepoint in timepoints
        for suffix in ("drugz", "foldchange")
        if not (input_dir / f"SA_CO_{timepoint}_{suffix}.tsv").is_file()
    ]
    if missing:
        raise FileNotFoundError(
            "Generate the DrugZ results and fold changes for all timepoints first. "
            "Missing files:\n" + "\n".join(str(path) for path in missing)
        )
    figure, axes = plt.subplots(
        1, 2, figsize=(14, 7), constrained_layout=True, sharex=True, sharey=True
    )
    try:
        for axis, timepoint in zip(axes, timepoints):
            plot_volcano(
                input_path=input_dir / f"SA_CO_{timepoint}_drugz.tsv",
                foldchange_path=input_dir / f"SA_CO_{timepoint}_foldchange.tsv",
                fdr_threshold=fdr_threshold,
                labels_per_direction=labels_per_direction,
                timepoint=timepoint,
                axis=axis,
            )
        # Fix the shared lower bound only after every panel has autoscaled.
        axes[0].set_ylim(bottom=-0.05)
        figure.suptitle("CO vs SA: gene-level depletion and enrichment")
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
    finally:
        plt.close(figure)
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=BASE / "output")
    parser.add_argument("--output", type=Path, default=BASE / "output/SA_CO_T1_T2_volcano.png")
    parser.add_argument("--fdr", type=float, default=0.1)
    parser.add_argument("--labels", type=int, default=5, help="Maximum labels per significant direction")
    args = parser.parse_args()
    print(f"Saved volcano plots to {plot_all_timepoints(args.input_dir, args.output, args.fdr, args.labels)}")
