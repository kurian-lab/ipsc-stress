#!/usr/bin/env python3
"""Plot pulse_2 DrugZ results for WT vs SA, WT vs CO, and SA vs CO."""

import argparse
from pathlib import Path
from typing import cast


import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
COLORS = {
    "Not significant": "#c8d3da",
    "depleted": "#bc556f",
    "enriched": "#6da9b9",
}
COMPARISONS = (
    ("WT vs SA", "WT_SA", "WT", "SA"),
    ("WT vs CO", "WT_CO", "WT", "CO"),
    ("SA vs CO", "SA_CO", "SA", "CO"),
)


def load_comparison(input_path: Path, foldchange_path: Path) -> pd.DataFrame:
    """Join pulse_2 gene-level fold changes to the matching DrugZ results."""
    table = pd.read_csv(input_path, sep="\t")
    required = {"GENE", "fdr_synth", "fdr_supp"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")

    foldchanges = pd.read_csv(
        foldchange_path, sep="\t", usecols=lambda col: col in {"GENE", "fc_0", "fc_1"}
    )
    missing = {"GENE", "fc_0"} - set(foldchanges.columns)
    if missing:
        raise ValueError(f"Missing columns in {foldchange_path}: {', '.join(sorted(missing))}")

    fc_columns = [col for col in ("fc_0", "fc_1") if col in foldchanges.columns]
    guide_lfc = foldchanges[fc_columns].apply(pd.to_numeric, errors="raise")
    if bool(foldchanges["GENE"].isna().any()) or not bool(
        np.isfinite(guide_lfc.to_numpy(dtype=float)).all()
    ):
        raise ValueError("Guide fold changes must contain gene names and finite LFC values")

    foldchanges["Mean LFC"] = guide_lfc.mean(axis=1)
    gene_lfc = cast(
        pd.DataFrame,
        foldchanges.groupby("GENE", as_index=False)["Mean LFC"].mean(),
    )
    table = table.merge(gene_lfc, on="GENE", how="left", validate="one_to_one")
    numeric_columns = ["Mean LFC", "fdr_synth", "fdr_supp"]
    table[numeric_columns] = table[numeric_columns].apply(pd.to_numeric, errors="raise")
    if table.empty or not np.isfinite(table[numeric_columns].to_numpy(dtype=float)).all():
        raise ValueError("Every DrugZ gene must have finite mean LFC and FDR values")
    fdr_values = table[["fdr_synth", "fdr_supp"]].to_numpy(dtype=float)
    if not bool(((fdr_values >= 0) & (fdr_values <= 1)).all()):
        raise ValueError("FDR values must be between zero and one")

    table["FDR"] = np.where(table["Mean LFC"] < 0, table["fdr_synth"], table["fdr_supp"])
    return table


def plot_volcano(
    input_path=BASE / "WT_SA/WT_SA_pulse_2_drugz.tsv",
    output_path=BASE / "pulse_2_WT_SA_volcano.png",
    fdr_threshold=0.2,
    labels_per_direction=5,
    foldchange_path=BASE / "WT_SA/WT_SA_pulse_2_foldchange.tsv",
    timepoint="pulse_2",
    axis=None,
    comparison="WT vs SA",
    control="WT",
    treatment="SA",
) -> Path:
    """Plot mean gene LFC against direction-specific DrugZ FDR."""
    if not 0 < fdr_threshold < 1:
        raise ValueError("FDR threshold must be between zero and one")
    if labels_per_direction < 0:
        raise ValueError("Number of labels must be nonnegative")

    table = load_comparison(input_path, foldchange_path)
    # Bound exact zero FDRs at the smallest positive reported value for plotting.
    positive_fdr = table.loc[table["FDR"] > 0, "FDR"]
    floor = (
        min(float(positive_fdr.min()), fdr_threshold / 10)
        if not positive_fdr.empty
        else 1e-300
    )
    table["Significance"] = -np.log10(table["FDR"].clip(lower=floor))

    depleted_label = f"Depleted in {treatment}"
    enriched_label = f"Enriched in {treatment}"
    table["Category"] = "Not significant"
    table.loc[
        (table["Mean LFC"] < 0) & (table["FDR"] <= fdr_threshold), "Category"
    ] = depleted_label
    table.loc[
        (table["Mean LFC"] > 0) & (table["FDR"] <= fdr_threshold), "Category"
    ] = enriched_label
    category_colors = {
        "Not significant": COLORS["Not significant"],
        depleted_label: COLORS["depleted"],
        enriched_label: COLORS["enriched"],
    }

    standalone = axis is None
    figure = None
    if standalone:
        figure, axis = plt.subplots(figsize=(9, 7), constrained_layout=True)
    for category, color in category_colors.items():
        subset = table.loc[table["Category"] == category]
        sns.scatterplot(
            data=subset,
            x="Mean LFC",
            y="Significance",
            ax=axis,
            color=color,
            s=14 if category == "Not significant" else 28,
            alpha=0.45 if category == "Not significant" else 0.9,
            linewidth=0,
            label=f"{category} (n={len(subset):,})",
            rasterized=True,
        )

    axis.axvline(0, color="grey", linestyle="--", linewidth=0.8)
    threshold_y = -np.log10(fdr_threshold)
    axis.axhline(threshold_y, color="grey", linestyle="--", linewidth=0.8)
    axis.text(
        0.02,
        threshold_y,
        f"FDR = {fdr_threshold:g}",
        transform=axis.get_yaxis_transform(),
        va="bottom",
        fontsize=8,
    )
    for category in (depleted_label, enriched_label):
        hits = table.loc[table["Category"] == category].copy()
        hits["Absolute LFC"] = hits["Mean LFC"].abs()
        hits = hits.sort_values(["FDR", "Absolute LFC"], ascending=[True, False])
        for offset, (_, gene) in enumerate(hits.head(labels_per_direction).iterrows()):
            left = gene["Mean LFC"] < 0
            axis.annotate(
                gene["GENE"],
                (gene["Mean LFC"], gene["Significance"]),
                xytext=(-12 if left else 12, 12 + offset * 14),
                textcoords="offset points",
                ha="right" if left else "left",
                fontsize=8,
                arrowprops={
                    "arrowstyle": "-",
                    "color": category_colors[category],
                    "lw": 0.6,
                },
            )

    axis.set_title(
        f"DrugZ: {comparison} at {TIMEPOINT_LABELS.get(timepoint, timepoint)}\n"
        f"Direction-specific FDR ≤ {fdr_threshold:g}"
    )
    axis.set_xlabel(
        f"Mean gene log2 fold change (← depleted in {treatment} | "
        f"enriched in {treatment} →)"
    )
    axis.set_ylabel("−log10(direction-specific FDR)")
    axis.margins(x=0.2, y=0.25)
    axis.legend(frameon=False, fontsize=8, loc="upper right")
    sns.despine(ax=axis)

    output_path = Path(output_path)
    if standalone:
        assert figure is not None
        axis.set_ylim(bottom=-0.05)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close(figure)
    print(
        f"{comparison} ({TIMEPOINT_LABELS.get(timepoint, timepoint)}):\n"
        f"{table['Category'].value_counts().to_string()}"
    )
    return output_path


def plot_all_comparisons(
    input_dir=BASE,
    output_path=BASE / "pulse_2_WT_SA_WT_CO_SA_CO_volcano.png",
    fdr_threshold=0.2,
    labels_per_direction=5,
) -> Path:
    """Save the three pulse_2 comparison volcano plots side by side."""
    input_dir = Path(input_dir)
    paths = []
    for _, directory, _, _ in COMPARISONS:
        comparison_dir = input_dir / directory
        paths.extend(
            comparison_dir / f"{directory}_pulse_2_{suffix}.tsv"
            for suffix in ("drugz", "foldchange")
        )
    missing = [path for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Missing pulse_2 DrugZ input files:\n" + "\n".join(str(path) for path in missing)
        )

    figure, axes = plt.subplots(
        1, 3, figsize=(24, 8), constrained_layout=True, sharex=True, sharey=True
    )
    try:
        for axis, (comparison, directory, control, treatment) in zip(axes, COMPARISONS):
            comparison_dir = input_dir / directory
            plot_volcano(
                input_path=comparison_dir / f"{directory}_pulse_2_drugz.tsv",
                foldchange_path=comparison_dir / f"{directory}_pulse_2_foldchange.tsv",

                fdr_threshold=fdr_threshold,
                labels_per_direction=labels_per_direction,
                timepoint="pulse_2",
                axis=axis,
                comparison=comparison,
                control=control,
                treatment=treatment,
            )
        # Fix the shared lower bound only after every panel has autoscaled.
        axes[0].set_ylim(bottom=-0.05)
        figure.suptitle("pulse_2: gene-level depletion and enrichment", fontsize=16)
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
    finally:
        plt.close(figure)
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=BASE)
    parser.add_argument(
        "--output",
        type=Path,
        default=BASE / "pulse_2_WT_SA_WT_CO_SA_CO_volcano.png",
    )
    parser.add_argument("--fdr", type=float, default=0.2)
    parser.add_argument(
        "--labels",
        type=int,
        default=10,
        help="Maximum labels per significant direction and panel",
    )
    args = parser.parse_args()
    print(
        "Saved volcano plots to "
        f"{plot_all_comparisons(args.input_dir, args.output, args.fdr, args.labels)}"
    )
