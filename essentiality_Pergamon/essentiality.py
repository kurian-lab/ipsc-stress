#!/usr/bin/env python3
"""Reproduce the BAGEL2 summary plots for the WT library."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


CONTROLS = {
    "CONTROL_C_AAVS1",
    "SuperCutter",
    "LacZ",
    "Non-Targeting-Control",
    "EGFP",
    "luciferase",
}
FDR_THRESHOLD = 0.1
LFC_THRESHOLD = -3
ESSENTIAL_COLOR = "#8c78b8"
NON_ESSENTIAL_COLOR = "#6da9b9"
CONTROL_COLOR = "#c8d3da"
ORANGE_HIT_COLOR = "#ffcaa6"
HIGH_HIT_COLOR = "#bc556f"
THRESHOLD_COLOR = "grey"


def read_table(path: Path, required: Iterable[str]) -> pd.DataFrame:
    """Read a tab-separated BAGEL table and validate its required columns."""
    if not path.is_file():
        raise FileNotFoundError(f"Input file not found: {path}")
    table = pd.read_csv(path, sep="\t")
    missing = set(required) - set(table.columns)
    if missing:
        raise ValueError(f"{path} is missing columns: {', '.join(sorted(missing))}")
    return table


def read_reference_genes(path: Path) -> set[str]:
    """Read a BAGEL reference file, using its first column as the gene name."""
    table = read_table(path, ())
    if table.empty:
        raise ValueError(f"Reference gene file is empty: {path}")
    return set(table.iloc[:, 0].dropna().astype(str))


def load_bagel_tables(
    bf_path: Path, pr_path: Path
) -> pd.DataFrame:
    """Merge and validate the Bayes-factor and precision/recall tables."""
    bf = read_table(bf_path, ("GENE", "BF")).rename(columns={"GENE": "Gene"})
    pr = read_table(pr_path, ("Gene", "BF", "Recall", "Precision", "FDR"))
    if bf["Gene"].duplicated().any() or pr["Gene"].duplicated().any():
        raise ValueError("BAGEL tables contain duplicate gene names")

    bf_values = bf.set_index("Gene")["BF"].astype(float)
    pr_values = pr.set_index("Gene")["BF"].astype(float)
    if set(bf_values) != set(pr_values):
        raise ValueError("lib_WT_bf and lib_WT_pr contain different genes")
    if not np.allclose(
        bf_values.sort_index().to_numpy(),
        pr_values.sort_index().to_numpy(),
    ):
        raise ValueError("Bayes factors differ between lib_WT_bf and lib_WT_pr")

    result = pr.copy()
    for column in ("BF", "Recall", "Precision", "FDR"):
        result[column] = pd.to_numeric(result[column], errors="raise")
    result = result[~result["Gene"].isin(CONTROLS)].copy()
    return result.sort_values("BF", ascending=False, kind="stable").reset_index(drop=True)


def load_guide_points(
    path: Path, genes: set[str], timepoint: str = "pulse_1"
) -> pd.DataFrame:
    """Take the first two guides, averaging replicates for the given timepoint."""
    replicate_columns = [f"WT_rep1_{timepoint}", f"WT_rep2_{timepoint}"]
    table = read_table(path, ("GENE", *replicate_columns))
    for column in replicate_columns:
        table[column] = pd.to_numeric(table[column], errors="raise")
    table["Guide LFC"] = table[replicate_columns].mean(axis=1)

    points = []
    for gene, group in table[table["GENE"].isin(genes)].groupby("GENE", sort=False):
        if len(group) < 2:
            continue
        first_two = group.iloc[:2]
        points.append(
            {
                "Gene": gene,
                "Guide 1": first_two.iloc[0]["Guide LFC"],
                "Guide 2": first_two.iloc[1]["Guide LFC"],
            }
        )
    return pd.DataFrame(points)


def fdr_bf_threshold(table: pd.DataFrame) -> float:
    """Return the lowest BF in the PR table with FDR at or below 0.05."""
    eligible = table.loc[table["FDR"] <= FDR_THRESHOLD, "BF"]
    if eligible.empty:
        raise ValueError("No genes meet the requested FDR threshold")
    return float(eligible.min())


def both_guides_depleted(points: pd.DataFrame) -> pd.Series:
    return points["Guide 1"].le(LFC_THRESHOLD) & points["Guide 2"].le(LFC_THRESHOLD)


def save_gene_lists(
    table: pd.DataFrame,
    points: pd.DataFrame,
    fdr_output: Path,
    both_depleted_output: Path,
) -> None:
    """Save FDR hits and the subset where both guides meet the LFC cutoff."""
    fdr_hits = table.loc[
        table["FDR"] <= FDR_THRESHOLD,
        ["Gene", "BF", "Precision", "FDR"],
    ]
    fdr_hits.to_csv(fdr_output, sep="\t", index=False)

    point_values = points.merge(
        table[["Gene", "BF", "Precision", "FDR"]],
        on="Gene",
        how="inner",
    )
    both_depleted = point_values.loc[
        (point_values["FDR"] <= FDR_THRESHOLD) & both_guides_depleted(point_values),
        ["Gene", "BF", "Precision", "FDR", "Guide 1", "Guide 2"],
    ]
    both_depleted.to_csv(both_depleted_output, sep="\t", index=False)


def plot_ranked_bf(
    axis: plt.Axes,
    table: pd.DataFrame,
    essential_genes: set[str],
    non_essential_genes: set[str],
) -> int:
    values = table["BF"].to_numpy()
    genes = table["Gene"].to_numpy()
    ranks = np.arange(1, len(table) + 1)
    bf_threshold = fdr_bf_threshold(table)
    fdr_count = int((table["FDR"] <= FDR_THRESHOLD).sum())

    axis.plot(ranks, values, color="#5e6876", linewidth=1.35)
    axis.axhline(bf_threshold, color=THRESHOLD_COLOR, linestyle="--", linewidth=1)
    axis.set_xlim(0, len(table) + 250)
    axis.set_ylim(min(values.min() - 3, -23), max(values.max() + 2, 17))
    axis.fill_between(
        ranks,
        bf_threshold,
        values,
        where=values >= bf_threshold,
        interpolate=True,
        color=THRESHOLD_COLOR,
        alpha=0.10,
        zorder=0,
    )
    axis.set_xlabel("Gene rank (most depleted first)")
    axis.set_ylabel("BAGEL2 Bayes factor")
    axis.set_title("A  Ranked Bayes factors with reference genes", loc="left", fontsize=10)
    axis.grid(color="#e6eaed", linewidth=0.6)
    axis.set_axisbelow(True)

    y_min = axis.get_ylim()[0]
    rug_y = (y_min + 0.9, y_min + 2.4)
    for geneset, y, color in (
        (essential_genes, rug_y[1], ESSENTIAL_COLOR),
        (non_essential_genes, rug_y[0], NON_ESSENTIAL_COLOR),
    ):
        positions = [rank for rank, gene in zip(ranks, genes) if gene in geneset]
        axis.vlines(positions, y - 0.45, y + 0.45, color=color, linewidth=0.45)
    label_x = len(table) + 500
    label_box = dict(facecolor="white", edgecolor="none", pad=0.2)
    axis.text(
        label_x + 15,
        y_min + 2.0,
        "CEGv2",
        color=ESSENTIAL_COLOR,
        ha="left",
        va="center",
        fontsize=8,
        bbox=label_box,
    )
    axis.text(
        label_x + 40,
        y_min + 0.45,
        "NEGv1",
        color=NON_ESSENTIAL_COLOR,
        ha="left",
        va="center",
        fontsize=8,
        bbox=label_box,
    )
    axis.text(
        fdr_count + 35,
        bf_threshold + 0.5,
        f"FDR <= {FDR_THRESHOLD:.2f}: {fdr_count:,} genes",
        color=THRESHOLD_COLOR,
        fontsize=8,
    )
    axis.text(
        len(table) - 2000,
        bf_threshold + 0.5,
        f"BF {bf_threshold:.3f}",
        color=THRESHOLD_COLOR,
        fontsize=8,
    )
    return fdr_count


def plot_guide_concordance(
    axis: plt.Axes,
    points: pd.DataFrame,
    table: pd.DataFrame,
) -> None:
    fdr = table.set_index("Gene")["FDR"]
    points = points[points["Gene"].isin(fdr.index)].copy()
    points["FDR"] = points["Gene"].map(fdr)
    fdr_hits = points["FDR"] <= FDR_THRESHOLD
    depleted = both_guides_depleted(points)
    orange_mask = fdr_hits & ~depleted
    high_mask = fdr_hits & depleted
    categories = [
        ("Non significant", points["FDR"] > FDR_THRESHOLD, CONTROL_COLOR),
        (f"FDR <= {FDR_THRESHOLD}, not both LFCs <= {LFC_THRESHOLD}", orange_mask, ORANGE_HIT_COLOR),
        (f"FDR <= {FDR_THRESHOLD}, both LFCs <= {LFC_THRESHOLD}", high_mask, HIGH_HIT_COLOR),
    ]
    for _, mask, color in categories:
        axis.scatter(
            points.loc[mask, "Guide 1"],
            points.loc[mask, "Guide 2"],
            s=3,
            color=color,
            alpha=0.46 if color == CONTROL_COLOR else 0.7,
            linewidths=0,
            rasterized=True,
        )
    guide_values = points[["Guide 1", "Guide 2"]].to_numpy(dtype=float)
    data_min = np.floor(np.nanmin(guide_values))
    data_max = np.ceil(np.nanmax(guide_values))
    if data_min == data_max:
        data_min -= 1
        data_max += 1
    axis.plot(
        [data_min, data_max],
        [data_min, data_max],
        color="#7b8790",
        linestyle="--",
        linewidth=0.8,
    )
    axis.set_xlim(data_min, data_max)
    axis.set_ylim(data_min, data_max)
    axis.set_xlabel("Guide 1 log2 fold change (WT vs library)")
    axis.set_ylabel("Guide 2 log2 fold change")
    axis.set_title("B  Guide concordance", loc="left", fontsize=10)
    axis.grid(color="#e6eaed", linewidth=0.6)
    axis.set_axisbelow(True)
    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=color,
            markeredgewidth=0,
            markersize=4,
            label=f"{label} (n={count:,})",
        )
        for (label, _, color), count in zip(
            categories,
            [
                int((table["FDR"] > FDR_THRESHOLD).sum()),
                int(orange_mask.sum()),
                int(high_mask.sum()),
            ],
        )
    ]
    axis.legend(handles=legend_handles, loc="upper left", frameon=False, fontsize=8)

TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}


def create_plot(
    input_dir: Path,
    essential_path: Path,
    non_essential_path: Path,
    output_path: Path,
    lists_output_dir: Path,
) -> None:
    """Plot pulse_1, pulse_2 and end_point as rows and save per-timepoint lists."""
    essential_genes = read_reference_genes(essential_path)
    non_essential_genes = read_reference_genes(non_essential_path)
    lists_output_dir.mkdir(parents=True, exist_ok=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(3, 2, figsize=(16, 18), dpi=150)
    figure.subplots_adjust(top=0.94, hspace=0.45, wspace=0.35)

    for row, timepoint in enumerate(("pulse_1", "pulse_2", "end_point")):
        case_dir = input_dir / f"lib_WT_{timepoint}"
        table = load_bagel_tables(case_dir / "lib_WT_bf", case_dir / "lib_WT_pr")
        points = load_guide_points(
            case_dir / "lib_WT.foldchange", set(table["Gene"]), timepoint
        )
        save_gene_lists(
            table,
            points,
            lists_output_dir / f"genes_significant_fdr_{FDR_THRESHOLD}_WT_{timepoint}.tsv",
            lists_output_dir / f"both_guides_WT_{timepoint}.tsv",
        )
        axis_a, axis_b = axes[row]
        fdr_count = plot_ranked_bf(axis_a, table, essential_genes, non_essential_genes)
        plot_guide_concordance(axis_b, points, table)
        axis_a.set_title(
            f"{TIMEPOINT_LABELS[timepoint]} — Ranked Bayes factors\n"
            f"{fdr_count:,} FDR hits / {len(table):,} genes",
            loc="left", fontsize=10,
        )
        axis_b.set_title(f"{TIMEPOINT_LABELS[timepoint]} — Guide concordance", loc="left", fontsize=10)
        for axis in (axis_a, axis_b):
            axis.spines["top"].set_visible(False)
            axis.spines["right"].set_visible(False)

    figure.suptitle(
        "BAGEL2: depleted genes in WT vs Pergamon library — pulse_1, pulse_2, end_point\n"
        f"FDR <= {FDR_THRESHOLD:.2f} | controls excluded",
        fontsize=12,
        fontweight="bold",
    )
    figure.savefig(output_path, bbox_inches="tight")
    plt.close(figure)


def parse_args() -> argparse.Namespace:
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir", type=Path, default=base,
        help="Directory containing lib_WT_pulse_1, lib_WT_pulse_2 and lib_WT_end_point",
    )
    parser.add_argument("--essential", type=Path, default= "/home/fuchs/agmisc/martinez/bagel/CEGv2.txt")
    parser.add_argument("--non-essential", type=Path, default= "/home/fuchs/agmisc/martinez/bagel/NEGv1.txt")
    parser.add_argument("--output", type=Path, default=base / "output/bagel_hit_fdr_pulse_1_pulse_2_end_point.png")
    parser.add_argument("--lists-output-dir", type=Path, default=base / "output")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    create_plot(
        input_dir=args.input_dir,
        essential_path=args.essential,
        non_essential_path=args.non_essential,
        output_path=args.output,
        lists_output_dir=args.lists_output_dir,
    )
    print(f"Saved plot to {args.output}")


if __name__ == "__main__":
    main()