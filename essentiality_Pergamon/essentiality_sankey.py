#!/usr/bin/env python3
"""Plot the standalone Pergamon gene-cutoff Sankey across all three timepoints."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, PathPatch, Rectangle
from matplotlib.path import Path as PlotPath
import numpy as np
import pandas as pd

if __package__:
    from . import essentiality_distr as distributions
else:
    import essentiality_distr as distributions


BASE = Path(__file__).resolve().parent
TIMEPOINTS = ("pulse_1", "pulse_2", "end_point")


def read_gene_categories(essential_path, non_essential_path, alexandria_path):
    """Use the KDE category priority: essential, nonessential, Alexandria, other."""
    essential = distributions.read_reference_ids(essential_path)
    nonessential = distributions.read_reference_ids(non_essential_path) - essential
    alexandria = pd.read_csv(
        alexandria_path, sep="\t", usecols=["id", "neg|lfc"], dtype={"id": "string"}
    )
    alexandria["neg|lfc"] = pd.to_numeric(alexandria["neg|lfc"], errors="raise")
    if alexandria["id"].isna().any() or not np.isfinite(alexandria["neg|lfc"]).all():
        raise ValueError(f"{alexandria_path}: gene symbols and finite neg|lfc values are required")
    negative = set(alexandria.loc[alexandria["neg|lfc"] < 0, "id"].str.strip())
    negative -= essential | nonessential
    return (
        ("Essential (CEGv2)", essential, distributions.ESSENTIAL_COLOR),
        ("Nonessential (NEGv1)", nonessential, distributions.NON_ESSENTIAL_COLOR),
        ("Alexandria LFC < 0 (excluding references)", negative, distributions.ALEXANDRIA_NEGATIVE_COLOR),
    )


def plot_category_sankey(axis, threshold_genes, measured_genes, lfc_thresholds, reference_categories):
    """Split pass/fail nodes and flows into persistent, nonoverlapping categories."""
    common = set.intersection(*(measured_genes[time] for time in TIMEPOINTS))
    if not common:
        raise ValueError("The Sankey requires genes measured at all three timepoints")
    categories = [(label, genes & common, color) for label, genes, color in reference_categories]
    assigned = set()
    for label, genes, _ in categories:
        if assigned & genes:
            raise ValueError(f"Overlapping Sankey gene categories: {label}")
        assigned |= genes
    categories.append(("Other genes", common - assigned, distributions.OTHER_COLOR))
    total = len(common)
    gap, width = total * 0.08, 0.07
    states = {
        time: {True: common & threshold_genes[time], False: common - threshold_genes[time]}
        for time in TIMEPOINTS
    }
    nodes = {}
    for stage, time in enumerate(TIMEPOINTS):
        for passes in (True, False):
            count = len(states[time][passes])
            bottom = len(states[time][False]) + gap if passes else 0
            offset = bottom
            for label, genes, color in categories:
                category_count = len(states[time][passes] & genes)
                nodes[stage, passes, label] = offset
                axis.add_patch(Rectangle(
                    (stage - width / 2, offset), width, category_count,
                    facecolor=color, edgecolor="white", linewidth=0.5, zorder=3,
                ))
                offset += category_count
            status = "Passes cutoff" if passes else "Does not pass"
            axis.text(
                stage, bottom + count / 2, f"{status}\nn={count:,}",
                ha="center", va="center", fontsize=8, zorder=4,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 2},
            )
        axis.text(
            stage, total * 1.13, f"{time}\nLFC ≤ {lfc_thresholds[time]}",
            ha="center", fontsize=10,
        )

    transitions = []
    for stage, (first, second) in enumerate(zip(TIMEPOINTS, TIMEPOINTS[1:])):
        for label, genes, color in categories:
            outgoing = {state: nodes[stage, state, label] for state in (True, False)}
            incoming = {state: nodes[stage + 1, state, label] for state in (True, False)}
            for source in (True, False):
                for target in (True, False):
                    count = len(genes & states[first][source] & states[second][target])
                    transitions.append({
                        "From": first, "To": second, "Category": label,
                        "Source passes": source, "Target passes": target, "Genes": count,
                    })
                    if not count:
                        continue
                    left, right = stage + width / 2, stage + 1 - width / 2
                    low_left, low_right = outgoing[source], incoming[target]
                    high_left, high_right = low_left + count, low_right + count
                    middle = (left + right) / 2
                    vertices = [
                        (left, low_left), (middle, low_left), (middle, low_right), (right, low_right),
                        (right, high_right), (middle, high_right), (middle, high_left), (left, high_left),
                        (left, low_left),
                    ]
                    codes = [PlotPath.MOVETO, *([PlotPath.CURVE4] * 3), PlotPath.LINETO,
                             *([PlotPath.CURVE4] * 3), PlotPath.CLOSEPOLY]
                    axis.add_patch(PathPatch(
                        PlotPath(vertices, codes), facecolor=color,
                        alpha=0.9 if label in {"Essential (CEGv2)", "Nonessential (NEGv1)"} else 0.5,
                        edgecolor="none", zorder=1,
                    ))
                    outgoing[source] += count
                    incoming[target] += count
    axis.legend(
        handles=[Patch(facecolor=color, label=f"{label} (n={len(genes):,})")
                 for label, genes, color in categories],
        loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2,
        frameon=False, fontsize=9,
    )
    axis.set_title(
        f"Gene transitions across LFC cutoffs — {total:,} genes measured at all stages",
        fontsize=11, pad=15,
    )
    axis.set(xlim=(-0.25, 2.25), ylim=(-total * 0.05, total * 1.3))
    axis.axis("off")
    return pd.DataFrame(transitions)


def plot_transition_overlap(axis, threshold_genes, measured_genes, lfc_thresholds):
    """Compare genes gaining cutoff status at pulse_2 with those losing it later."""
    common = set.intersection(*(measured_genes[time] for time in TIMEPOINTS))
    gained = (threshold_genes["pulse_2"] - threshold_genes["pulse_1"]) & common
    lost = (threshold_genes["pulse_2"] - threshold_genes["end_point"]) & common
    distributions.plot_gene_overlap(
        axis, gained, lost,
        f"pulse_1 > {lfc_thresholds['pulse_1']}; pulse_2 ≤ {lfc_thresholds['pulse_2']}",
        f"pulse_2 ≤ {lfc_thresholds['pulse_2']}; end_point > {lfc_thresholds['end_point']}",
    )
    axis.set_title("Overlap: gain at pulse_2 vs loss at end_point", fontsize=11)
    return gained, lost


def plot_reverse_transition_overlap(axis, threshold_genes, measured_genes, lfc_thresholds):
    """Compare genes losing cutoff status at pulse_2 with those gaining it later."""
    common = set.intersection(*(measured_genes[time] for time in TIMEPOINTS))
    lost = (threshold_genes["pulse_1"] - threshold_genes["pulse_2"]) & common
    gained = (threshold_genes["end_point"] - threshold_genes["pulse_2"]) & common
    distributions.plot_gene_overlap(
        axis, lost, gained,
        f"pulse_1 ≤ {lfc_thresholds['pulse_1']}; pulse_2 > {lfc_thresholds['pulse_2']}",
        f"pulse_2 > {lfc_thresholds['pulse_2']}; end_point ≤ {lfc_thresholds['end_point']}",
    )
    axis.set_title("Overlap: loss at pulse_2 vs gain at end_point", fontsize=11)
    return lost, gained


def plot_essentiality_sankey(
    input_dir=BASE,
    output_path=BASE / "output/essentiality_sankey.png",
    lfc_cutoff=-3,
    essential_path="/home/fuchs/agmisc/martinez/bagel/CEGv2.txt",
    non_essential_path="/home/fuchs/agmisc/martinez/bagel/NEGv1.txt",
    alexandria_path=BASE.parent / "processed_Alexandria/iPSCs-SAXL_LFC.gene_summary.txt",
) -> Path:
    """Plot original and category-colored Sankeys above both Venn overlaps."""
    if not np.isfinite(lfc_cutoff):
        raise ValueError("The LFC cutoff must be finite")
    categories = read_gene_categories(essential_path, non_essential_path, alexandria_path)
    threshold_genes = {}
    measured_genes = {}
    lfc_thresholds = dict.fromkeys(TIMEPOINTS, lfc_cutoff)
    for timepoint in TIMEPOINTS:
        path = Path(input_dir) / f"lib_WT_{timepoint}" / "lib_WT.foldchange"
        replicate_columns = [f"WT_rep1_{timepoint}", f"WT_rep2_{timepoint}"]
        table = pd.read_csv(path, sep="\t", usecols=["GENE", *replicate_columns])
        table["GENE"] = table["GENE"].astype("string").str.strip()
        table[replicate_columns] = table[replicate_columns].apply(
            pd.to_numeric, errors="raise"
        )
        if table["GENE"].isna().any() or not np.isfinite(
            table[replicate_columns].to_numpy(dtype=float)
        ).all():
            raise ValueError(f"{path}: gene symbols and finite replicate LFCs are required")
        table["LFC"] = table[replicate_columns].mean(axis=1)
        gene_means = table.groupby("GENE")["LFC"].mean()
        measured_genes[timepoint] = set(gene_means.index)
        threshold_genes[timepoint] = set(gene_means.index[gene_means <= lfc_cutoff])

    figure = plt.figure(figsize=(15, 17), constrained_layout=True)
    grid = figure.add_gridspec(3, 2, height_ratios=(1.3, 1.3, 1))
    original_axis = figure.add_subplot(grid[0, :])
    axis = figure.add_subplot(grid[1, :])
    reverse_venn_axis = figure.add_subplot(grid[2, 0])
    venn_axis = figure.add_subplot(grid[2, 1])
    try:
        distributions.plot_gene_sankey(
            original_axis, threshold_genes, measured_genes, lfc_thresholds
        )
        original_axis.set_title(
            original_axis.get_title() + "\nColored by cutoff status", fontsize=11, pad=15
        )
        transitions = plot_category_sankey(
            axis, threshold_genes, measured_genes, lfc_thresholds, categories
        )
        print("Sankey transitions:\n" + transitions.to_string(index=False))
        gained, lost = plot_transition_overlap(
            venn_axis, threshold_genes, measured_genes, lfc_thresholds
        )
        print(
            f"Gain at pulse_2: {len(gained):,}; loss at end_point: {len(lost):,}; "
            f"shared genes: {len(gained & lost):,}"
        )
        lost, gained = plot_reverse_transition_overlap(
            reverse_venn_axis, threshold_genes, measured_genes, lfc_thresholds
        )
        print(
            f"Loss at pulse_2: {len(lost):,}; gain at end_point: {len(gained):,}; "
            f"shared genes: {len(lost & gained):,}"
        )
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
    finally:
        plt.close(figure)
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=BASE)
    parser.add_argument("--output", type=Path, default=BASE / "output/essentiality_sankey.png")
    parser.add_argument("--lfc-cutoff", type=float, default=-3)
    parser.add_argument("--essential", type=Path, default=Path("/home/fuchs/agmisc/martinez/bagel/CEGv2.txt"))
    parser.add_argument("--non-essential", type=Path, default=Path("/home/fuchs/agmisc/martinez/bagel/NEGv1.txt"))
    parser.add_argument("--alexandria", type=Path, default=BASE.parent / "processed_Alexandria/iPSCs-SAXL_LFC.gene_summary.txt")
    args = parser.parse_args()
    output = plot_essentiality_sankey(
        args.input_dir, args.output, args.lfc_cutoff,
        args.essential, args.non_essential, args.alexandria,
    )
    print(f"Saved Sankey plot to {output}")
