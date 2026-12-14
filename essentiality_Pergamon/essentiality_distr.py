#!/usr/bin/env python3
"""Compare Pergamon fold-change distributions across WT timepoints."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch, PathPatch, Rectangle
from matplotlib.path import Path as PlotPath
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
ESSENTIAL_COLOR = "#8c78b8"
NON_ESSENTIAL_COLOR = "#6da9b9"
OTHER_COLOR = "#d3d3d3"
ALEXANDRIA_NEGATIVE_COLOR = "#ffcaa6"


def read_reference_ids(path: Path) -> set[str]:
    """Read unique gene symbols from a BAGEL reference table."""
    table = pd.read_csv(path, sep="\t", usecols=["GENE"], dtype=str)
    identifiers = set(table["GENE"].dropna().str.strip()) - {""}
    if not identifiers:
        raise ValueError(f"No gene symbols found in {path}")
    return identifiers


def plot_gene_overlap(axis, first_genes, second_genes, first_label, second_label):
    """Draw a two-set Venn diagram; circle areas are schematic, not proportional."""
    for center, color in ((-0.45, ESSENTIAL_COLOR), (0.45, NON_ESSENTIAL_COLOR)):
        axis.add_patch(Circle((center, 0), 0.8, facecolor=color, alpha=0.3))
    for x, genes in (
        (-0.85, first_genes - second_genes),
        (0, first_genes & second_genes),
        (0.85, second_genes - first_genes),
    ):
        axis.text(x, 0, f"{len(genes):,}", ha="center", va="center", fontsize=12)
    axis.text(-0.65, -0.95, f"{first_label}\n(n={len(first_genes):,})", ha="center", fontsize=9)
    axis.text(0.65, -0.95, f"{second_label}\n(n={len(second_genes):,})", ha="center", fontsize=9)
    axis.set_title("Overlap of genes meeting the LFC cutoffs", fontsize=10)
    axis.set(xlim=(-1.5, 1.5), ylim=(-1.4, 1.1), aspect="equal")
    axis.axis("off")


def plot_gene_sankey(axis, threshold_genes, measured_genes, lfc_thresholds):
    """Draw count-proportional flows for genes measured at all three stages."""
    timepoints = ("pulse_1", "pulse_2", "end_point")
    common_genes = set.intersection(*(measured_genes[time] for time in timepoints))
    if not common_genes:
        raise ValueError("The Sankey requires genes measured at all three timepoints")
    total = len(common_genes)
    gap = total * 0.08
    width = 0.07
    colors = {True: "#bc556f", False: "#c8d3da"}
    states = {
        time: {True: common_genes & threshold_genes[time],
               False: common_genes - threshold_genes[time]}
        for time in timepoints
    }
    nodes = {}
    for stage, time in enumerate(timepoints):
        failed_count = len(states[time][False])
        for passes in (True, False):
            count = len(states[time][passes])
            bottom = failed_count + gap if passes else 0
            nodes[stage, passes] = bottom
            axis.add_patch(Rectangle(
                (stage - width / 2, bottom), width, count,
                facecolor=colors[passes], edgecolor="white", linewidth=0.8, zorder=3,
            ))
            status = "Passes cutoff" if passes else "Does not pass"
            axis.text(
                stage, bottom + count / 2, f"{status}\nn={count:,}",
                ha="center", va="center", fontsize=8, zorder=4,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 2},
            )
        axis.text(
            stage, total + gap + total * 0.05,
            f"{time}\nLFC ≤ {lfc_thresholds[time]}", ha="center", fontsize=10,
        )

    transitions = []
    for stage, (first, second) in enumerate(zip(timepoints, timepoints[1:])):
        outgoing = {state: nodes[stage, state] for state in (True, False)}
        incoming = {state: nodes[stage + 1, state] for state in (True, False)}
        for source in (True, False):
            for target in (True, False):
                count = len(states[first][source] & states[second][target])
                transitions.append({
                    "From": first, "To": second,
                    "Source passes": source, "Target passes": target, "Genes": count,
                })
                if count == 0:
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
                    PlotPath(vertices, codes), facecolor=colors[source], alpha=0.45,
                    edgecolor="white", linewidth=0.5, zorder=1,
                ))
                fraction = 0.25
                label_x = ((1 - fraction) ** 3 * left
                           + 3 * (1 - fraction) * fraction * middle + fraction ** 3 * right)
                smooth = 3 * fraction ** 2 - 2 * fraction ** 3
                label_y = (1 - smooth) * (low_left + count / 2) + smooth * (low_right + count / 2)
                axis.text(
                    label_x, label_y, f"{count:,}", ha="center", va="center", fontsize=8,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 1},
                    zorder=2,
                )
                outgoing[source] += count
                incoming[target] += count
    axis.set_title(
        f"Gene transitions across LFC cutoffs — {total:,} genes measured at all stages",
        fontsize=11, pad=15,
    )
    axis.set(xlim=(-0.25, 2.25), ylim=(-total * 0.05, total * 1.3))
    axis.axis("off")
    return pd.DataFrame(transitions)


def plot_essentiality_distributions(
    input_dir=BASE,
    essential_path="/home/fuchs/agmisc/martinez/bagel/CEGv2.txt",
    non_essential_path="/home/fuchs/agmisc/martinez/bagel/NEGv1.txt",
    output_path=BASE / "output/essentiality_lfc_distributions.png",
    alexandria_path=BASE.parent / "processed_Alexandria/iPSCs-SAXL_LFC.gene_summary.txt",
    raw_counts_path=BASE.parent / "processed_Pergamon/all_guidecounts_hgnc.tsv",
) -> Path:
    """Save KDE panels, cutoff-gene Venn diagrams and a three-stage Sankey.

    Average the two replicates per guide, then average guides per gene.
    Match by gene symbol and normalize each KDE independently. Group priority
    is essential reference, Alexandria neg|lfc < 0, nonessential reference, other.
    Orange curves show Pergamon LFCs, not Alexandria LFCs; no FDR filter is used.
    The pulse_1-only CSV also includes raw read counts averaged across guides
    and the two WT replicates for each timepoint.
    """
    essential_genes = read_reference_ids(essential_path)
    nonessential_genes = read_reference_ids(non_essential_path)
    alexandria = pd.read_csv(
        alexandria_path, sep="\t", usecols=["id", "neg|lfc"], dtype={"id": "string"}
    )
    alexandria["neg|lfc"] = pd.to_numeric(alexandria["neg|lfc"], errors="raise")
    if alexandria["id"].isna().any() or not np.isfinite(alexandria["neg|lfc"]).all():
        raise ValueError(f"{alexandria_path}: gene symbols and finite neg|lfc values are required")
    alexandria_negative = set(
        alexandria.loc[alexandria["neg|lfc"] < 0, "id"].str.strip()
    ) - essential_genes
    nonessential_genes = nonessential_genes - essential_genes - alexandria_negative
    reference_sets = (
        ("Essential (CEGv2)", essential_genes, ESSENTIAL_COLOR),
        ("Nonessential (NEGv1)", nonessential_genes, NON_ESSENTIAL_COLOR),
        ("Alexandria LFC < 0 (excluding CEGv2)", alexandria_negative, ALEXANDRIA_NEGATIVE_COLOR),
    )
    reference_genes = essential_genes | nonessential_genes | alexandria_negative
    # Validate all distributions before creating the figure.
    distributions = []
    threshold_genes = {}
    measured_genes = {}
    gene_means = {}
    lfc_thresholds = {"pulse_1": -3, "pulse_2": -3, "end_point": -3}
    for timepoint in ("pulse_1", "pulse_2", "end_point"):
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
        gene_table = table.groupby("GENE", as_index=False)["LFC"].mean()
        gene_means[timepoint] = gene_table.set_index("GENE")["LFC"]
        measured_genes[timepoint] = set(gene_table["GENE"])
        other_genes = measured_genes[timepoint] - reference_genes
        groups = []
        for label, identifiers, color in (
            ("Other genes", other_genes, OTHER_COLOR), *reference_sets
        ):
            values = gene_table.loc[gene_table["GENE"].isin(identifiers), "LFC"]
            if len(values) < 2 or values.nunique() < 2:
                raise ValueError(f"{path}: insufficient variable gene LFC values for {label}")
            groups.append((label, color, values))
            print(f"{TIMEPOINT_LABELS[timepoint]}: {label}: {len(values):,} matched genes")
        title = f"{TIMEPOINT_LABELS[timepoint]} — Gene fold-change distributions"
        threshold_genes[timepoint] = set(
            gene_table.loc[gene_table["LFC"] <= lfc_thresholds[timepoint], "GENE"]
        )
        threshold_count = len(threshold_genes[timepoint])
        distributions.append((timepoint, title, groups, threshold_count))

    figure = plt.figure(figsize=(15, 17), constrained_layout=True)
    grid = figure.add_gridspec(4, 6, height_ratios=(1.3, 0.35, 1, 1.3))
    axes = [figure.add_subplot(grid[0, :2])]
    axes.extend(
        figure.add_subplot(grid[0, start:start + 2], sharex=axes[0], sharey=axes[0])
        for start in (2, 4)
    )
    for panel_index, (axis, (timepoint, title, groups, threshold_count)) in enumerate(zip(axes, distributions)):
        for label, color, values in groups:
            sns.kdeplot(
                x=values,
                ax=axis,
                color=color,
                fill=True,
                alpha=0.25,
                linewidth=1.6,
                label=f"{label} (n={len(values):,})",
                cut=0,
            )
        axis.axvline(0, color="grey", linestyle="--", linewidth=0.8)
        axis.axvline(lfc_thresholds[timepoint], color="grey", linestyle="--", linewidth=2.5)
        axis.set_title(
            f"{title}\nLFC ≤ {lfc_thresholds[timepoint]}: {threshold_count:,} unique genes"
        )
        axis.set_xlabel("Gene log2 fold change")
        axis.set_ylabel("Density")
        legend_axis = figure.add_subplot(grid[1, panel_index * 2:(panel_index + 1) * 2])
        legend_axis.axis("off")
        handles, labels = axis.get_legend_handles_labels()
        legend_axis.legend(handles, labels, frameon=False, fontsize=8, loc="center")
        axis.legend(
            handles=[
                Patch(
                    facecolor=color, alpha=0.6,
                    label=f"{label} (n={int((values <= lfc_thresholds[timepoint]).sum()):,})",
                )
                for label, color, values in groups
            ],
            title=f"Genes with LFC ≤ {lfc_thresholds[timepoint]}",
            loc="upper left", frameon=False, fontsize=7, title_fontsize=8,
            handlelength=1, labelspacing=0.3,
        )
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
    for column, (first, second) in enumerate((("pulse_1", "pulse_2"), ("pulse_2", "end_point"))):
        axis = figure.add_subplot(grid[2, column * 3:(column + 1) * 3])
        plot_gene_overlap(
            axis, threshold_genes[first], threshold_genes[second],
            f"{first}: LFC ≤ {lfc_thresholds[first]}",
            f"{second}: LFC ≤ {lfc_thresholds[second]}",
        )
        print(f"{first} / {second}: {len(threshold_genes[first] & threshold_genes[second]):,} shared cutoff genes")
    sankey_axis = figure.add_subplot(grid[3, :])
    transitions = plot_gene_sankey(sankey_axis, threshold_genes, measured_genes, lfc_thresholds)
    print("Sankey transitions:\n" + transitions.to_string(index=False))
    figure.suptitle("Pergamon: reference and Alexandria-negative gene distributions — pulse_1, pulse_2, end_point")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    first_only = sorted(threshold_genes["pulse_1"] - threshold_genes["pulse_2"])
    first_only_means = pd.concat(
        [gene_means[time].rename(f"{time}_mean_LFC") for time in ("pulse_1", "pulse_2")],
        axis=1,
    ).reindex(first_only)
    first_only_means["pulse_2_minus_pulse_1_LFC"] = (
        first_only_means["pulse_2_mean_LFC"] - first_only_means["pulse_1_mean_LFC"]
    )
    first_only_means = first_only_means.sort_values(
        "pulse_2_minus_pulse_1_LFC", ascending=False, kind="stable"
    )
    read_columns = [
        f"WT_rep{replicate}_{time}"
        for time in ("pulse_1", "pulse_2") for replicate in (1, 2)
    ]
    raw_counts = pd.read_csv(raw_counts_path, sep="\t", usecols=["Gene", *read_columns])
    raw_counts["Gene"] = raw_counts["Gene"].astype("string").str.strip()
    raw_counts[read_columns] = raw_counts[read_columns].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(raw_counts[read_columns].to_numpy(dtype=float)).all() or (
        raw_counts[read_columns] < 0
    ).any().any():
        raise ValueError(f"{raw_counts_path}: raw read counts must be finite and nonnegative")
    gene_reads = raw_counts.groupby("Gene")[read_columns].mean()
    for time in ("pulse_1", "pulse_2"):
        mean_reads = gene_reads[[f"WT_rep1_{time}", f"WT_rep2_{time}"]].mean(axis=1)
        first_only_means[f"{time}_mean_reads"] = mean_reads.reindex(first_only_means.index)
        if first_only_means[f"{time}_mean_reads"].isna().any():
            raise ValueError(f"{raw_counts_path}: missing raw counts for exported genes at {time}")
    first_only_means.index.name = "GENE"
    csv_path = output_path.parent / "pulse_1_only_vs_pulse_2_gene_foldchanges.csv"
    first_only_means.to_csv(csv_path)
    print(f"Saved {len(first_only_means):,} pulse_1-only genes to {csv_path}")
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return output_path


if __name__ == "__main__":
    print(f"Saved KDE plots to {plot_essentiality_distributions()}")
