#!/usr/bin/env python3
"""Plot WT gene fold changes and correlations of fold changes and read counts."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
GUIDECOUNTS_PATH = BASE.parent / "processed_Pergamon/WT_guidecounts.tsv"
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}


def plot_gene_heatmap(
    foldchange_path=BASE / "lib_WT_pulse_1/lib_WT.foldchange",
    output_path=BASE / "output/gene_foldchange_heatmap.png",
    axis=None,
) -> pd.DataFrame:
    """Average guides per gene and replicates per timepoint; save the heatmap.

    Return the matrix with pulse_1, pulse_2 and end_point columns.
    All genes are retained, ordered by their mean fold change across timepoints.
    """
    timepoints = tuple(TIMEPOINT_LABELS)
    replicate_columns = [
        f"WT_rep{replicate}_{timepoint}"
        for timepoint in timepoints
        for replicate in (1, 2)
    ]
    table = pd.read_csv(foldchange_path, sep="\t")
    missing = {"GENE", *replicate_columns} - set(table.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    table[replicate_columns] = table[replicate_columns].apply(
        pd.to_numeric, errors="raise"
    )
    if table["GENE"].isna().any() or table[replicate_columns].isna().any().any():
        raise ValueError("Gene names and replicate fold changes must not be missing")

    gene_means = table.groupby("GENE")[replicate_columns].mean()
    means = pd.DataFrame(
        {
            timepoint: gene_means[
                [f"WT_rep1_{timepoint}", f"WT_rep2_{timepoint}"]
            ].mean(axis=1)
            for timepoint in timepoints
        }
    )
    if means.empty:
        raise ValueError("No genes available to plot")
    means = means.loc[means.mean(axis=1).sort_values(kind="stable").index[::-1]]

    standalone = axis is None
    if standalone:
        figure, axis = plt.subplots(figsize=(6, 10))
    sns.heatmap(
        means,
        ax=axis,
        cmap="vlag",
        center=0,
        robust=True,
        xticklabels=[TIMEPOINT_LABELS[column] for column in means.columns],
        yticklabels=len(means) <= 50,
        cbar_kws={
            "label": "Mean log2 fold change (WT vs library)",
            "shrink": 0.5,
            "aspect": 25,
        },
    )
    colorbar = axis.collections[-1].colorbar
    colorbar.ax.tick_params(labelsize=8)
    colorbar.ax.yaxis.label.set_size(8)
    axis.set_title("WT gene fold changes across timepoints")
    axis.set_xlabel("Timepoint")
    axis.set_ylabel(f"Genes (n={len(means):,}; ordered by mean fold change)")
    if standalone:
        figure.tight_layout()
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close(figure)
    return means


def _plot_pearson_heatmap(values, output_path, axis, *, title, axis_label) -> pd.DataFrame:
    correlations = values.corr(method="pearson")
    if correlations.isna().any().any():
        raise ValueError("Correlations require at least two observations and nonconstant columns")

    standalone = axis is None
    if standalone:
        figure, axis = plt.subplots(figsize=(6, 5))
    sns.heatmap(
        correlations,
        mask=np.tril(np.ones(correlations.shape, dtype=bool), k=-1),
        ax=axis,
        annot=True,
        xticklabels=correlations.columns,
        yticklabels=correlations.index,
        fmt=".3f",
        cmap="vlag",
        vmin=-1,
        vmax=1,
        center=0,
        square=True,
        cbar_kws={"label": "Pearson correlation (r)", "shrink": 0.5, "aspect": 25},
    )
    colorbar = axis.collections[-1].colorbar
    colorbar.ax.tick_params(labelsize=8)
    colorbar.ax.yaxis.label.set_size(8)
    axis.set_title(title, pad=40)
    axis.set_xlabel(axis_label)
    axis.set_ylabel(axis_label)
    axis.xaxis.tick_top()
    axis.xaxis.set_label_position("top")
    axis.yaxis.tick_right()
    axis.yaxis.set_label_position("right")
    if standalone:
        figure.tight_layout()
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close(figure)
    return correlations


def plot_correlation_heatmap(
    means: pd.DataFrame,
    output_path=BASE / "output/timepoint_correlation_heatmap.png",
    axis=None,
) -> pd.DataFrame:
    """Save Pearson correlations between timepoints across gene-level means."""
    return _plot_pearson_heatmap(
        means[list(TIMEPOINT_LABELS)].rename(columns=TIMEPOINT_LABELS), output_path, axis,
        title="Correlation of WT gene fold changes", axis_label="Timepoint",
    )


def plot_read_correlation_heatmap(
    guidecounts_path=GUIDECOUNTS_PATH,
    output_path=BASE / "output/read_count_correlation_heatmap.png",
    axis=None,
) -> pd.DataFrame:
    """Correlate raw read counts across individual gRNAs, without grouping by gene."""
    replicate_columns = {
        timepoint: [f"WT_rep1_{timepoint}", f"WT_rep2_{timepoint}"]
        for timepoint in TIMEPOINT_LABELS
    }
    columns = ["Pergamon_Lib", *(column for pair in replicate_columns.values() for column in pair)]
    counts = pd.read_csv(
        guidecounts_path, sep="\t", usecols=["Guide", *columns], dtype={"Guide": "string"}
    )
    guides = counts.pop("Guide").str.strip()
    if guides.isna().any() or guides.eq("").any() or guides.duplicated().any():
        raise ValueError(f"{guidecounts_path}: Guide IDs must be nonempty and unique")
    counts.index = guides
    counts = counts.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(counts.to_numpy(dtype=float)).all() or counts.lt(0).any().any():
        raise ValueError(f"{guidecounts_path}: read counts must be finite and nonnegative")

    means = counts[["Pergamon_Lib"]].rename(columns={"Pergamon_Lib": "Pergamon"})
    for timepoint, pair in replicate_columns.items():
        means[TIMEPOINT_LABELS[timepoint]] = counts[pair].mean(axis=1)
    print(means.head())
    return _plot_pearson_heatmap(
        means, output_path, axis,
        title=f"Correlation of gRNA read counts (n={len(means):,})", axis_label="Sample",
    )


def plot_combined_heatmaps(
    foldchange_path=BASE / "lib_WT_pulse_1/lib_WT.foldchange",
    output_path=BASE / "output/gene_and_correlation_heatmaps.png",
    guidecounts_path=GUIDECOUNTS_PATH,
) -> Path:
    """Save gene fold changes and both correlation heatmaps side by side."""
    figure, axes = plt.subplots(1, 3, figsize=(19.5, 10), constrained_layout=True)
    matrix = plot_gene_heatmap(foldchange_path, axis=axes[0])
    plot_correlation_heatmap(matrix, axis=axes[1])
    plot_read_correlation_heatmap(guidecounts_path, axis=axes[2])
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return output_path


if __name__ == "__main__":
    print(f"Saved combined heatmaps to {plot_combined_heatmaps()}")
