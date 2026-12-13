#!/usr/bin/env python3
"""Plot mean WT gene read counts across T0, T1, and T2."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


SCRIPT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = SCRIPT_DIR if SCRIPT_DIR.name == "output" else SCRIPT_DIR / "output"
TIMEPOINTS = ("T0", "T1", "T2")


def find_counts() -> Path:
    for directory in (SCRIPT_DIR, *SCRIPT_DIR.parents):
        candidate = directory / "processed_Pergamon" / "WT_guidecounts.tsv"
        if candidate.is_file():
            return candidate
    raise FileNotFoundError("Could not find processed_Pergamon/WT_guidecounts.tsv; pass --counts explicitly")


def load_mean_reads(counts_path: Path) -> pd.DataFrame:
    """Sum guide counts per gene and replicate, then average the two replicates."""
    samples = {
        timepoint: [f"WT_rep{rep}_{timepoint}" for rep in (1, 2)]
        for timepoint in TIMEPOINTS
    }
    columns = [sample for pair in samples.values() for sample in pair]
    counts = pd.read_csv(counts_path, sep="\t", usecols=["Gene", *columns])
    values = counts[columns].to_numpy(dtype=float)
    if counts.empty or counts["Gene"].isna().any():
        raise ValueError("Read counts must contain gene names and at least one row")
    if not np.isfinite(values).all() or (values < 0).any() or (values % 1 != 0).any():
        raise ValueError("WT read counts must be nonnegative integers")

    gene_totals = counts.groupby("Gene")[columns].sum()
    means = pd.DataFrame({timepoint: gene_totals[pair].mean(axis=1)
                          for timepoint, pair in samples.items()})
    order = means.mean(axis=1).sort_values(ascending=False, kind="stable").index
    return means.loc[order]


def plot_heatmap(means: pd.DataFrame, output_path: Path) -> None:
    figure, axis = plt.subplots(figsize=(6, 9), constrained_layout=True)
    try:
        sns.heatmap(
            np.log10(means + 1), ax=axis, cmap="viridis", xticklabels=True,
            yticklabels=len(means) <= 50,
            cbar_kws={"label": "log₁₀(mean gene reads + 1)"},
        )
        axis.set(
            title="WT gene read counts across timepoints",
            xlabel="Timepoint",
            ylabel=f"Genes (n={len(means):,}; ordered by mean reads)",
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path, help="WT count TSV (default: locate it in the repository)")
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "WT_reads_time_heatmap.png")
    args = parser.parse_args()

    if args.counts is None:
        try:
            args.counts = find_counts()
        except FileNotFoundError as error:
            parser.error(str(error))
    means = load_mean_reads(args.counts)
    plot_heatmap(means, args.output)
    table_path = args.output.with_name(f"{args.output.stem}_mean_gene_reads.tsv")
    means.to_csv(table_path, sep="\t")
    print(f"Saved heatmap to {args.output} and mean gene reads to {table_path}")
