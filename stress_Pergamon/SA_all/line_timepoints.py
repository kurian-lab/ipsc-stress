#!/usr/bin/env python3
"""Plot SA gene trajectories as log₂ changes from each replicate's pulse_1."""

import argparse
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BASE = Path(__file__).resolve().parent
COUNTS_PATH = BASE.parents[1] / "processed_Pergamon" / "all_guidecounts_hgnc.tsv"
OUTPUT_PATH = BASE / "output" / "SA_gene_trajectories.png"
TIMEPOINTS = ("pulse_1", "pulse_2", "end_point")
TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
REPLICATES = (1, 2)
MIN_BASELINE_READS = 50
PSEUDOCOUNT_CPM = 1.0


def load_trajectories(counts_path: Path):
    """Return per-replicate trajectories and unnormalized baseline counts."""
    samples = [f"SA_rep{rep}_{time}" for rep in REPLICATES for time in TIMEPOINTS]
    counts = pd.read_csv(counts_path, sep="\t", usecols=["Gene", *samples])
    values = counts[samples].to_numpy(dtype=float)
    if counts.empty or counts["Gene"].isna().any():
        raise ValueError(f"{counts_path}: expected nonempty counts with gene names")
    if not np.isfinite(values).all() or (values < 0).any() or (values % 1 != 0).any():
        raise ValueError(f"{counts_path}: expected nonnegative integer counts")

    gene_counts = counts.groupby("Gene")[samples].sum()
    library_sizes = gene_counts.sum(axis=0)
    if (library_sizes <= 0).any():
        raise ValueError(f"{counts_path}: every SA sample must have a positive library size")
    log_cpm = np.log2(gene_counts.div(library_sizes, axis=1) * 1_000_000 + PSEUDOCOUNT_CPM)
    baseline = gene_counts[[f"SA_rep{rep}_pulse_1" for rep in REPLICATES]]
    trajectories = {}
    for rep in REPLICATES:
        levels = log_cpm[[f"SA_rep{rep}_{time}" for time in TIMEPOINTS]].copy()
        levels.columns = list(TIMEPOINTS)
        trajectories[rep] = levels.sub(levels["pulse_1"], axis=0)
    return trajectories, baseline


def select_top_hits(input_dir: Path, genes: pd.Index, cutoff: float = 0.2) -> pd.DataFrame:
    """Rank unique genes by their best direction-specific FDR across SA contrasts."""
    hits = []
    for earlier, later in combinations(TIMEPOINTS, 2):
        path = input_dir / f"SA_{later}_vs_{earlier}_drugz.tsv"
        table = pd.read_csv(path, sep="\t", usecols=["GENE", "normZ", "fdr_synth", "fdr_supp"])
        table["FDR"] = np.where(table["normZ"] < 0, table["fdr_synth"], table["fdr_supp"])
        selected = table.loc[table["FDR"].between(0, cutoff) & table["GENE"].isin(genes)].copy()
        selected["abs_normZ"] = selected["normZ"].abs()
        selected["comparison"] = f"{later} vs {earlier}"
        hits.append(selected)
    ranked = pd.concat(hits).sort_values(["FDR", "abs_normZ", "GENE"], ascending=[True, False, True])
    return ranked.drop_duplicates("GENE").head(6).set_index("GENE")


def plot_trajectories(trajectories, baseline, genes, output_path: Path, hits=None) -> None:
    ncols = min(len(genes), 3)
    nrows = (len(genes) + ncols - 1) // ncols
    figure, grid = plt.subplots(
        nrows, ncols, figsize=(4 * ncols, 3 * nrows + 0.6),
        sharey=True, squeeze=False, constrained_layout=True,
    )
    try:
        x = range(len(TIMEPOINTS))
        for axis, gene in zip(grid.flat, genes):
            lines = [trajectories[rep].loc[gene].to_numpy() for rep in REPLICATES]
            for rep, line in zip(REPLICATES, lines):
                axis.plot(x, line, linewidth=1, marker="o", markersize=3,
                          alpha=0.75, label=f"Rep {rep}")
            axis.plot(x, np.mean(lines, axis=0), color="black", linewidth=2.5,
                      marker="o", markersize=4, label="Mean")
            axis.axhline(0, color="0.6", linestyle="--", linewidth=0.8, zorder=0)
            title = gene
            if baseline.loc[gene].min() < MIN_BASELINE_READS:
                title += " (low pulse_1 reads)"
            if hits is not None:
                hit = hits.loc[gene]
                comparison = " vs ".join(
                    TIMEPOINT_LABELS.get(time, time) for time in hit["comparison"].split(" vs ")
                )
                title += f"\n{comparison}: FDR {hit['FDR']:.3g}"
            axis.set_title(title)
            axis.set_xticks(list(x))
            axis.set_xticklabels([TIMEPOINT_LABELS[time] for time in TIMEPOINTS])
        for axis in list(grid.flat)[len(genes):]:
            axis.set_visible(False)
        grid[0, 0].legend(frameon=False, fontsize=8)
        figure.suptitle("SA gene trajectories: log₂ change in CPM + 1 relative to pulse_1")
        for row in grid:
            row[0].set_ylabel("Log₂ change vs pulse_1")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path, default=COUNTS_PATH)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--drugz-dir", type=Path, default=OUTPUT_PATH.parent)
    parser.add_argument(
        "--genes", nargs="+", metavar="GENE",
        help="Gene symbols to plot (default: top six DrugZ hits at FDR ≤ 0.2)",
    )
    args = parser.parse_args()

    trajectories, baseline = load_trajectories(args.counts)
    hits = None
    if args.genes:
        genes = list(dict.fromkeys(args.genes))
        missing = [gene for gene in genes if gene not in baseline.index]
        if missing:
            parser.error(f"Gene symbols not found: {', '.join(missing)}")
    else:
        hits = select_top_hits(args.drugz_dir, baseline.index)
        if hits.empty:
            parser.error("No genes meet FDR ≤ 0.2; specify --genes to plot other genes")
        genes = hits.index.tolist()

    plot_trajectories(trajectories, baseline, genes, args.output, hits)
    print(f"Saved trajectories for {', '.join(genes)} to {args.output}")
