#!/usr/bin/env python3
"""Compare external benchmarks with Pergamon WT pulse_1, pulse_2, end_point."""

import argparse
from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from violin import BASE, BENCHMARK_DIR, PROJECT_DIR, STUDY_COLORS, TIMEPOINT_LABELS, external_sources


TIMEPOINTS = ("pulse_1", "pulse_2", "end_point")
OUTPUT_DIR = BASE / "output" / "correlations"


def load_by_hgnc(path: Path, sep: str, columns) -> pd.Series:
    """Keep finite values for valid HGNC IDs and average duplicate IDs."""
    table = pd.read_csv(path, sep=sep, usecols=["HGNC_ID", *columns], dtype={"HGNC_ID": str})
    ids = table["HGNC_ID"].str.strip()
    values = table[columns].apply(pd.to_numeric, errors="raise")
    means = values.mean(axis=1, skipna=False)
    valid = ids.str.fullmatch(r"HGNC:\d+", na=False) & np.isfinite(means)
    return means.loc[valid].groupby(ids.loc[valid]).mean()


def load_pergamon(pergamon_dir: Path):
    return {
        timepoint: load_by_hgnc(
            pergamon_dir / f"lib_WT_{timepoint}" / "lib_WT_hgnc.foldchange", "\t",
            [f"WT_rep{rep}_{timepoint}" for rep in (1, 2)],
        )
        for timepoint in TIMEPOINTS
    }


def plot_comparison(benchmark, pergamon, dataset: str, study: str, output_path: Path):
    benchmark_units = "mean gene-effect score" if study == "DepMap" else "log₂ fold change"
    figure, axes = plt.subplots(1, 3, figsize=(15, 5), sharex=True, sharey=True,
                                constrained_layout=True)
    rows = []
    try:
        for axis, timepoint in zip(axes, TIMEPOINTS):
            matched = pd.concat(
                [benchmark.rename("Benchmark"), pergamon[timepoint].rename("Pergamon")],
                axis=1, join="inner",
            )
            if len(matched) >= 3 and matched.nunique().ge(2).all():
                r = matched["Benchmark"].corr(matched["Pergamon"], method="pearson")
            else:
                r = np.nan
            axis.axhline(0, color="0.55", linestyle="--", linewidth=0.8, zorder=1)
            axis.axvline(0, color="0.55", linestyle="--", linewidth=0.8, zorder=1)
            axis.scatter(matched["Benchmark"], matched["Pergamon"], color=STUDY_COLORS[study],
                         s=6, alpha=0.20, linewidths=0, rasterized=True, zorder=2)
            axis.set_title(f"Pergamon {TIMEPOINT_LABELS[timepoint]}")
            axis.set_xlabel(f"Benchmark ({benchmark_units})")
            correlation = f"{r:.3f}" if np.isfinite(r) else "N/A"
            axis.text(0.04, 0.96, f"Pearson r = {correlation}\nMatched genes: {len(matched):,}",
                      transform=axis.transAxes, ha="left", va="top", fontsize=9, zorder=3,
                      bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85})
            axis.spines["top"].set_visible(False)
            axis.spines["right"].set_visible(False)
            rows.append({"Dataset": dataset, "Pergamon timepoint": timepoint,
                         "Matched HGNC IDs": len(matched), "Pearson r": r})
        axes[0].set_ylabel("Pergamon (log₂ fold change, WT / library)")
        figure.suptitle(f"{dataset} vs Pergamon WT")
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir", type=Path, default=BENCHMARK_DIR)
    parser.add_argument("--pergamon-dir", type=Path, default=PROJECT_DIR / "essentiality_Pergamon")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()

    pergamon = load_pergamon(args.pergamon_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, study, path, sep, column in external_sources(args.benchmark_dir):
        if study == "Alexandria":
            path = path.with_name(f"{path.stem}_hgnc{path.suffix}")
        benchmark = load_by_hgnc(path, sep, [column])
        dataset = label.replace("\n", " ")
        slug = re.sub(r"[^a-z0-9]+", "_", dataset.lower()).strip("_")
        output_path = args.output_dir / f"{slug}_vs_pergamon.png"
        rows.extend(plot_comparison(benchmark, pergamon, dataset, study, output_path))

    summary = args.output_dir / "correlation_summary.tsv"
    pd.DataFrame(rows).to_csv(summary, sep="\t", index=False, na_rep="NA")
    print(f"Saved {len(rows) // len(TIMEPOINTS)} figures and correlation summary to {args.output_dir}")


if __name__ == "__main__":
    main()
