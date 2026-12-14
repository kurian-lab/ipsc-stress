#!/usr/bin/env python3
"""Compare depletion rankings and FDR hit overlap on shared HGNC IDs."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from correlation import TIMEPOINTS
from violin import BASE, BENCHMARK_DIR, PROJECT_DIR, TIMEPOINT_LABELS, external_sources


OUTPUT_DIR = BASE / "output" / "depletion"
DATASETS = {
    "Alexandria",
    "She and Fair et al. 2023 (H1)",
    "She and Fair et al. 2023 (WTC11)",
    "DepMap Public 26Q3",
}


def load_scores(path: Path, sep: str, score_column: str, fdr_column=None, higher_is_stronger=False):
    columns = ["HGNC_ID", score_column]
    if fdr_column is not None:
        columns.append(fdr_column)
    source = pd.read_csv(path, sep=sep, usecols=columns, dtype={"HGNC_ID": str})
    source["HGNC_ID"] = source["HGNC_ID"].str.strip()
    source = source.loc[source["HGNC_ID"].str.fullmatch(r"HGNC:\d+", na=False)]
    # Multiple source entries for an ID can carry different tests (e.g. distinct TSSs).
    source = source.drop_duplicates("HGNC_ID", keep=False).set_index("HGNC_ID")
    score = pd.to_numeric(source[score_column], errors="raise")
    values = pd.DataFrame({"score": -score if higher_is_stronger else score})
    if fdr_column is not None:
        fdr = pd.to_numeric(source[fdr_column], errors="raise")
        if not fdr.dropna().between(0, 1).all():
            raise ValueError(f"{path}: {fdr_column} contains FDRs outside [0, 1]")
        values["fdr"] = fdr
    return values


def benchmark_scores(study: str, path: Path, sep: str):
    if study == "Alexandria":
        path = path.with_name(f"{path.stem}_hgnc{path.suffix}")
    if study == "DepMap":
        score, fdr = "mean_score", None

    else:
        score, fdr = "neg|score", "neg|fdr"
    return load_scores(path, sep, score, fdr), score


def compare(dataset, timepoint, benchmark, pergamon, score_column, cutoff):
    matched = benchmark.join(pergamon, how="inner", lsuffix="_benchmark", rsuffix="_pergamon")
    scores = matched[["score_benchmark", "score_pergamon"]]
    scores = scores.loc[np.isfinite(scores).all(axis=1)]
    ranks = scores.rank(method="average")
    rho = ranks.iloc[:, 0].corr(ranks.iloc[:, 1]) if len(ranks) >= 3 else np.nan
    row = {"Dataset": dataset, "Pergamon timepoint": timepoint, "Benchmark ranking source": score_column,
           "Rank-matched HGNC IDs": len(ranks), "Spearman rho": rho, "FDR cutoff": cutoff,
           "FDR-matched HGNC IDs": np.nan, "Benchmark hits": np.nan, "Pergamon hits": np.nan,
           "Shared hits": np.nan, "Jaccard": np.nan}
    if "fdr" not in benchmark:
        return row, None

    fdrs = matched[["fdr_benchmark", "fdr_pergamon"]].dropna().copy()
    benchmark_hit = fdrs["fdr_benchmark"].le(cutoff)
    pergamon_hit = fdrs["fdr_pergamon"].le(cutoff)
    both = benchmark_hit & pergamon_hit
    either = benchmark_hit | pergamon_hit
    row.update({"FDR-matched HGNC IDs": len(fdrs), "Benchmark hits": int(benchmark_hit.sum()),
                "Pergamon hits": int(pergamon_hit.sum()), "Shared hits": int(both.sum()),
                "Jaccard": both.sum() / either.sum() if either.any() else np.nan})
    hits = fdrs.loc[either].reset_index()
    hits.insert(0, "Dataset", dataset)
    hits.insert(1, "Pergamon timepoint", timepoint)
    hits["Hit status"] = np.where(both.loc[either], "Both", np.where(
        benchmark_hit.loc[either], "Benchmark only", "Pergamon only"
    ))
    return row, hits


def plot_summary(summary: pd.DataFrame, output_path: Path, cutoff: float) -> None:
    order = summary["Dataset"].drop_duplicates()
    rho = summary.pivot(index="Dataset", columns="Pergamon timepoint", values="Spearman rho").loc[order, list(TIMEPOINTS)]
    overlap = summary.pivot(index="Dataset", columns="Pergamon timepoint", values="Jaccard").reindex_like(rho)
    figure, axes = plt.subplots(1, 2, figsize=(12, 6), constrained_layout=True)
    try:
        sns.heatmap(rho, ax=axes[0], cmap="vlag", center=0, vmin=-1, vmax=1, annot=True,
                    fmt=".2f", linewidths=0.5, cbar_kws={"label": "Spearman ρ"})
        sns.heatmap(overlap, ax=axes[1], cmap="Blues", vmin=0, vmax=1, annot=True,
                    fmt=".1%", linewidths=0.5, cbar_kws={"label": "Jaccard"})
        for axis, values, title in zip(axes, (rho, overlap), (
            "Depletion ranking agreement", f"Hit overlap at FDR ≤ {cutoff:g}",
        )):
            for i, j in zip(*np.where(values.isna().to_numpy())):
                axis.text(j + 0.5, i + 0.5, "N/A", ha="center", va="center", color="0.4")
            axis.set_xticklabels([TIMEPOINT_LABELS[timepoint] for timepoint in TIMEPOINTS])
            axis.set(title=title, xlabel="Pergamon timepoint", ylabel="")
            axis.tick_params(axis="y", labelrotation=0)
        axes[1].tick_params(axis="y", left=False, labelleft=False)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir", type=Path, default=BENCHMARK_DIR)
    parser.add_argument("--pergamon-dir", type=Path, default=PROJECT_DIR / "essentiality_Pergamon")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--fdr", type=float, default=0.1, help="Hit cutoff for both datasets (default: %(default)s)")
    args = parser.parse_args()
    if not 0 <= args.fdr <= 1:
        parser.error("--fdr must be between 0 and 1")

    pergamon = {timepoint: load_scores(args.pergamon_dir / f"lib_WT_{timepoint}" / "lib_WT_pr_hgnc", "\t",
                                      "BF", "FDR", higher_is_stronger=True) for timepoint in TIMEPOINTS}
    rows, hits = [], []
    for label, study, path, sep, _ in external_sources(args.benchmark_dir):
        dataset = label.replace("\n", " ")
        if dataset not in DATASETS:
            continue
        benchmark, score_column = benchmark_scores(study, path, sep)
        for timepoint in TIMEPOINTS:
            row, hit_table = compare(dataset, timepoint, benchmark,
                                     pergamon[timepoint], score_column, args.fdr)
            rows.append(row)
            if hit_table is not None:
                hits.append(hit_table)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame(rows)
    summary.to_csv(args.output_dir / "depletion_agreement.tsv", sep="\t", index=False, na_rep="NA")
    pd.concat(hits, ignore_index=True).to_csv(args.output_dir / "depletion_hit_membership.tsv", sep="\t", index=False)
    plot_summary(summary, args.output_dir / "depletion_agreement.png", args.fdr)
    print(f"Saved {len(rows)} depletion comparisons, hit memberships, and heatmaps to {args.output_dir}")


if __name__ == "__main__":
    main()
