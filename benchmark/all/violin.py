#!/usr/bin/env python3
"""Plot one violin per Pergamon and external CRISPR benchmark dataset."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
import pandas as pd


TIMEPOINT_LABELS = {"pulse_1": "pulse_1", "pulse_2": "pulse_2", "end_point": "end_point"}
BASE = Path(__file__).resolve().parent
PROJECT_DIR = BASE.parents[1]
BENCHMARK_DIR = Path("/work/fuchs/agmisc/martinez/crispr_ipsc/crispr_benchmark")
OUTPUT_PATH = BASE / "output" / "benchmark_violins.png"
STUDY_COLORS = {
    "Pergamon": "#0f7173",
    "Alexandria": "#f05d5e",
    "Naxerova": "#9467bd",
    "Rosen": "#4c78a8",
    "She and Fair": "#c47327",
    "DepMap": "#6e784d",
}


def finite_values(series: pd.Series, path: Path) -> np.ndarray:
    values = pd.to_numeric(series, errors="raise").to_numpy(dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 2 or np.ptp(values) == 0:
        raise ValueError(f"{path}: a violin needs at least two distinct finite values")
    return values


def external_sources(benchmark_dir: Path):
    alexandria = PROJECT_DIR / "processed_Alexandria" / "iPSCs-SAXL_LFC.gene_summary.txt"
    external = [
        ("Alexandria", "Alexandria", alexandria, "\t", "neg|lfc"),
        ("Naxerova\net al. 2021", "Naxerova", benchmark_dir /
         "supp_gad.349048.121_Supplemental_Table_S1__CRISPR_Proliferation.csv", ",", "neg|lfc"),
    ]
    external.extend(
        (f"Rosen et al.\n2024 ({condition})", "Rosen",
         benchmark_dir / f"41467_2024_53284_MOESM4_ESM_{condition}_MAGeCK.csv", ",", f"{condition}_LFC")
        for condition in ("NE", "DE", "E6", "E8")
    )
    external.extend(
        (f"She and Fair\net al. 2023 ({line})", "She and Fair",
         benchmark_dir / f"{line.lower()}_hCRISPRI-v2.gene_summary.csv", ",", "neg|lfc")
        for line in ("H1", "WTC11")
    )
    external.append(("DepMap Public\n26Q3", "DepMap", benchmark_dir /
                     "ScreenGeneEffect_DepMap_mean_gene_effect.csv", ",", "mean_score"))
    return external


def load_datasets(benchmark_dir: Path):
    datasets = []
    for timepoint in ("pulse_1", "pulse_2", "end_point"):
        path = PROJECT_DIR / "essentiality_Pergamon" / f"lib_WT_{timepoint}" / "lib_WT.foldchange"
        columns = [f"WT_rep{rep}_{timepoint}" for rep in (1, 2)]
        guides = pd.read_csv(path, sep="\t", usecols=["GENE", *columns])
        guide_lfc = guides[columns].mean(axis=1, skipna=False)
        gene_lfc = guide_lfc[np.isfinite(guide_lfc)].groupby(guides["GENE"]).mean()
        datasets.append((f"Pergamon\n{TIMEPOINT_LABELS[timepoint]}", "Pergamon", path,
                         "Mean guide and replicate log2 fold change", finite_values(gene_lfc, path)))

    for label, study, path, sep, column in external_sources(benchmark_dir):
        series = pd.read_csv(path, sep=sep, usecols=[column])[column]
        datasets.append((label, study, path, column, finite_values(series, path)))
    return datasets


def draw_violins(axis, datasets, ylabel):
    for x, (_, study, _, _, values) in enumerate(datasets, start=1):
        color = STUDY_COLORS[study]
        body = axis.violinplot(values, positions=[x], widths=0.8, showextrema=False)["bodies"][0]
        body.set_alpha(None)
        body.set_facecolor(to_rgba(color, 0.15))
        body.set_edgecolor(color)
        low, median, high = np.percentile(values, [25, 50, 75])
        axis.vlines(x, low, high, color=color, linewidth=2.2, zorder=3)
        axis.scatter(x, median, color=color, s=20, zorder=4)
    axis.set_xticks(range(1, len(datasets) + 1))
    axis.set_xticklabels([f"{label}\n(n={len(values):,})" for label, _, _, _, values in datasets], fontsize=8)
    axis.set_xlim(0.45, len(datasets) + 0.55)
    axis.set_ylabel(ylabel)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="0.92")
    axis.axhline(0, color="0.5", linestyle="--", linewidth=0.8)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)


def save_figure(datasets, output_path: Path) -> None:
    figure, (lfc_axis, depmap_axis) = plt.subplots(
        1, 2, figsize=(18, 6), gridspec_kw={"width_ratios": [11, 1.4]},
        constrained_layout=True,
    )
    try:
        draw_violins(lfc_axis, [d for d in datasets if d[1] != "DepMap"], "Gene log₂ fold change")
        draw_violins(depmap_axis, [d for d in datasets if d[1] == "DepMap"], "Mean gene-effect score")
        figure.suptitle("CRISPR benchmark distributions by dataset\nDot: median · line: middle 50%")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir", type=Path, default=BENCHMARK_DIR)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    args = parser.parse_args()

    datasets = load_datasets(args.benchmark_dir)
    save_figure(datasets, args.output)
    summary = []
    for label, study, path, column, values in datasets:
        low, median, high = np.percentile(values, [25, 50, 75])
        summary.append({
            "Dataset": label.replace("\n", " "), "Source": str(path), "Metric or column": column,
            "Units": "Mean gene-effect score" if study == "DepMap" else "Log2 fold change",
            "Entries": len(values), "Exact zeros": int((values == 0).sum()),
            "Q1": low, "Median": median, "Q3": high,
        })
    summary_path = args.output.with_name(f"{args.output.stem}_summary.tsv")
    pd.DataFrame(summary).to_csv(summary_path, sep="\t", index=False)
    print(f"Saved {len(datasets)} violins to {args.output} and summary to {summary_path}")


if __name__ == "__main__":
    main()
