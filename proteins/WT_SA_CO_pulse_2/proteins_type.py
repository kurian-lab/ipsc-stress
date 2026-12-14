#!/usr/bin/env python3
"""Compare pulse_2 DrugZ fold changes across protein types and sample pairs."""

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from WT_Lib.proteins_type import load_protein_types
from comparison_labels import draw_hit_labels, timepoint_label, top_hit_indices

LIST_DIR = Path("/work/fuchs/agmisc/martinez/crispr_ipsc/lists")

DEFAULT_FDR = 0.2
CONTROLS = {
    "CONTROL_C_AAVS1",
    "SuperCutter",
    "LacZ",
    "Non-Targeting-Control",
    "EGFP",
    "luciferase",
}
PROJECT_DIR = BASE.parents[1]
INPUT_DIR = PROJECT_DIR / "stress_Pergamon" / "pulse_2"
MAPPING_PATH = PROJECT_DIR / "processed_Pergamon" / "all_guidecounts_hgnc.tsv"
COMPARISONS = (
    ("WT_SA", "SA / WT", "#0072B2"),
    ("SA_CO", "CO / SA", "#D55E00"),
    ("WT_CO", "CO / WT", "#009E73"),
)
LFC = "Mean log2 fold change"
FDR = "DrugZ FDR"


def load_comparison(input_dir: Path, comparison: str, mapping: pd.DataFrame) -> pd.DataFrame:
    prefix = input_dir / comparison / f"{comparison}_pulse_2"
    guides = pd.read_csv(
        f"{prefix}_foldchange.tsv", sep="\t", usecols=lambda col: col in {"GENE", "fc_0", "fc_1"}
    )
    if not {"GENE", "fc_0"}.issubset(guides.columns):
        raise ValueError(f"{prefix}: expected GENE and fc_0 columns")
    replicate_lfc = guides[[col for col in ("fc_0", "fc_1") if col in guides.columns]]
    if guides.empty or guides["GENE"].isna().any() or not np.isfinite(replicate_lfc.to_numpy(dtype=float)).all():
        raise ValueError(f"{prefix}: expected gene names and finite fold changes")
    gene_lfc = replicate_lfc.mean(axis=1).groupby(guides["GENE"]).mean().rename(LFC)
    scores = pd.read_csv(f"{prefix}_drugz.tsv", sep="\t", usecols=["GENE", "fdr_synth", "fdr_supp"])
    mapping = mapping.loc[~mapping["GENE"].isin(CONTROLS)]
    genes = mapping.join(gene_lfc, on="GENE").dropna(subset=[LFC])
    genes = genes.merge(scores, on="GENE", how="left", validate="one_to_one")
    genes[FDR] = np.select(
        [genes[LFC] < 0, genes[LFC] > 0], [genes["fdr_synth"], genes["fdr_supp"]], default=np.nan,
    )
    ambiguous = genes["HGNC_ID"].duplicated(keep=False)
    unambiguous_fdr = genes.loc[~ambiguous].set_index("HGNC_ID")[FDR]
    result = genes.groupby("HGNC_ID").agg({LFC: "mean", "GENE": "; ".join})
    result[FDR] = unambiguous_fdr
    result["Ambiguous"] = result.index.isin(genes.loc[ambiguous, "HGNC_ID"])
    return result


def annotate(input_dir: Path, mapping_path: Path, groups, cutoff: float) -> pd.DataFrame:
    mapping = pd.read_csv(mapping_path, sep="\t", usecols=["Gene", "HGNC_ID"])
    mapping = mapping.rename(columns={"Gene": "GENE"}).dropna().drop_duplicates()
    tables = []
    for comparison, ratio, _ in COMPARISONS:
        genes = load_comparison(input_dir, comparison, mapping)
        for protein_type, names in groups.items():
            if names is None:
                continue
            matched = genes.join(names.rename("Protein name").rename_axis("HGNC_ID"), how="inner").reset_index()
            matched["Comparison"] = comparison
            matched["Ratio"] = ratio
            matched["Protein type"] = protein_type
            matched["FDR status"] = np.select(
                [matched["Ambiguous"], matched[FDR].isna(), matched[FDR] <= cutoff],
                ["Ambiguous", "Unavailable", "Significant"], default="Not significant",
            )
            tables.append(matched)
    if not tables or not any(len(table) for table in tables):
        raise ValueError("No protein-list HGNC IDs matched the pulse_2 fold-change tables")
    columns = ["Comparison", "Ratio", "Protein name", "HGNC_ID", "GENE", "Protein type", LFC, FDR, "FDR status"]
    return pd.concat(tables, ignore_index=True)[columns]


def plot_comparisons(proteins: pd.DataFrame, groups, cutoff: float, output_path: Path) -> None:
    figure, axis = plt.subplots(figsize=(14, 7), constrained_layout=True)
    rng = np.random.default_rng(42)
    label_indices = top_hit_indices(proteins, LFC, FDR)
    label_anchors = {}
    try:
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#e4e9ec")
        axis.axhline(0, color="0.5", linestyle="--", linewidth=0.8)
        for i, protein_type in enumerate(groups):
            for j, (comparison, _, color) in enumerate(COMPARISONS):
                data = proteins.loc[(proteins["Protein type"] == protein_type) &
                                    (proteins["Comparison"] == comparison)]
                offset = i + (j - 1) * 0.26
                hit_count = data["FDR status"].eq("Significant").sum()
                axis.annotate(
                    f"n={len(data):,}\nHits={hit_count:,}",
                    xy=(offset, 0), xycoords=axis.get_xaxis_transform(),
                    xytext=(0, -6), textcoords="offset points", annotation_clip=False,
                    ha="center", va="top", fontsize=7, color=color,
                )
                if data.empty:
                    axis.text(offset, 0, "N/A", ha="center", va="bottom", fontsize=7)
                    continue

                x = offset + rng.uniform(-0.10, 0.10, len(data))
                label_mask = data.index.isin(label_indices)
                if label_mask.any():
                    labels = data.loc[label_mask, [LFC, "GENE"]]
                    label_anchors.setdefault(i, []).extend(
                        (position, y, gene, color)
                        for position, (y, gene) in zip(x[label_mask], labels.itertuples(index=False, name=None))
                    )
                for status in ("Not significant", "Ambiguous", "Unavailable", "Significant"):
                    mask = data["FDR status"] == status
                    hit = status == "Significant"
                    unknown = status in ("Ambiguous", "Unavailable")
                    axis.scatter(
                        x[mask], data.loc[mask, LFC], facecolors="none" if unknown else color,
                        marker="o", s=24 if hit or unknown else 7,
                        alpha=0.95 if hit else 0.65 if unknown else 0.17,
                        linewidths=0.8 if unknown else 0.4 if hit else 0,
                        edgecolors=color if unknown else "black" if hit else "none",
                        zorder=4 if hit else 3,
                    )

        draw_hit_labels(axis, label_anchors)
        axis.set_xticks(np.arange(len(groups)))
        axis.set_xticklabels([label.replace(" + ", " +\n") for label in groups], fontsize=9)
        axis.tick_params(axis="x", pad=29)
        axis.set_xlim(-0.5, len(groups) - 0.5)
        axis.set(
            title=f"{timepoint_label('pulse_2')} DrugZ fold change by protein type and comparison",
            ylabel="Mean gene log₂ fold change (treatment / reference)",
        )
        comparison_handles = [
            Line2D([], [], marker="o", linestyle="none", color=color,
                   label=f"{comparison.replace('_', ' vs ')} ({ratio})")
            for comparison, ratio, color in COMPARISONS
        ]
        style_handles = [
            Line2D([], [], marker="o", linestyle="none", color="0.5", alpha=0.3,
                   label=f"FDR > {cutoff:g}"),
            Line2D([], [], marker="o", linestyle="none", color="0.5", markeredgecolor="black",
                   label=f"Hits: FDR ≤ {cutoff:g}"),
            Line2D([], [], marker="o", linestyle="none", color="0.5", markerfacecolor="none",
                   label="Ambiguous FDR"),
        ]
        axis.legend(handles=comparison_handles + style_handles, frameon=False,
                    loc="upper left", bbox_to_anchor=(1.01, 1))
        figure.savefig(output_path, dpi=150)
    finally:
        plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--list-dir", type=Path, default=LIST_DIR)
    parser.add_argument("--mapping", type=Path, default=MAPPING_PATH)
    parser.add_argument("--output-dir", type=Path, default=BASE / "output")
    parser.add_argument("--fdr", type=float, default=DEFAULT_FDR,
                        help="Direction-specific DrugZ FDR cutoff (default: %(default)s)")
    args = parser.parse_args()
    if not 0 <= args.fdr <= 1:
        parser.error("--fdr must be between 0 and 1")

    groups = load_protein_types(args.list_dir)
    proteins = annotate(args.input_dir, args.mapping, groups, args.fdr)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plot_comparisons(proteins, groups, args.fdr, args.output_dir / "pulse_2_protein_type_comparisons.png")
    for comparison, _, _ in COMPARISONS:
        proteins.loc[proteins["Comparison"] == comparison].to_csv(
            args.output_dir / f"{comparison}_pulse_2_protein_annotations.tsv", sep="\t", index=False
        )
    summary = proteins.assign(Hit=proteins["FDR status"] == "Significant").groupby(
        ["Comparison", "Ratio", "Protein type"], sort=False
    ).agg(**{"Matched genes": ("HGNC_ID", "size"), LFC: (LFC, "mean"), f"FDR <= {args.fdr:g}": ("Hit", "sum")})
    summary.to_csv(args.output_dir / "pulse_2_protein_type_summary.tsv", sep="\t")
    print(f"Saved pulse_2 comparison plot and protein tables to {args.output_dir}")


if __name__ == "__main__":
    main()
