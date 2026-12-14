#!/usr/bin/env python3
"""Plot gene log₂ fold changes by protein type for WT pulse_1, pulse_2, and end_point."""

import argparse
from pathlib import Path
import sys
import warnings

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from comparison_labels import draw_hit_labels, timepoint_label

PROTEIN_TYPE_FILES = {
    "Translation factors + regulators": "lists_Translationfactors+regulators.csv",
    "ZNFs": "lists_ZNFs.csv",
    "RAPs": "list_RAP_w_ids.csv",
    "RBPs": "list_RBP_w_id.csv",
    "C proteins": "lists_Cproteins.csv",
    "mRNA stability factors": "lists_mRNAstabilityfactors.csv",
}
LIST_DIR = Path("/work/fuchs/agmisc/martinez/crispr_ipsc/lists")

TIMEPOINTS = ("pulse_1", "pulse_2", "end_point")
DEFAULT_FDR = 0.1
CONTROLS = {
    "CONTROL_C_AAVS1",
    "SuperCutter",
    "LacZ",
    "Non-Targeting-Control",
    "EGFP",
    "luciferase",
}
DOT_STYLES = (
    ("Significant", "#e41a1c", "BAGEL FDR ≤ {cutoff:g}"),
    ("Not significant", "#666666", "BAGEL FDR > {cutoff:g}"),
    ("Ambiguous", "#377eb8", "BAGEL FDR ambiguous"),
    ("Unavailable", "#e69f00", "BAGEL FDR unavailable"),
)


def load_protein_types(list_dir: Path):
    groups = {}
    for protein_type, filename in PROTEIN_TYPE_FILES.items():
        path = list_dir / filename
        if not path.is_file():
            warnings.warn(f"{path} is missing; {protein_type} will be shown as N/A.")
            groups[protein_type] = None
            continue
        proteins = pd.read_csv(path, dtype=str, keep_default_na=False)
        name_column = "Protein_Name" if "Protein_Name" in proteins else "Name"
        proteins["HGNC ID"] = proteins["HGNC ID"].str.strip()
        proteins[name_column] = proteins[name_column].str.strip()
        proteins = proteins.loc[proteins["HGNC ID"] != ""]
        groups[protein_type] = proteins.groupby("HGNC ID")[name_column].agg(
            lambda names: "; ".join(dict.fromkeys(name for name in names if name))
        )
    return groups


def summarize_foldchanges(foldchange_dir: Path, groups, fdr_threshold: float = DEFAULT_FDR):
    rows = []
    distributions = {}
    annotations = []
    for timepoint in TIMEPOINTS:
        path = foldchange_dir / f"lib_WT_{timepoint}" / "lib_WT_hgnc.foldchange"
        replicates = [f"WT_rep{rep}_{timepoint}" for rep in (1, 2)]
        guides = pd.read_csv(path, sep="\t", usecols=["GENE", "HGNC_ID", *replicates])
        guides = guides.loc[~guides["GENE"].str.strip().isin(CONTROLS)]
        changes = guides[replicates]
        if guides.empty or not np.isfinite(changes.to_numpy(dtype=float)).all():
            raise ValueError(f"{path}: expected finite fold changes for both WT replicates")
        # Average guides and replicates before giving each matched gene one vote.
        gene_lfc = changes.mean(axis=1).groupby(guides["HGNC_ID"].str.strip()).mean()
        pr = pd.read_csv(path.with_name("lib_WT_pr_hgnc"), sep="\t", usecols=["Gene", "HGNC_ID", "FDR"])
        pr = pr.loc[~pr["Gene"].str.strip().isin(CONTROLS)].dropna(subset=["HGNC_ID"]).copy()
        pr["HGNC_ID"] = pr["HGNC_ID"].str.strip()
        # Do not assign a potentially unrelated BAGEL result to ambiguous IDs.
        ambiguous = pr["HGNC_ID"].duplicated(keep=False)
        ambiguous_ids = pr.loc[ambiguous, "HGNC_ID"]
        bagel_by_id = pr.loc[~ambiguous].set_index("HGNC_ID")
        for protein_type, names in groups.items():
            ids = names.index if names is not None else []
            matched = gene_lfc[gene_lfc.index.isin(ids)]
            bagel = bagel_by_id.reindex(matched.index)
            fdr = bagel["FDR"]
            status = np.where(matched.index.isin(ambiguous_ids), "Ambiguous", np.where(
                fdr.isna(), "Unavailable", np.where(
                    fdr <= fdr_threshold, "Significant", "Not significant"
                )
            ))
            candidates = bagel.assign(LFC=matched).loc[status == "Significant"].dropna(subset=["Gene"])
            top = candidates.sort_values(["FDR", "LFC", "Gene"]).head(5)
            hit_labels = list(zip(matched.index.get_indexer(top.index), top["Gene"]))
            distributions[timepoint, protein_type] = (matched.to_numpy(), status, hit_labels)
            if names is not None:
                annotations.append(pd.DataFrame({
                    "Timepoint": timepoint,
                    "Protein name": names.reindex(matched.index).to_numpy(),
                    "HGNC_ID": matched.index,
                    "Protein type": protein_type,
                    "Mean log2 fold change": matched.to_numpy(),
                    "BAGEL FDR": fdr.to_numpy(),
                    "FDR status": status,
                }))
            rows.append({
                "Timepoint": timepoint,
                "Protein type": protein_type,
                "Matched genes": len(matched),
                f"FDR <= {fdr_threshold:g}": int((status == "Significant").sum()),
                "FDR ambiguous": int((status == "Ambiguous").sum()),
                "FDR unavailable": int((status == "Unavailable").sum()),
                "Mean log2 fold change": matched.mean(),
                "Median log2 fold change": matched.median(),
                "Status": "Missing list" if names is None else "Available" if len(matched) else "No matches",
            })
    proteins = pd.concat(annotations, ignore_index=True) if annotations else pd.DataFrame()
    return pd.DataFrame(rows), distributions, proteins


def draw_distribution(axis, x, values, statuses, rng) -> np.ndarray:
    bands = ((3.125, 0.12), (6.25, 0.22), (12.5, 0.38), (25, 0.56))
    for tail, width in bands:
        if tail != 25 and len(values) * tail / 100 < 1:
            continue
        low, high = np.percentile(values, [tail, 100 - tail])
        axis.add_patch(Rectangle((x - width / 2, low), width, high - low,
                                 facecolor="#a8bfd0", edgecolor="none", alpha=0.45, zorder=1))
    jitter = x + rng.uniform(-0.27, 0.27, size=len(values))
    for status, color, _ in DOT_STYLES:
        mask = statuses == status
        axis.scatter(jitter[mask], values[mask], s=10, color=color, alpha=0.55,
                     linewidths=0, zorder=4 if status == "Significant" else 3)
    return jitter


def save_plots(
    summary: pd.DataFrame, distributions, output_dir: Path, fdr_threshold: float = DEFAULT_FDR,
    *, group_column: str = "Protein type", label_hits: bool = False,
) -> None:
    hit_column = f"FDR <= {fdr_threshold:g}"
    values = np.concatenate([values for values, _, _ in distributions.values()])
    if not values.size:
        raise ValueError("No protein-list HGNC IDs matched the fold-change tables")
    lower = min(0, values.min() * 1.07)
    upper = max(0, values.max() * 1.07)
    if lower == upper:
        lower, upper = -1, 1
    for timepoint in TIMEPOINTS:
        data = summary.loc[summary["Timepoint"] == timepoint]
        figure, axis = plt.subplots(figsize=(max(13, len(data) * 1.4 + 2.5), 6), constrained_layout=True)
        rng = np.random.default_rng(42)
        try:
            x = np.arange(len(data))
            available = data["Matched genes"].gt(0).to_numpy()
            axis.set_axisbelow(True)
            axis.grid(axis="y", color="#e4e9ec", linewidth=0.8)
            axis.axhline(0, color="0.55", linestyle="--", linewidth=0.8, zorder=2)
            labels = []
            label_anchors = {}
            for i, row in enumerate(data.to_dict("records")):
                group = row[group_column]
                protein_type = group.replace(" + ", " +\n")
                if available[i]:
                    values, statuses, hit_labels = distributions[timepoint, group]
                    jitter = draw_distribution(axis, i, values, statuses, rng)
                    if label_hits and hit_labels:
                        label_anchors[i] = [
                            (jitter[index], values[index], gene, DOT_STYLES[0][1])
                            for index, gene in hit_labels
                        ]
                    labels.append(
                        f"{protein_type}\nTotal: {len(values):,}\n"
                        f"FDR ≤ {fdr_threshold:g}: {row[hit_column]:,}"
                    )
                else:
                    labels.append(f"{protein_type}\n({row['Status'].lower()})")
                    axis.annotate("N/A", (i, 0), xytext=(0, 5), textcoords="offset points", ha="center")
            axis.set_xticks(x)
            axis.set_xticklabels(labels, fontsize=9)
            axis.set_xlim(-0.5, len(x) - 0.5)
            axis.set_ylim(lower, upper)
            draw_hit_labels(axis, label_anchors)
            axis.set(
                title=f"WT {timepoint_label(timepoint)}: fold-change distributions by {group_column.lower()}\n"
                      "One dot per matched gene in each category",
                ylabel="Mean gene log₂ fold change (WT / library)",
            )
            for spine in axis.spines.values():
                spine.set_visible(False)
            axis.tick_params(length=0)
            handles = [
                Line2D([], [], marker="o", linestyle="none", color=color,
                       label=label.format(cutoff=fdr_threshold))
                for status, color, label in DOT_STYLES
                if status != "Unavailable" or data["FDR unavailable"].any()
            ]
            axis.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1))
            group_slug = group_column.lower().replace(" ", "_")
            figure.savefig(output_dir / f"WT_{timepoint}_{group_slug}_foldchange.png", dpi=150)
        finally:
            plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list-dir", type=Path, default=LIST_DIR)
    parser.add_argument("--foldchange-dir", type=Path,
                        help="Directory containing pulse_1 (lib_WT_pulse_1), pulse_2 (lib_WT_pulse_2), and end_point (lib_WT_end_point) data (default: locate essentiality_Pergamon)")
    parser.add_argument("--output-dir", type=Path, default=BASE / "output")
    parser.add_argument("--fdr", type=float, default=DEFAULT_FDR,
                        help="BAGEL FDR cutoff for highlighted genes")
    args = parser.parse_args()
    if not 0 <= args.fdr <= 1:
        parser.error("--fdr must be between 0 and 1")

    if args.foldchange_dir is None:
        args.foldchange_dir = next(
            (parent / "essentiality_Pergamon" for parent in BASE.parents
             if (parent / "essentiality_Pergamon").is_dir()),
            None,
        )
        if args.foldchange_dir is None:
            parser.error("Could not find essentiality_Pergamon; pass --foldchange-dir explicitly")
    missing = [
        path for timepoint in TIMEPOINTS
        for filename in ("lib_WT_hgnc.foldchange", "lib_WT_pr_hgnc")
        for path in [args.foldchange_dir / f"lib_WT_{timepoint}" / filename]
        if not path.is_file()
    ]
    if missing:
        parser.error("Missing fold-change or BAGEL files:\n  " + "\n  ".join(map(str, missing)))

    groups = load_protein_types(args.list_dir)
    summary, distributions, proteins = summarize_foldchanges(args.foldchange_dir, groups, args.fdr)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    save_plots(summary, distributions, args.output_dir, args.fdr, label_hits=True)
    summary.to_csv(args.output_dir / "protein_type_foldchange.tsv", sep="\t", index=False, na_rep="NA")
    for timepoint in TIMEPOINTS:
        proteins.loc[proteins["Timepoint"] == timepoint].to_csv(
            args.output_dir / f"WT_{timepoint}_protein_annotations.tsv", sep="\t", index=False
        )
    print(f"Saved three box plots, fold-change summary, and protein annotations to {args.output_dir}")
