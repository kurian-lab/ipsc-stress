#!/usr/bin/env python3
"""Plot WT-versus-library fold-change distributions by Day 0 final cluster."""

import argparse
from pathlib import Path
import sys

import pandas as pd


BASE = Path(__file__).resolve().parent
PROJECT_DIR = BASE.parents[1]
sys.path.insert(0, str(PROJECT_DIR / "proteins"))
from WT_Lib.proteins_type import DEFAULT_FDR, LIST_DIR, TIMEPOINTS, save_plots, summarize_foldchanges

CLUSTER_FILE = LIST_DIR / "Day0_clusters_id.csv"
GROUP_COLUMN = "Final Cluster"
CLUSTER_ORDER = (
    "48S_PIC", "Initiation", "eIF3_complex", "60S_alone", "40S_RPS", "60S_RPL",
    "Other_1", "Other_2", "Other_3", "Other_4", "Unassigned",
)


def load_clusters(path: Path):
    cluster_column = "Final_Cluster"
    columns = [cluster_column, "HGNC_ID", "Description"]
    proteins = pd.read_csv(path, usecols=columns, dtype=str, keep_default_na=False)
    proteins[columns] = proteins[columns].apply(lambda col: col.str.strip())
    proteins[cluster_column] = proteins[cluster_column].replace({"eIF3 complex": "eIF3_complex"})
    proteins = proteins.loc[proteins[cluster_column].ne("")]
    groups = {}
    for cluster, members in proteins.groupby(cluster_column, sort=False):
        mapped = members.loc[members["HGNC_ID"].ne("")]
        groups[cluster] = mapped.groupby("HGNC_ID")["Description"].agg(
            lambda names: "; ".join(dict.fromkeys(name for name in names if name))
        )
    if not groups:
        raise ValueError(f"{path}: no final cluster assignments found")
    ordered = dict.fromkeys((*CLUSTER_ORDER, *groups))
    return {cluster: groups[cluster] for cluster in ordered if cluster in groups}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clusters", type=Path, default=CLUSTER_FILE)
    parser.add_argument("--foldchange-dir", type=Path, default=PROJECT_DIR / "essentiality_Pergamon")
    parser.add_argument("--output-dir", type=Path, default=BASE / "output")
    parser.add_argument("--fdr", type=float, default=DEFAULT_FDR,
                        help="BAGEL FDR cutoff for highlighted genes (default: %(default)s)")
    args = parser.parse_args()
    if not 0 <= args.fdr <= 1:
        parser.error("--fdr must be between 0 and 1")

    groups = load_clusters(args.clusters)
    summary, distributions, proteins = summarize_foldchanges(args.foldchange_dir, groups, args.fdr)
    summary = summary.rename(columns={"Protein type": GROUP_COLUMN})
    proteins = proteins.rename(columns={"Protein type": GROUP_COLUMN})
    args.output_dir.mkdir(parents=True, exist_ok=True)
    save_plots(summary, distributions, args.output_dir, args.fdr, group_column=GROUP_COLUMN)
    summary.to_csv(args.output_dir / "final_cluster_foldchange.tsv", sep="\t", index=False, na_rep="NA")
    for timepoint in TIMEPOINTS:
        proteins.loc[proteins["Timepoint"] == timepoint].to_csv(
            args.output_dir / f"WT_{timepoint}_final_cluster_annotations.tsv", sep="\t", index=False
        )
    print(f"Saved final-cluster plots, summary, and protein annotations to {args.output_dir}")


if __name__ == "__main__":
    main()
