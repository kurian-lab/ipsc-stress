#!/usr/bin/env python3
"""Compare Pergamon fold-change distributions across WT timepoints."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
ESSENTIAL_COLOR = "#8c78b8"
NON_ESSENTIAL_COLOR = "#6da9b9"


def read_reference_ids(path: Path) -> set[str]:
    """Read unique gene symbols from a BAGEL reference table."""
    table = pd.read_csv(path, sep="\t", usecols=["GENE"], dtype=str)
    identifiers = set(table["GENE"].dropna().str.strip()) - {""}
    if not identifiers:
        raise ValueError(f"No gene symbols found in {path}")
    return identifiers


def plot_essentiality_distributions(
    input_dir=BASE,
    essential_path="/home/fuchs/agmisc/martinez/bagel/CEGv2.txt",
    non_essential_path="/home/fuchs/agmisc/martinez/bagel/NEGv1.txt",
    output_path=BASE / "output/essentiality_lfc_distributions.png",
) -> Path:
    """Save gene-level KDE panels for each of T1, T2 and T3.

    Average the two replicates per guide, then average guides per gene.
    Match reference sets by gene symbol and normalize each KDE independently.
    """
    reference_sets = (
        ("Essential (CEGv2)", read_reference_ids(essential_path), ESSENTIAL_COLOR),
        ("Nonessential (NEGv1)", read_reference_ids(non_essential_path), NON_ESSENTIAL_COLOR),
    )
    # Validate all distributions before creating the figure.
    distributions = []
    for timepoint in ("T1", "T2", "T3"):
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
        groups = []
        for label, identifiers, color in reference_sets:
            values = gene_table.loc[gene_table["GENE"].isin(identifiers), "LFC"]
            if len(values) < 2 or values.nunique() < 2:
                raise ValueError(f"{path}: insufficient variable gene LFC values for {label}")
            groups.append((label, color, values))
            print(f"{timepoint}: {label}: {len(values):,} matched genes")
        title = f"{timepoint} — Gene fold-change distributions"
        distributions.append((title, groups))

    figure, axes = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True, sharex=True)
    for axis, (title, groups) in zip(axes, distributions):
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
        axis.set_title(title)
        axis.set_xlabel("Gene log2 fold change")
        axis.set_ylabel("Density")
        axis.legend(frameon=False, fontsize=8)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
    figure.suptitle("Pergamon: essential vs nonessential genes — T1, T2, T3")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return output_path


if __name__ == "__main__":
    print(f"Saved KDE plots to {plot_essentiality_distributions()}")
