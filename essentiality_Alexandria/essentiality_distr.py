#!/usr/bin/env python3
"""Compare Alexandria fold-change distributions for BAGEL reference genes."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parent
ESSENTIAL_COLOR = "#8c78b8"
NON_ESSENTIAL_COLOR = "#6da9b9"


def read_reference_ids(path: Path) -> set[str]:
    """Read unique HGNC identifiers from a BAGEL reference table."""
    table = pd.read_csv(path, sep="\t", usecols=["HGNC_ID"], dtype=str)
    identifiers = set(table["HGNC_ID"].dropna().str.strip()) - {""}
    if not identifiers:
        raise ValueError(f"No HGNC identifiers found in {path}")
    return identifiers


def plot_essentiality_distributions(
    sgrna_path=BASE.parent / "processed_Alexandria/iPSCs-SAXL_LFC.sgrna_summary_hgnc.txt",
    gene_path=BASE.parent / "processed_Alexandria/iPSCs-SAXL_LFC.gene_summary_hgnc.txt",
    essential_path="/home/fuchs/agmisc/martinez/bagel/CEGv2.txt",
    non_essential_path="/home/fuchs/agmisc/martinez/bagel/NEGv1.txt",
    output_path=BASE / "output/essentiality_lfc_distributions.png",
) -> Path:
    """Save sgRNA and gene KDE panels, matching reference sets by HGNC_ID.

    Use sgRNA LFC and gene neg|lfc. Each reference distribution is normalized
    independently; rows without a matching HGNC identifier are excluded.
    """
    reference_sets = (
        ("Essential (CEGv2)", read_reference_ids(essential_path), ESSENTIAL_COLOR),
        ("Nonessential (NEGv1)", read_reference_ids(non_essential_path), NON_ESSENTIAL_COLOR),
    )
    panels = (
        (sgrna_path, "LFC", "sgRNA", "A  sgRNA fold-change distributions"),
        (gene_path, "neg|lfc", "gene", "B  Gene fold-change distributions"),
    )

    # Validate all four distributions before creating the figure.
    distributions = []
    for path, lfc_column, unit, title in panels:
        table = pd.read_csv(path, sep="\t", usecols=["HGNC_ID", lfc_column])
        table["HGNC_ID"] = table["HGNC_ID"].astype("string").str.strip()
        table[lfc_column] = pd.to_numeric(table[lfc_column], errors="raise")
        groups = []
        for label, identifiers, color in reference_sets:
            values = table.loc[table["HGNC_ID"].isin(identifiers), lfc_column]
            values = values[np.isfinite(values)]
            if len(values) < 2 or values.nunique() < 2:
                raise ValueError(f"{path}: insufficient variable LFC values for {label}")
            groups.append((label, color, values))
            print(f"{unit}: {label}: {len(values):,} matched rows with finite LFC")
        distributions.append((unit, title, groups))

    figure, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for axis, (unit, title, groups) in zip(axes, distributions):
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
        axis.set_xlabel(f"{unit.capitalize()} log2 fold change")
        axis.set_ylabel("Density")
        axis.legend(frameon=False, fontsize=8)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
    figure.suptitle("Alexandria: essential vs nonessential genes")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return output_path


if __name__ == "__main__":
    print(f"Saved KDE plots to {plot_essentiality_distributions()}")
