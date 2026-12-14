import json
from pathlib import Path

import pandas as pd


def merge_guidecounts(
    library_file="/work/fuchs/agmisc/martinez/crispr_ipsc/Pergamon_reads.txt",
    processed_dir=Path(__file__).resolve().parent / "processed_Pergamon",
    output_file=None,
):
    """Merge library and WT counts by guide ID, retaining all guides.

    Missing counts are filled with zero. Return the path to the output TSV.
    """
    processed_dir = Path(processed_dir)
    output_file = (
        Path(output_file)
        if output_file is not None
        else processed_dir / "WT_guidecounts.tsv"
    )
    counts = pd.read_csv(
        library_file,
        sep="\t",
        usecols=["sgRNA", "gene", "Pergamon_Lib"],
        dtype={"sgRNA": str, "gene": str},
    ).rename(columns={"sgRNA": "Guide", "gene": "Gene"})
    counts = counts[["Guide", "Gene", "Pergamon_Lib"]]

    for timepoint in ("pulse_1", "pulse_2", "end_point"):
        for replicate in (1, 2):
            sample = f"WT_rep{replicate}_{timepoint}"
            sample_file = processed_dir / sample / f"{sample}_final_guidecounts.csv"
            sample_counts = pd.read_csv(
                sample_file, usecols=["Guide", sample], dtype={"Guide": str}
            )
            counts = counts.merge(
                sample_counts, on="Guide", how="outer", validate="one_to_one"
            )

    count_columns = counts.columns.drop(["Guide", "Gene"])
    counts[count_columns] = counts[count_columns].fillna(0).astype("int64")
    output_file.parent.mkdir(parents=True, exist_ok=True)
    counts.to_csv(output_file, sep="\t", index=False)
    return output_file


def annotate_alexandria_hgnc(
    processed_dir=Path(__file__).resolve().parent / "processed_Alexandria",
    mapping_file="/home/fuchs/agmisc/martinez/hgnc-mapper/hugo_to_hgnc.json",
):
    """Write HGNC-annotated copies of Alexandria summary tables.

    Insert HGNC_ID after Gene (sgRNA summaries) or id (gene summaries).
    Preserve original values and leave unmapped IDs blank. Return output paths.
    """
    with Path(mapping_file).open() as handle:
        mapping = json.load(handle)
    mapping = {symbol.strip().lower(): hgnc_id for symbol, hgnc_id in mapping.items()}

    processed_dir = Path(processed_dir)
    input_files = sorted(processed_dir.glob("*.txt"))
    input_files = [path for path in input_files if not path.stem.endswith("_hgnc")]
    if not input_files:
        raise FileNotFoundError(f"No Alexandria summary tables found in {processed_dir}")

    output_files = []
    for input_file in input_files:
        table = pd.read_csv(input_file, sep="\t", dtype=str, keep_default_na=False)
        gene_column = "Gene" if "Gene" in table.columns else "id"
        if gene_column not in table.columns:
            raise ValueError(f"{input_file} has neither a Gene nor an id column")
        hgnc_ids = table[gene_column].str.strip().str.lower().map(mapping).fillna("")
        table.insert(table.columns.get_loc(gene_column) + 1, "HGNC_ID", hgnc_ids)
        output_file = input_file.with_name(f"{input_file.stem}_hgnc{input_file.suffix}")
        table.to_csv(output_file, sep="\t", index=False)
        output_files.append(output_file)
    return output_files


def annotate_pergamon_hgnc(
    input_dir=Path(__file__).resolve().parent / "essentiality_Pergamon",
    mapping_file="/home/fuchs/agmisc/martinez/hgnc-mapper/hugo_to_hgnc.json",
):
    """Write HGNC-annotated PR and fold-change copies for pulse_1, pulse_2 and end_point.

    Insert HGNC_ID immediately after Gene or GENE. Preserve original values
    and leave unmapped IDs blank. Return the six output paths.
    """
    with Path(mapping_file).open() as handle:
        mapping = json.load(handle)
    mapping = {symbol.strip().lower(): hgnc_id for symbol, hgnc_id in mapping.items()}

    output_files = []
    for timepoint in ("pulse_1", "pulse_2", "end_point"):
        case_dir = Path(input_dir) / f"lib_WT_{timepoint}"
        for filename, gene_column in (("lib_WT_pr", "Gene"), ("lib_WT.foldchange", "GENE")):
            input_file = case_dir / filename
            table = pd.read_csv(input_file, sep="\t", dtype=str, keep_default_na=False)
            if gene_column not in table.columns:
                raise ValueError(f"{input_file} is missing the {gene_column} column")
            hgnc_ids = table[gene_column].str.strip().str.lower().map(mapping).fillna("")
            table.insert(table.columns.get_loc(gene_column) + 1, "HGNC_ID", hgnc_ids)
            output_file = input_file.with_name(f"{input_file.stem}_hgnc{input_file.suffix}")
            table.to_csv(output_file, sep="\t", index=False)
            output_files.append(output_file)
    return output_files


def merge_all_pergamon_guidecounts(
    processed_dir=Path(__file__).resolve().parent / "processed_Pergamon",
    library_file="/work/fuchs/agmisc/martinez/crispr_ipsc/Pergamon_reads.txt",
    mapping_file="/home/fuchs/agmisc/martinez/hgnc-mapper/hugo_to_hgnc.json",
    output_file=None,
):
    """Merge all sample raw counts and annotate genes with HGNC identifiers.

    Retain the union of sample guides, fill missing counts with zero, and
    leave unavailable gene annotations or HGNC IDs blank. Return the TSV path.
    """
    def sample_sort_key(path):
        sample = path.name[:-len("_final_guidecounts.csv")]
        for order, timepoint in enumerate(("pulse_1", "pulse_2", "end_point")):
            suffix = f"_{timepoint}"
            if sample.endswith(suffix):
                return sample[:-len(suffix)], order
        return sample, 3

    processed_dir = Path(processed_dir)
    input_files = sorted(processed_dir.glob("*/*_final_guidecounts.csv"), key=sample_sort_key)
    if not input_files:
        raise FileNotFoundError(f"No final guide-count CSVs found in {processed_dir}")

    sample_tables = []
    for input_file in input_files:
        sample = input_file.name[:-len("_final_guidecounts.csv")]
        table = pd.read_csv(
            input_file, usecols=["Guide", sample], dtype={"Guide": str},
            keep_default_na=False,
        ).set_index("Guide", verify_integrity=True)
        table[sample] = pd.to_numeric(table[sample], errors="raise")
        if table[sample].isna().any() or (table[sample] < 0).any() or (table[sample] % 1 != 0).any():
            raise ValueError(f"{input_file}: raw counts must be nonnegative integers")
        sample_tables.append(table)
    counts = pd.concat(sample_tables, axis=1, join="outer", verify_integrity=True)
    counts = counts.fillna(0).astype("int64").reset_index()

    annotations = pd.read_csv(
        library_file, sep="\t", usecols=["sgRNA", "gene"],
        dtype=str, keep_default_na=False,
    ).rename(columns={"sgRNA": "Guide", "gene": "Gene"})
    counts = counts.merge(annotations, on="Guide", how="left", validate="one_to_one")
    with Path(mapping_file).open() as handle:
        mapping = json.load(handle)
    mapping = {symbol.strip().lower(): hgnc_id for symbol, hgnc_id in mapping.items()}
    counts["Gene"] = counts["Gene"].fillna("")
    counts["HGNC_ID"] = counts["Gene"].str.strip().str.lower().map(mapping).fillna("")
    sample_columns = [column for table in sample_tables for column in table.columns]
    counts = counts[["Guide", "Gene", "HGNC_ID", *sample_columns]]

    output_file = (
        Path(output_file) if output_file is not None
        else processed_dir / "all_guidecounts_hgnc.tsv"
    )
    output_file.parent.mkdir(parents=True, exist_ok=True)
    counts.to_csv(output_file, sep="\t", index=False)
    return output_file


if __name__ == "__main__":
    print(f"Wrote {merge_guidecounts()}")
    print(f"Wrote {merge_all_pergamon_guidecounts()}")
    for output_file in annotate_alexandria_hgnc():
        print(f"Wrote {output_file}")
    for output_file in annotate_pergamon_hgnc():
        print(f"Wrote {output_file}")
