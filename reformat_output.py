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

    for timepoint in (1, 2, 3):
        for replicate in (1, 2):
            sample = f"WT_rep{replicate}_T{timepoint}"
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


if __name__ == "__main__":
    print(f"Wrote {merge_guidecounts()}")
