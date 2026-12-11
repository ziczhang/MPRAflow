# Modified in the ziczhang/MPRAflow maintenance fork.
# Author: Gracie Gordon 2019
# Combine per-barcode DNA and RNA counts and normalize each insert.
import pickle

import click
import numpy as np
import pandas as pd
from Bio import SeqIO

from count_assignments import barcode_labels, validate_design_ids


# Step 1: Join matching molecules and apply the requested barcode filters.
def read_counts(path, column):
    counts = pd.read_csv(path, sep=r"\s+", names=[column, "Barcode"],
                         dtype={column: "int64", "Barcode": str}, keep_default_na=False)
    if (counts[column] < 0).any() or counts["Barcode"].eq("").any():
        raise click.ClickException(f"Invalid count or barcode in {path}")
    return counts


# Step 2: Calculate normalized activity using the original library-size convention.
@click.command()
@click.option("--control-type", required=True, type=click.Choice(["DNA", "RNA"], case_sensitive=False))
@click.option("--control", "control_file", required=True, type=click.Path(exists=True))
@click.option("--experiment", "experiment_file", required=True, type=click.Path(exists=True))
@click.option("--coord", "coord_file", required=True, type=click.Path(exists=True))
@click.option("--design", "design_file", required=True, type=click.Path(exists=True))
@click.option("--merge-intersect", required=True, type=click.BOOL)
@click.option("--bc-length", required=True, type=click.IntRange(min=1))
@click.option("--min-dna-counts", default=0, type=click.IntRange(min=0))
@click.option("--min-rna-counts", default=0, type=click.IntRange(min=0))
@click.option("--output", "outfile", required=True, type=click.Path())
def cli(control_type, control_file, experiment_file, coord_file, design_file, merge_intersect,
        bc_length, min_dna_counts, min_rna_counts, outfile):
    dna_file, rna_file = (control_file, experiment_file) if control_type == "DNA" else (experiment_file, control_file)
    dna = read_counts(dna_file, "dna_count")
    rna = read_counts(rna_file, "rna_count")
    counts = dna.merge(rna, on="Barcode", how="inner" if merge_intersect else "outer", validate="one_to_one")
    columns = ["dna_count", "rna_count"]
    counts[columns] = counts[columns].fillna(0).astype("int64")
    counts = counts.loc[(counts.Barcode.str.len() == bc_length) & ~counts.Barcode.str.contains("N", case=False) &
                        (counts.dna_count >= min_dna_counts) & (counts.rna_count >= min_rna_counts)].copy()
    totals = counts[columns].sum()
    if (totals == 0).any():
        raise click.ClickException(f"Cannot normalize a zero-size library after filtering: {totals.to_dict()}")
    with open(coord_file, "rb") as handle:
        labels = barcode_labels(pickle.load(handle, encoding="latin1"))
    with open(design_file) as handle:
        design_ids = [record.id for record in SeqIO.parse(handle, "fasta")]
    try:
        validate_design_ids(design_ids, labels)
    except ValueError as error:
        raise click.ClickException(str(error)) from error
    counts["name"] = counts.Barcode.map(labels).fillna("no_BC")
    groups = counts.groupby("name", sort=True)
    result = groups[columns].sum()
    result["n_obs_bc"] = groups.size()
    for col in columns:
        result[col] = (result[col] + 1) / (result.n_obs_bc + 1) / totals[col] * 1_000_000
    result["ratio"] = result.rna_count / result.dna_count
    result["log2"] = np.log2(result.ratio)
    result.to_csv(outfile, columns=["dna_count", "rna_count", "ratio", "log2", "n_obs_bc"], sep="\t")


if __name__ == "__main__":
    cli()
