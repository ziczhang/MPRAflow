# Modified in the ziczhang/MPRAflow maintenance fork.
# Author: Gracie Gordon 2019
# Combine a condition's replicate tables, preserving missing observations.
import csv

import click
import pandas as pd


# Step 1: Join replicate count tables by barcode.
@click.command()
@click.option('--condition', required=True, type=str, help='Name of the condition.')
@click.option('--counts', required=True, nargs=2, multiple=True,
              type=(str, click.Path(exists=True, readable=True)), help='Replicate name and count file. May be repeated.')
@click.option('--output', 'output_file', required=True, type=click.Path(writable=True), help='Output file.')
def cli(condition, counts, output_file):
    replicates = []
    seen = set()
    for rep, path in counts:
        if rep in seen:
            raise click.ClickException(f"Multiple count files for replicate {rep!r}")
        seen.add(rep)
        # merge_counts.py writes a header. Earlier standalone users supplied headerless files.
        with open(path, newline="") as source:
            has_header = next(csv.reader(source), []) == ["BC", "dna_count", "rna_count"]
        names = ["Barcode", f"DNA {rep} (condition {condition}, replicate {rep})",
                 f"RNA {rep} (condition {condition}, replicate {rep})"]
        table = pd.read_csv(path, names=names, header=0 if has_header else None, dtype=str, keep_default_na=False)
        table = table.set_index("Barcode")
        if not table.index.is_unique:
            raise click.ClickException(f"Repeated barcode in {path}")
        replicates.append(table)

    counts_table = pd.concat(replicates, axis=1).sort_index().sort_index(axis=1)
    counts_table.to_csv(output_file)


if __name__ == '__main__':
    cli()
