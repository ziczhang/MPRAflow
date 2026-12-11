# Modified in the ziczhang/MPRAflow maintenance fork.
# Author: Gracie Gordon 2019
# Join DNA and RNA barcode counts for a single replicate.
import argparse

import pandas as pd


parser = argparse.ArgumentParser(description="Join DNA and RNA counts by barcode.")
parser.add_argument("control_type", type=str.upper, choices=["DNA", "RNA"])
parser.add_argument("control_file")
parser.add_argument("experiment_file")
parser.add_argument("outfile")
parser.add_argument("min_dna", nargs="?", type=int, default=0)
parser.add_argument("min_rna", nargs="?", type=int, default=0)
parser.add_argument("--merge-intersect", action="store_true", help="Require a barcode to occur in both input files.")
args = parser.parse_args()
if min(args.min_dna, args.min_rna) < 0:
    parser.error("Minimum counts must be nonnegative")
dnaloc, rnaloc = (args.control_file, args.experiment_file) if args.control_type == "DNA" else (args.experiment_file, args.control_file)
# Step 1: Read each sample's barcodes and nonnegative integer counts.
def read_counts(path, name):
    table = pd.read_csv(path, sep=r'\s+', names=[name, "BC"], dtype={name: "Int64", "BC": str}, keep_default_na=False)
    if not isinstance(table.index, pd.RangeIndex) or table["BC"].eq("").any() or table[name].isna().any() or table[name].lt(0).any():
        raise ValueError(f"Expected two columns (nonnegative count, barcode) in {path}")
    return table


dna = read_counts(dnaloc, "dna_count")
rna = read_counts(rnaloc, "rna_count")
out = dna.merge(rna, on="BC", how="inner" if args.merge_intersect else "outer", validate="one_to_one", sort=True)
keep = (out["dna_count"].fillna(0) >= args.min_dna) & (out["rna_count"].fillna(0) >= args.min_rna)
out.loc[keep].to_csv(args.outfile, columns=["BC", "dna_count", "rna_count"], index=False)
