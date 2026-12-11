# Modified in the ziczhang/MPRAflow maintenance fork.
# Add the design sequence and assignment to each barcode in a condition.
import argparse
import pickle

from Bio import SeqIO
import pandas as pd

from count_assignments import barcode_labels, validate_design_ids


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("data")
parser.add_argument("coord_file")
parser.add_argument("out_f")
parser.add_argument("design_file")
parser.add_argument("bc_length", type=int, nargs="?", default=15)
args = parser.parse_args()
if args.bc_length < 1:
    parser.error("Barcode length must be positive")

with open(args.coord_file, 'rb') as source:
    labels = barcode_labels(pickle.load(source, encoding="latin1"))
with open(args.design_file) as design:
    records = list(SeqIO.parse(design, "fasta"))
try:
    validate_design_ids([rec.id for rec in records], labels)
except ValueError as error:
    parser.error(str(error))
fasta_dict = {rec.id: str(rec.seq).upper() for rec in records}
counts = pd.read_csv(args.data, dtype=str, keep_default_na=False)
counts = counts.loc[(counts["Barcode"].str.len() == args.bc_length) & ~counts["Barcode"].str.contains("N", case=False)].copy()
counts.insert(0, "label", counts["Barcode"].map(labels).fillna("no_BC"))
counts.insert(1, "Sequence", counts["label"].map(fasta_dict).fillna("NA"))
counts.to_csv(args.out_f, index=False, sep="\t")
