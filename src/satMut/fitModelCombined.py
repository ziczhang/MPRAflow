"""Fit the shared variant effects and replicate-specific DNA slopes for one condition."""
import argparse
import gzip

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.stats import t


# Step 1: Keep the variant columns shared by all matrices, in first-replicate order.
def shared_variants(paths):
    shared = None
    for path in paths:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as stream:
            header = stream.readline().rstrip("\r\n").split("\t")
        if header[:3] != ["#Barcode", "DNA", "RNA"] or len(set(header)) != len(header):
            raise ValueError(f"Expected unique columns starting with #Barcode, DNA, RNA in {path}")
        columns = header[3:]
        if shared is None:
            shared = columns
        else:
            present = set(columns)
            shared = [column for column in shared if column in present]
    return shared


# Step 2: Retain estimable coefficients in formula order when predictors are aliased.
def independent_columns(design):
    norms = np.linalg.norm(design, axis=0)
    # The design is already triangular from QR of the augmented matrix.
    if design.shape[0] >= design.shape[1] and (np.abs(design.diagonal()) > 1e-11 * norms).all():
        return list(range(design.shape[1]))
    basis = np.empty((len(design), min(design.shape)))
    keep = []
    for i, column in enumerate(design.T):
        if len(keep) == len(design):
            break
        residual = column.copy()
        orthogonal = basis[:, :len(keep)]
        for _ in range(2):
            residual -= orthogonal @ (orthogonal.T @ residual)
        length = np.linalg.norm(residual)
        if length > 1e-11 * norms[i]:
            basis[:, len(keep)] = residual / length
            keep.append(i)
    return keep


# Step 3: Fit log2 RNA using a common intercept, one log2 DNA slope per replicate, and the shared variants.
def fit_model(paths, replicates):
    variants = shared_variants(paths)
    columns = ["DNA", "RNA", *variants]
    terms = ["(Intercept)", *("isRep" + rep for rep in replicates),
             *("X" + name if name[0].isdigit() else name for name in variants)]
    n = 0
    factor = np.empty((0, len(terms) + 1))
    for i, path in enumerate(paths):
        # QR of [X | y] preserves the least-squares problem without storing every barcode in memory.
        for frame in pd.read_csv(path, sep="\t", usecols=columns, dtype=float, index_col=False, chunksize=8192):
            frame = frame.dropna(subset=columns)
            if frame.empty:
                continue
            if (frame[["DNA", "RNA"]] <= 0).any().any() or not np.isfinite(frame.to_numpy()).all():
                raise ValueError(f"Log2 model requires positive finite DNA and RNA and finite predictors in {path}")
            block = np.zeros((len(frame), len(terms) + 1))
            block[:, 0] = 1
            block[:, 1 + i] = np.log2(frame["DNA"])
            block[:, 1 + len(paths):-1] = frame[variants]
            block[:, -1] = np.log2(frame["RNA"])
            n += len(frame)
            factor = np.linalg.qr(np.vstack([factor, block]), mode="r")
    if not n:
        raise ValueError("No complete barcode observations for the combined model")
    design, response = factor[:, :-1], factor[:, -1]
    keep = independent_columns(design)
    q, r = np.linalg.qr(design[:, keep], mode="reduced")
    beta = solve_triangular(r, q.T @ response)
    df = n - len(keep)
    stderr = np.full(len(keep), np.nan)
    if df > 0:
        residual_sd = np.linalg.norm(response - design[:, keep] @ beta) / np.sqrt(df)
        stderr = residual_sd * np.linalg.norm(solve_triangular(r, np.eye(len(r))), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        statistic = beta / stderr
    return pd.DataFrame({"estimate": beta, "SE": stderr, "t": statistic, "p": 2 * t.sf(abs(statistic), df)},
                        index=[terms[i] for i in keep])


# Step 4: Write the headerless coefficient table consumed by the stats join.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("inputs", nargs="+", help="matrix paths followed by their replicate names")
    args = parser.parse_args()
    k, remainder = divmod(len(args.inputs), 2)
    if not k or remainder or len(set(args.inputs[k:])) != k:
        parser.error("Supply one matrix and one unique name per replicate")
    result = fit_model(args.inputs[:k], args.inputs[k:])
    result.to_csv(args.output, sep="\t", header=False, na_rep="NA", float_format="%.16g")


if __name__ == "__main__":
    main()
