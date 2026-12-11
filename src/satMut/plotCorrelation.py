"""Plot replicate effects for shared variants meeting the barcode cutoff in both replicates."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# Step 1: Match finite variant effects after applying the barcode cutoff in each replicate.
def paired_effects(files, threshold):
    effects = []
    for path in files:
        table = pd.read_csv(path, sep="\t", usecols=["Position", "Barcodes", "Coefficient"], dtype={"Position": str})
        table["Position"] = table.Position.str.replace(r"\.d$", ".-", regex=True)
        eligible = table.loc[(table.Barcodes >= threshold) & np.isfinite(table.Coefficient)]
        series = eligible.set_index("Position").Coefficient
        if not series.index.is_unique:
            raise ValueError(f"Duplicate eligible variant identifiers in {path}")
        effects.append(series)
    return pd.concat(effects, axis=1, join="inner", keys=["first", "second"])


# Step 2: Report descriptive Pearson r when defined, including two nonconstant pairs.
def correlation_plot(data, names):
    fig, ax = plt.subplots(figsize=(12, 12))
    estimate = "undefined"
    if len(data) >= 2 and (data.nunique() > 1).all():
        estimate = f"{data['first'].corr(data['second']):.3f}"
    ax.set_title(f"{names[0]} vs. {names[1]}\nPearson r = {estimate} (n = {len(data)})")
    ax.set(xlabel=f"Log2 variant effect\n{names[0]}", ylabel=f"Log2 variant effect\n{names[1]}")
    ax.axline((0, 0), slope=1, color="gray", zorder=0)
    variant_type = np.where(data.index.str.endswith(".-"), "1 bp deletions", "SNVs")
    for color, (kind, subset) in zip(("#333399", "#339966"), data.groupby(variant_type)):
        ax.scatter(subset["first"], subset["second"], color=color, label=kind)
    if len(data):
        ax.legend(loc="lower right")
    return fig


# Step 3: Save the per-pair correlation PNG to the original workflow output path.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=2)
    parser.add_argument("names", nargs=2)
    parser.add_argument("threshold", type=int)
    parser.add_argument("output")
    args = parser.parse_args()
    fig = correlation_plot(paired_effects(args.files, args.threshold), args.names)
    fig.savefig(args.output, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
