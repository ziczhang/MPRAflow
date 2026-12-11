"""Summarize the per-insert tables from the MPRAflow count workflow."""
import argparse
from itertools import combinations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


# Step 1: Load the labeled replicate tables and keep the original condition-wide summary.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--condition", required=True)
    parser.add_argument("--counts", nargs=2, action="append", required=True, metavar=("REPLICATE", "TSV"))
    parser.add_argument("--labels")
    parser.add_argument("--thresh", type=int, default=10)
    args = parser.parse_args()
    frames = []
    for rep, path in sorted(args.counts):
        frame = pd.read_csv(path, sep="\t", dtype={"name": str}, keep_default_na=False)
        frame.insert(0, "replicate", rep)
        frame.insert(0, "condition", args.condition)
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    if data.duplicated(["replicate", "name"]).any():
        parser.error("Duplicate replicate/insert pair")
    selected = data.loc[data.n_obs_bc >= args.thresh]
    selected.to_csv("allreps.tsv", sep="\t", index=False)
    mean_ratio = selected.ratio.mean()
    pd.DataFrame([[args.condition, mean_ratio, np.log2(mean_ratio), selected.n_obs_bc.mean()]],
                 columns=["condition", "mean_ratio", "mean_log2", "mean_n_obs_bc"]).to_csv(
                     "average_allreps.tsv", sep="\t", index=False, na_rep="NA")
    cres = selected.loc[selected.name != "no_BC"].copy()
    summary = cres.groupby(["condition", "name"]).agg(n_replicates=("replicate", "size"),
        mean_replicate_log2=("log2", "mean"), mean_ratio=("ratio", "mean"), mean_n_obs_bc=("n_obs_bc", "mean"))
    summary["log2_mean_ratio"] = np.log2(summary.mean_ratio)
    summary.to_csv("average_per_cre.tsv", sep="\t")

    # Label files in published datasets are headerless. The distributed example has a header.
    data = data.loc[data.name != "no_BC"].copy()
    data["label"] = "NA"
    if args.labels:
        labels = pd.read_csv(args.labels, sep="\t", header=None, names=["name", "label"], dtype=str, keep_default_na=False)
        if len(labels) and tuple(labels.iloc[0]) in {("coord", "label"), ("name", "label")}:
            labels = labels.iloc[1:]
        data["label"] = data.name.map(labels.set_index("name").label).fillna("NA")
    reps = [rep for rep, _ in sorted(args.counts)]
    for a, b in combinations(reps, 2):
        first = data.loc[(data.replicate == a) & (data.n_obs_bc >= args.thresh)].set_index("name")
        second = data.loc[(data.replicate == b) & (data.n_obs_bc >= args.thresh)].set_index("name")
        pairs = first.merge(second, how="inner", left_index=True, right_index=True, suffixes=("_a", "_b"))
        prefix = f"{args.condition}_{a}_{b}"
        spearman = {}
        symmetry = 0
        for col, suffix in [("dna_count", "DNA"), ("rna_count", "RNA"), ("ratio", "Ratio")]:
            x, y = pairs[col + "_a"], pairs[col + "_b"]
            defined = x.nunique() > 1 and y.nunique() > 1
            r = np.log2(x).corr(np.log2(y)) if defined else np.nan
            rho = x.corr(y, method="spearman") if defined else np.nan
            spearman[col] = rho
            symmetry += abs(int((x > y).sum()) - int((x < y).sum()))
            fig, ax = plt.subplots()
            for label, part in pairs.groupby("label_a"):
                ax.scatter(np.log2(part[col + "_a"]), np.log2(part[col + "_b"]), s=5, label=label)
            ax.set(xlabel=f"log2 {suffix}, replicate {a}", ylabel=f"log2 {suffix}, replicate {b}",
                   title=f"Pearson r = {r:.3f}, Spearman ρ = {rho:.3f}, n = {len(x)}")
            if len(x) and args.labels:
                ax.legend(fontsize="small")
            fig.savefig(f"{prefix}_{suffix}_pairwise.png", bbox_inches="tight")
            plt.close(fig)
        with open(f"{prefix}_correlation.txt", "w") as out:
            print(f"{a} vs {b}:  RNA: {spearman['rna_count']:.5f} DNA: {spearman['dna_count']:.5f} "
                  f"ratio: {spearman['ratio']:.5f} NormSymmetry: {symmetry}", file=out)
    fig, axes = plt.subplots(len(reps), 1, squeeze=False, constrained_layout=True, figsize=(6, 2.4 * len(reps)))
    for rep, ax in zip(reps, axes[:, 0]):
        ax.hist(data.loc[data.replicate == rep, "n_obs_bc"], bins=50)
        ax.set(xlabel="Observed barcodes per insert", ylabel="Inserts", title=f"Replicate {rep}")
    fig.savefig(f"{args.condition}_barcodesPerInsert.png")
    plt.close(fig)
    # Draw per-insert ranges in batches; thousands of individual box artists are expensive.
    fig, ax = plt.subplots()
    if len(data):
        stats = data.groupby("name").log2.quantile([0, .25, .5, .75, 1]).unstack().sort_values(.5)
        stats["label"] = data.drop_duplicates("name").set_index("name").label
        stats["position"] = np.arange(len(stats))
        for label, part in stats.groupby("label"):
            dots = ax.scatter(part.position, part[.5], s=4, label=label)
            color = dots.get_facecolor()[0]
            ax.vlines(part.position, part[0], part[1], linewidth=.5, colors=[color])
            ax.vlines(part.position, part[.25], part[.75], linewidth=2, colors=[color])
        if args.labels:
            ax.legend(fontsize="small")
    ax.set(xticks=[], xlabel="Insert", ylabel="Replicate log2 RNA/DNA", title="Median, quartiles and range")
    fig.savefig(f"{args.condition}_all_barcodesPerInsert_box.png", bbox_inches="tight")
    plt.close(fig)
    fig, ax = plt.subplots()
    if len(data):
        sns.violinplot(data=data, x="label", y="log2", inner=None, color="lightgray", ax=ax)
        sns.boxplot(data=data, x="label", y="log2", width=.24, color="white", ax=ax)
        ax.tick_params(axis="x", labelrotation=45)
    ax.set(xlabel="Label", ylabel="Replicate log2 RNA/DNA")
    fig.savefig(f"{args.condition}_group_barcodesPerInsert_box.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
