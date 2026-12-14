"""Compares Mash distances with fastANI on one genome set.

Inputs (produced by run_mash.sh SET and run_fastani.sh SET):
  SET_set.tsv                         accession, species, genus, taxid
  results/mash/SET_k{K}_s{S}.tsv      mash dist output
  results/fastani/SET.tsv             fastANI output
  results/time/SET/*.txt              /usr/bin/time -l output

Outputs:
  results/SET_summary.tsv   correlation, MAE, saturated pairs and ARI per (k, s)
  results/SET_timing.tsv    wall-clock time and peak memory per run
  plots/SET_scatter.png     3x3 scatter plots, one per (k, s)

Run from the benchmark folder:  python evaluate.py mixed   (or: python evaluate.py similar)
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import adjusted_rand_score

KS = [15, 21, 31]
SKETCH_SIZES = [100, 1000, 10000]
SPECIES_THRESHOLD = 0.05  # Mash distance ~ 95 % ANI

RESULTS = Path("results")
PLOTS = Path("plots")


def read_fastani(path):
    """fastANI pairs as distance 1 - ANI/100, averaged over both directions, self-pairs removed."""
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["query", "ref", "ani", "mapped", "total"])
    df = df[df["query"] != df["ref"]]
    # same unordered pair -> one key, average A->B and B->A
    df["a"] = df[["query", "ref"]].min(axis=1)
    df["b"] = df[["query", "ref"]].max(axis=1)
    pairs = df.groupby(["a", "b"], as_index=False)["ani"].mean()
    pairs["fastani_dist"] = 1 - pairs["ani"] / 100
    return pairs[["a", "b", "fastani_dist"]]


def read_mash(path):
    """Mash pairs (one row per unordered pair), self-pairs removed."""
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["ref", "query", "dist", "pvalue", "shared"])
    df = df[df["query"] != df["ref"]]
    df["a"] = df[["query", "ref"]].min(axis=1)
    df["b"] = df[["query", "ref"]].max(axis=1)
    return df.groupby(["a", "b"], as_index=False)["dist"].mean()


def mash_matrix(mash_pairs, names):
    """Square distance matrix in the order of names."""
    idx = {n: i for i, n in enumerate(names)}
    m = np.zeros((len(names), len(names)))
    for a, b, d in mash_pairs[["a", "b", "dist"]].itertuples(index=False):
        m[idx[a], idx[b]] = m[idx[b], idx[a]] = d
    return m


def species_ari(matrix, species):
    """Single-linkage clusters at the species threshold, compared with the species labels."""
    z = linkage(squareform(matrix, checks=False), method="single")
    clusters = fcluster(z, t=SPECIES_THRESHOLD, criterion="distance")
    return adjusted_rand_score(species, clusters), len(set(clusters))


def read_time(path):
    """Wall-clock seconds and peak memory (MB) from macOS /usr/bin/time -l output."""
    text = Path(path).read_text()
    real = float(re.search(r"([\d.]+) real", text).group(1))
    rss = int(re.search(r"(\d+)\s+maximum resident set size", text).group(1))
    return real, rss / 1e6


def main(name):
    PLOTS.mkdir(exist_ok=True)
    meta = pd.read_csv(f"{name}_set.tsv", sep="\t")
    names = sorted(meta["accession"])
    species = meta.set_index("accession").loc[names, "species"].tolist()
    fastani = read_fastani(RESULTS / "fastani" / f"{name}.tsv")

    rows = []
    fig, axes = plt.subplots(3, 3, figsize=(12, 12), sharex=True, sharey=True)
    for i, k in enumerate(KS):
        for j, s in enumerate(SKETCH_SIZES):
            mash = read_mash(RESULTS / "mash" / f"{name}_k{k}_s{s}.tsv")
            both = fastani.merge(mash, on=["a", "b"])
            diff = both["dist"] - both["fastani_dist"]
            ari, n_clusters = species_ari(mash_matrix(mash, names), species)
            rows.append({
                "k": k, "s": s,
                "pairs_compared": len(both),
                "pearson": pearsonr(both["dist"], both["fastani_dist"])[0],
                "spearman": spearmanr(both["dist"], both["fastani_dist"])[0],
                "mae": diff.abs().mean(),
                "saturated_pairs": int((mash["dist"] >= 1).sum()),
                "ari_species": ari,
                "clusters": n_clusters,
            })
            ax = axes[i, j]
            ax.scatter(both["fastani_dist"], both["dist"], s=6, alpha=0.5)
            ax.plot([0, 0.3], [0, 0.3], color="grey", lw=0.8, ls="--")
            ax.set_xlim(0, 0.25)
            ax.set_ylim(0, 0.3)
            n_sat = int((both["dist"] >= 1).sum())
            if n_sat:
                ax.text(0.02, 0.28, f"{n_sat} pairs at Mash distance 1 (off the plot)",
                        fontsize=8, color="firebrick", va="top")
            ax.set_title(f"k={k}, s={s}  (MAE {diff.abs().mean():.4f})", fontsize=10)
            if i == 2:
                ax.set_xlabel("1 - ANI/100 (fastANI)")
            if j == 0:
                ax.set_ylabel("Mash distance")
    fig.suptitle(f"Mash vs fastANI, {name} set ({len(names)} genomes, "
                 f"{len(fastani)} pairs with ANI > ~80 %)")
    fig.tight_layout()
    fig.savefig(PLOTS / f"{name}_scatter.png", dpi=150)

    summary = pd.DataFrame(rows)
    summary["species_in_set"] = len(set(species))
    summary.to_csv(RESULTS / f"{name}_summary.tsv", sep="\t", index=False, float_format="%.5f")

    timing = []
    for k in KS:
        for s in SKETCH_SIZES:
            for step in ["sketch", "dist"]:
                real, mem = read_time(RESULTS / "time" / name / f"mash_{step}_k{k}_s{s}.txt")
                timing.append({"tool": "mash", "step": step, "k": k, "s": s,
                               "seconds": real, "peak_mb": mem})
    real, mem = read_time(RESULTS / "time" / name / "fastani.txt")
    timing.append({"tool": "fastani", "step": "all_vs_all", "k": "", "s": "",
                   "seconds": real, "peak_mb": mem})
    pd.DataFrame(timing).to_csv(RESULTS / f"{name}_timing.tsv", sep="\t", index=False, float_format="%.2f")

    pd.set_option("display.width", 140)
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print()
    print(pd.DataFrame(timing).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "mixed")
