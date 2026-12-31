"""Builds UPGMA trees from Mash and fastANI distances and compares them with the taxonomy.

For every method (fastANI, and Mash for each k and s) it reports:
  - how many species (with at least 2 genomes) form one clade in the tree (monophyletic)
  - how many genera (with at least 2 genomes) form one clade
  - the normalised Robinson-Foulds distance to the fastANI tree (0 = same clades, 1 = none shared)

fastANI gives no value below about 80 % ANI; those pairs are set to MISSING_FASTANI (0.30),
just above the largest distance fastANI reports, so that distant genomes join last.

Inputs:  SET_set.tsv, results/mash/SET_k{K}_s{S}.tsv, results/fastani/SET.tsv
Outputs: results/SET_trees.tsv                  one row per method
         results/trees/SET_{method}.nwk         UPGMA trees, leaves named accession|Genus_species

Run from the benchmark folder:  python tree_eval.py mixed   (or: python tree_eval.py similar)
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform

from evaluate import KS, SKETCH_SIZES, mash_matrix, read_fastani, read_mash

MISSING_FASTANI = 0.30
RESULTS = Path("results")


def fastani_matrix(pairs, names):
    idx = {n: i for i, n in enumerate(names)}
    m = np.full((len(names), len(names)), MISSING_FASTANI)
    np.fill_diagonal(m, 0.0)
    for a, b, d in pairs[["a", "b", "fastani_dist"]].itertuples(index=False):
        m[idx[a], idx[b]] = m[idx[b], idx[a]] = d
    return m


def upgma(matrix):
    """UPGMA = average linkage on the distance matrix; returns the scipy root node."""
    return to_tree(linkage(squareform(matrix, checks=False), method="average"))


def clades(root):
    """All leaf sets below inner nodes, as frozensets of leaf indices."""
    out, stack = [], [root]
    while stack:
        node = stack.pop()
        if not node.is_leaf():
            out.append(frozenset(node.pre_order()))
            stack += [node.get_left(), node.get_right()]
    return out


def monophyletic(groups, clade_set):
    """Number of groups (with at least 2 members) whose members are exactly one clade."""
    tested = [g for g in groups if len(g) >= 2]
    return sum(1 for g in tested if frozenset(g) in clade_set), len(tested)


def robinson_foulds(clades_a, clades_b, n_leaves):
    """Normalised RF distance between two rooted binary trees on the same leaves."""
    a = {c for c in clades_a if 1 < len(c) < n_leaves}
    b = {c for c in clades_b if 1 < len(c) < n_leaves}
    return len(a ^ b) / (len(a) + len(b))


def newick(node, labels):
    if node.is_leaf():
        return labels[node.id]
    left, right = node.get_left(), node.get_right()
    return (f"({newick(left, labels)}:{(node.dist - left.dist) / 2:.6f},"
            f"{newick(right, labels)}:{(node.dist - right.dist) / 2:.6f})")


def main(name):
    meta = pd.read_csv(f"{name}_set.tsv", sep="\t")
    names = sorted(meta["accession"])
    info = meta.set_index("accession").loc[names]
    index = {n: i for i, n in enumerate(names)}
    species_groups = [[index[a] for a in g] for g in info.groupby("species").groups.values()]
    genus_groups = [[index[a] for a in g] for g in info.groupby("genus").groups.values()]
    # Newick-safe leaf names: no spaces, brackets, commas, colons or parentheses
    labels = [re.sub(r"[^\w.|-]", "_", f"{a}|{s}") for a, s in zip(names, info["species"])]

    methods = {"fastani": fastani_matrix(read_fastani(RESULTS / "fastani" / f"{name}.tsv"), names)}
    for k in KS:
        for s in SKETCH_SIZES:
            methods[f"mash_k{k}_s{s}"] = mash_matrix(read_mash(RESULTS / "mash" / f"{name}_k{k}_s{s}.tsv"), names)

    (RESULTS / "trees").mkdir(parents=True, exist_ok=True)
    trees = {m: upgma(mat) for m, mat in methods.items()}
    clade_lists = {m: clades(t) for m, t in trees.items()}
    rows = []
    for method, root in trees.items():
        clade_set = set(clade_lists[method])
        sp_ok, sp_n = monophyletic(species_groups, clade_set)
        ge_ok, ge_n = monophyletic(genus_groups, clade_set)
        rows.append({"method": method,
                     "species_monophyletic": sp_ok, "species_tested": sp_n,
                     "genera_monophyletic": ge_ok, "genera_tested": ge_n,
                     "rf_to_fastani": robinson_foulds(clade_lists[method], clade_lists["fastani"], len(names))})
        (RESULTS / "trees" / f"{name}_{method}.nwk").write_text(newick(root, labels) + ";\n")

    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / f"{name}_trees.tsv", sep="\t", index=False, float_format="%.4f")
    print(table.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "mixed")
