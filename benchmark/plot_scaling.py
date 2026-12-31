"""Plots wall-clock time and peak memory against the number of genomes.

Input:   results/scaling/SET/{tool}_n{N}_run{R}.txt   (/usr/bin/time -l output, from run_scaling.sh)
Outputs: results/SET_scaling.tsv   median seconds and peak memory per tool and N
         plots/SET_scaling.png     time and memory vs. number of genomes (log scales)

Run from the benchmark folder:  python plot_scaling.py mixed
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from evaluate import read_time

LABELS = {"mash_sketch": "Mash sketch (1 thread)", "mash_dist": "Mash all-vs-all distances (1 thread)",
          "mash_total": "Mash total", "fastani": "fastANI all-vs-all (4 threads)"}
COLORS = {"mash_sketch": "tab:blue", "mash_dist": "tab:orange", "mash_total": "tab:green", "fastani": "tab:red"}


def main(name):
    rows = []
    for path in sorted(Path("results/scaling", name).glob("*_n*_run*.txt")):
        tool, n, run = re.match(r"(.+)_n(\d+)_run(\d+)\.txt", path.name).groups()
        seconds, peak_mb = read_time(path)
        rows.append({"tool": tool, "genomes": int(n), "run": int(run), "seconds": seconds, "peak_mb": peak_mb})
    runs = pd.DataFrame(rows)

    # Mash total = sketch + distances of the same run; memory = the larger of the two steps
    mash = runs[runs["tool"].isin(["mash_sketch", "mash_dist"])]
    total = mash.groupby(["genomes", "run"]).agg(seconds=("seconds", "sum"), peak_mb=("peak_mb", "max")).reset_index()
    total["tool"] = "mash_total"
    runs = pd.concat([runs, total], ignore_index=True)

    summary = (runs.groupby(["tool", "genomes"])
                   .agg(seconds=("seconds", "median"), peak_mb=("peak_mb", "max"), runs=("run", "count"))
                   .reset_index())
    summary.to_csv(f"results/{name}_scaling.tsv", sep="\t", index=False, float_format="%.3f")

    fig, (ax_t, ax_m) = plt.subplots(1, 2, figsize=(12, 4.8))
    for tool in ["mash_sketch", "mash_dist", "mash_total", "fastani"]:
        part = summary[summary["tool"] == tool]
        style = "--" if tool in ("mash_sketch", "mash_dist") else "-"
        ax_t.plot(part["genomes"], part["seconds"], style, marker="o", color=COLORS[tool], label=LABELS[tool])
        if tool != "mash_total":
            ax_m.plot(part["genomes"], part["peak_mb"], style, marker="o", color=COLORS[tool], label=LABELS[tool])
    for ax, label in [(ax_t, "Wall-clock time (s, median of runs)"), (ax_m, "Peak memory (MB)")]:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([10, 25, 50, 100])
        ax.set_xticklabels(["10", "25", "50", "100"])
        ax.set_xlabel("Number of genomes")
        ax.set_ylabel(label)
        ax.grid(True, which="both", alpha=0.3)
    ax_t.legend(fontsize=8)
    ax_m.legend(fontsize=8)
    fig.suptitle(f"Time and memory vs. number of genomes, {name} set (Mash k=21, s=1000)")
    fig.tight_layout()
    Path("plots").mkdir(exist_ok=True)
    fig.savefig(f"plots/{name}_scaling.png", dpi=150)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "mixed")
