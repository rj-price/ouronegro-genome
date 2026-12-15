"""Summarise HiFi read length/quality tables from seqkit fx2tab and plot distributions.

usage: python summarise.py <outdir> <label=read_len_qual.tsv.gz> [...]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GENOME = 587e6  # P. vulgaris G19833 v2.1 assembly size; GenomeScope estimate reported alongside
LEN_BINS = [10_000, 15_000, 20_000, 25_000]


def nx(lengths_desc, frac):
    cs = np.cumsum(lengths_desc)
    return int(lengths_desc[np.searchsorted(cs, cs[-1] * frac)])


def summarise(label, df):
    L = np.sort(df.len.to_numpy())[::-1]
    tot = L.sum()
    row = {
        "readset": label,
        "reads": len(L),
        "Gb": tot / 1e9,
        f"cov_{GENOME/1e6:.0f}Mb": tot / GENOME,
        "mean_len": L.mean(),
        "median_len": float(np.median(L)),
        "N10": nx(L, 0.1), "N50": nx(L, 0.5), "N90": nx(L, 0.9),
        "max_len": int(L[0]),
        "mean_Q": df.qual.mean(),
        "pct_reads_Q30+": 100 * (df.qual >= 30).mean(),
    }
    for b in LEN_BINS:
        keep = L[L >= b].sum()
        row[f"pct_bases_>={b//1000}kb"] = 100 * keep / tot
        row[f"cov_>={b//1000}kb"] = keep / GENOME
    row["pct_reads_<5kb"] = 100 * (L < 5000).mean()
    return row


def main():
    out = Path(sys.argv[1])
    sets = dict(a.split("=", 1) for a in sys.argv[2:])
    dfs = {k: pd.read_csv(v, sep="\t", header=None, names=["id", "len", "qual"],
                          usecols=[0, 1, 2]) for k, v in sets.items()}
    dfs["combined"] = pd.concat(dfs.values(), ignore_index=True)
    tab = pd.DataFrame([summarise(k, d) for k, d in dfs.items()])
    tab.to_csv(out / "hifi_summary.tsv", sep="\t", index=False, float_format="%.2f")
    print(tab.set_index("readset").T.to_string(float_format=lambda x: f"{x:,.2f}"))

    bins = np.arange(0, 60_001, 500)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    for k, d in dfs.items():
        if k == "combined":
            continue
        ax[0].hist(d.len, bins=bins, histtype="step", label=k, density=True)
        ax[1].hist(d.len, bins=bins, weights=d.len / 1e9, histtype="step", label=k)
        ax[2].hist(d.qual.clip(upper=60), bins=np.arange(15, 61, 1), histtype="step", label=k, density=True)
    ax[0].set(xlabel="Read length (bp)", ylabel="Fraction of reads", title="Read length distribution")
    ax[1].set(xlabel="Read length (bp)", ylabel="Gb per 500 bp bin", title="Yield by read length")
    ax[2].set(xlabel="Mean read QV (capped at 60)", ylabel="Fraction of reads", title="Read quality")
    for a in ax:
        a.legend()
    fig.tight_layout()
    fig.savefig(out / "hifi_length_quality.png", dpi=150)


if __name__ == "__main__":
    main()
