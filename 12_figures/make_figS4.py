"""Supplementary Fig. S4 and the depth numbers for the text: HiFi read depth in 100 kb windows on the
curated chromosomes, from all HiFi reads aligned to v1 plus the chloroplast and mitochondrial genomes
(assembly_trial/qc_v1_depth, nf-core minimap2/align + mosdepth), so organelle reads map to the organelles
and not to nuclear insertions.
usage: python make_figS4.py OUTDIR   (env data_science)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

P = Path("/mnt/shared/scratch/jnprice/private/ouronegro")
D = P / "assembly_trial/qc_v1_depth/results"
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
CHROMS = [f"Chr{i:02d}" for i in range(1, 12)]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 2, "pdf.fonttype": 42})
INK, MUTED, BAND, LINE = "#1d2731", "#5a6470", "#e9e7e2", "#257de0"   # LINE = FWD in make_figures.py

w = pd.read_csv(D / "mosdepth/OuroNegro_v1_org.regions.bed.gz", sep="\t", header=None,
                names=["chrom", "s", "e", "depth"])
ch = w[w.chrom.isin(CHROMS) & ((w.e - w.s) >= 50_000)].copy()   # drop short chromosome-end windows
med = ch.depth.median()
ch["rel"] = ch.depth / med

lines = [f"median depth of chromosome windows (>=50 kb): {med:.1f}x (n = {len(ch)})"]
for lo, hi, lab in [(0, .25, "<0.25x"), (.25, .6, "0.25-0.6x"), (.6, 1.5, "0.6-1.5x"), (1.5, 3, "1.5-3x"), (3, 1e9, ">=3x")]:
    m = (ch.rel >= lo) & (ch.rel < hi)
    lines.append(f"{lab}: {m.sum()} windows ({100 * m.mean():.1f}%)")
hi = ch[ch.rel >= 1.5].sort_values("rel", ascending=False)
lines.append("windows >= 1.5x median:\n" + hi[["chrom", "s", "e", "depth", "rel"]].round(2).to_string(index=False))
# scaffold_10 17.1-17.7 Mb before curation; Chr09 is its reverse complement, so 22.7-23.3 Mb on v1
c9 = ch[(ch.chrom == "Chr09") & (ch.s >= 22_700_000) & (ch.e <= 23_300_000)]
lines.append(f"Chr09 22.7-23.3 Mb: mean {c9.depth.mean():.1f}x ({c9.depth.mean() / med:.2f} of median)")
c11 = w[(w.chrom == "Chr11") & (w.s >= 24_600_000) & (w.e <= 24_700_000)]
lines.append(f"Chr11 24.6-24.7 Mb (chloroplast insertion): {c11.depth.round(1).tolist()}")
org = w[w.chrom.isin(["OuroNegro_cp", "OuroNegro_mt"])]
lines.append("organelle mean depth: " + str(org.groupby("chrom")[["depth", "s", "e"]].apply(
    lambda g: round(float((g.depth * (g.e - g.s)).sum() / (g.e - g.s).sum()), 1)).to_dict()))
un = w[~w.chrom.isin(CHROMS + ["OuroNegro_cp", "OuroNegro_mt"])]
lines.append(f"unplaced scaffolds: median window depth {un.depth.median():.1f}x")
fs = D / "flagstat/OuroNegro_v1_org.flagstat"
if fs.exists():
    lines.append("flagstat:\n" + fs.read_text())
(OUT / "FigS4_depth_summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

# Figure: one row per chromosome, shared x scale (Mb) and y scale (fold of median, capped at 3)
CAP = 3.0
lens = ch.groupby("chrom").e.max()
fig, axes = plt.subplots(11, 1, figsize=(7.0, 8.2), sharex=True)
for ax, c in zip(axes, CHROMS):
    d = ch[ch.chrom == c]
    x = (d.s + d.e) / 2 / 1e6
    y = d.rel.clip(upper=CAP)
    ax.axhspan(0.6, 1.5, color=BAND, lw=0, zorder=0)
    ax.axhline(1, color=MUTED, lw=0.5, zorder=1)
    ax.plot(x, y, color=LINE, lw=0.8, zorder=2)
    clipped = d.rel > CAP
    ax.scatter(x[clipped], np.full(clipped.sum(), CAP), marker="^", s=10, color=INK, zorder=3, lw=0)
    ax.set_xlim(0, lens.max() / 1e6)
    ax.set_ylim(0, CAP + 0.15)
    ax.set_yticks([0, 1, 2, 3])
    ax.set_ylabel(c, rotation=0, ha="right", va="center", color=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=MUTED, labelcolor=INK)
axes[-1].set_xlabel("Position (Mb)")
fig.text(0.04, 0.5, f"Depth relative to the median ({med:.0f}×)", rotation=90, va="center", ha="center", color=INK)
fig.subplots_adjust(left=0.12, hspace=0.35)
for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
    fig.savefig(OUT / f"FigS4_read_depth.{ext}", bbox_inches="tight", **kw)
print("wrote", OUT / "FigS4_read_depth", file=sys.stderr)
