#!/usr/bin/env python
"""Summary figure for the ab initio NLR evaluation (reads nlr_eval/loci.tsv)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

D = Path("/mnt/shared/scratch/jnprice/private/ouronegro/annotation/nlr_eval")
TOOLS = ["Helixer", "Tiberius", "ANNEVO", "OrionGeno"]
INK, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d2", "#fcfcfb"
VERDICTS = {"contained": "#2a78d6", "partial": "#eb6834", "split": "#1baf7a", "fused": "#eda100", "none": "#e87ba4"}
SEQ = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281"]   # 0..4 tools, blue ramp 250-650

d = pd.read_csv(D / "loci.tsv", sep="\t")
d["proj"] = d["projection"].notna()

fig, axes = plt.subplots(1, 3, figsize=(16, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1, 0.9], wspace=0.45))
fig.patch.set_facecolor(SURF)


def style(ax):
    ax.set_facecolor(SURF)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


# A: how each tool's best model sits on the 456 loci
ax = axes[0]
style(ax)
for i, t in enumerate(TOOLS[::-1]):
    left = 0
    for v, c in VERDICTS.items():
        n = int((d[t] == v).sum())
        ax.barh(i, n, left=left, color=c, height=0.62, edgecolor=SURF, lw=2)
        if n >= 25:
            ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=7.5, color="white")
        left += n
ax.set_yticks(range(len(TOOLS)), TOOLS[::-1], color=INK)
ax.set_xlabel("NLR-Annotator loci (n = 456)", fontsize=8.5, color=MUTED)
ax.set_title("A  How each tool models the loci", loc="left", fontsize=10, color=INK, weight="bold")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c) for c in VERDICTS.values()], labels=list(VERDICTS), ncol=5,
          loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False, fontsize=8, handlelength=1, columnspacing=1)

# B: agreement between the four tools, split by whether a curated projection exists
ax = axes[1]
style(ax)
groups = [("with ≥95% curated\nprojection", d[d["proj"]]), ("no curated\nprojection", d[~d["proj"]])]
for i, (lab, g) in enumerate(groups[::-1]):
    left = 0
    for k in range(5):
        frac = (g["max_tools_agree"] == k).mean() * 100
        ax.barh(i, frac, left=left, color=SEQ[k], height=0.62, edgecolor=SURF, lw=2)
        if frac >= 7:
            ax.text(left + frac / 2, i, f"{frac:.0f}%", ha="center", va="center", fontsize=7.5, color="white" if k >= 1 else INK)
        left += frac
ax.set_yticks(range(2), [f"{lab}\n(n = {len(g)})" for lab, g in groups[::-1]], color=INK, fontsize=8.5)
ax.set_xlim(0, 100)
ax.set_xlabel("% of loci", fontsize=8.5, color=MUTED)
ax.set_title("B  Tools agreeing on the CDS (≥95%)", loc="left", fontsize=10, color=INK, weight="bold")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c) for c in SEQ], labels=[f"{k}" for k in range(5)], ncol=5,
          title="tools in agreement", title_fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False,
          fontsize=8, handlelength=1, columnspacing=1)

# C: per tool, loci whose model matches the curated projection
ax = axes[2]
style(ax)
p = d[d["proj"]]
for i, t in enumerate(TOOLS[::-1]):
    ident = int((p[f"{t}_vs_projection"] == "identical").sum())
    near = int((p[f"{t}_vs_projection"] == "near_identical").sum())
    ax.barh(i, ident, color="#1c5cab", height=0.62, edgecolor=SURF, lw=2)
    ax.barh(i, near, left=ident, color="#86b6ef", height=0.62, edgecolor=SURF, lw=2)
    ax.text(ident + near + 3, i, f"{ident + near} ({(ident + near) / len(p):.0%})", va="center", fontsize=8, color=INK)
ax.set_yticks(range(len(TOOLS)), TOOLS[::-1], color=INK)
ax.set_xlim(0, len(p))
ax.set_xlabel(f"loci with a curated projection (n = {len(p)})", fontsize=8.5, color=MUTED)
ax.set_title("C  Model matches curated projection", loc="left", fontsize=10, color=INK, weight="bold")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c) for c in ("#1c5cab", "#86b6ef")],
          labels=["identical CDS", "≥95% CDS shared"], ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.17),
          frameon=False, fontsize=8, handlelength=1)

fig.subplots_adjust(left=0.07, right=0.98, top=0.88, bottom=0.25)
fig.savefig(D / "images/summary.png", dpi=170, facecolor=SURF)
