"""Per-chromosome centromere evidence: satellite arrays, CpG methylation, gene density, LTR density, HiFi depth (100 kb windows)."""
import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = "/home/jnprice/scratch/private/ouronegro/annotation"
C = f"{D}/centromeres"
W = 100_000
INK, MUTED, GRID = "#1d2731", "#5a6470", "#e3e1da"
COL = {"CentPv1": "#2a6fbf", "CentPv2": "#b5521b", "khipu": "#8a8f96"}

fai = pd.read_csv(f"{D}/genome/OuroNegro_v1.fa.fai", sep="\t", header=None, index_col=0)[1]
chroms = [f"Chr{i:02d}" for i in range(1, 12)]


def bin_sum(df, val=None):
    """Sum of val (or count) per (chrom, window)."""
    df = df[df.chrom.isin(chroms)].assign(w=lambda d: d.start // W)
    return df.groupby(["chrom", "w"])[val].sum() if val else df.groupby(["chrom", "w"]).size()


# Satellites: F1 = CentPv1-like, F4 = CentPv2-like, F2 = khipu (subtelomeric). Overlapping TRF records are clipped per window roughly by capping at W.
sat = pd.read_csv(f"{C}/trf/sat_families.tsv", sep="\t")
sat["kind"] = sat.fam.map({"F1": "CentPv1", "F4": "CentPv2", "F2": "khipu"})
sat = sat.dropna(subset=["kind"]).assign(bp=lambda d: d.end - d.start)
sats = {k: (bin_sum(sat[sat.kind == k], "bp").clip(upper=W) / W * 100) for k in COL}

# CpG methylation: mean site score per window.
cpg = pd.read_csv(f"{C}/meth/OuroNegro_v1_cpg.combined.bed.gz", sep="\t", comment="#", header=None, usecols=[0, 1, 3], names=["chrom", "start", "score"])
cpg = cpg[cpg.chrom.isin(chroms)].assign(w=lambda d: d.start // W).groupby(["chrom", "w"]).score.mean()

genes = pd.read_csv(f"{D}/abinitio/helixer/OuroNegro_helixer.gff3", sep="\t", comment="#", header=None, usecols=[0, 2, 3], names=["chrom", "type", "start"])
genes = bin_sum(genes[genes.type == "gene"])
genes = genes.reindex(pd.MultiIndex.from_tuples([(c, w) for c in chroms for w in range(int(np.ceil(fai[c] / W)))]), fill_value=0)

rep = pd.read_csv(f"{D}/earlgrey/OuroNegro_EarlGrey/OuroNegro_summaryFiles/OuroNegro.filteredRepeats.bed", sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "cls"])
ltr = rep[rep.cls.str.startswith("LTR")].assign(bp=lambda d: d.end - d.start)
ltr = bin_sum(ltr, "bp").clip(upper=W) / W * 100

dep = pd.read_csv(f"{C}/meth/win100k_all.tsv", sep="\t", header=None, names=["chrom", "start", "end", "sum", "n"])
dep = dep[dep.chrom.isin(chroms)].assign(w=lambda d: d.start // W, depth=lambda d: d["sum"] / (d.end - d.start)).set_index(["chrom", "w"]).depth

cand = pd.read_csv(f"{C}/centromere_candidates.tsv", sep="\t").set_index("chrom")

tracks = [("Satellite\n% of window", None), ("CpG 5mC\nmean %", cpg), ("Genes\nper 100 kb", genes), ("LTR\n% of window", ltr), ("HiFi depth", dep)]
fig, axes = plt.subplots(len(tracks), 11, figsize=(22, 9), sharey="row",
                         gridspec_kw={"width_ratios": [fai[c] for c in chroms], "wspace": 0.06, "hspace": 0.25})
for j, c in enumerate(chroms):
    nw = int(np.ceil(fai[c] / W))
    x = (np.arange(nw) + 0.5) * W / 1e6
    s, e = cand.loc[c, ["start", "end"]] / 1e6
    for i, (lab, ser) in enumerate(tracks):
        ax = axes[i, j]
        ax.axvspan(s, e, color="#f1e3d6" if cand.loc[c, "satellite"] == "CentPv2" else "#dde8f5", lw=0, zorder=0)
        if ser is None:
            for k in COL:
                y = sats[k].reindex(pd.MultiIndex.from_product([[c], range(nw)]), fill_value=0).values
                ax.bar(x, y, width=W / 1e6, color=COL[k], lw=0, label=k if j == 0 else None)
            ax.set_ylim(0, 100)
        else:
            y = ser.reindex(pd.MultiIndex.from_product([[c], range(nw)])).values
            ax.plot(x, y, color=INK, lw=1)
        ax.set_xlim(0, fai[c] / 1e6)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color(MUTED)
        ax.spines["bottom"].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelsize=8)
        if i < len(tracks) - 1:
            ax.set_xticklabels([])
        if j == 0:
            ax.set_ylabel(lab, color=INK, fontsize=9)
        else:
            ax.tick_params(axis="y", left=False)
            ax.spines["left"].set_visible(False)
    axes[0, j].set_title(c, color=INK, fontsize=11)
axes[-1, 5].set_xlabel("Position (Mb)", color=INK)
axes[3, 0].set_ylim(0, 100)
axes[4, 0].set_ylim(0, 100)  # a few collapsed repeats (e.g. Chr11 ~25 Mb) reach >10,000x
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper right", ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.9, 0.995))
fig.text(0.125, 0.975, "Shaded: candidate centromere (largest CentPv1 or CentPv2 array cluster)", color=MUTED, fontsize=10)
fig.savefig(f"{C}/centromere_overview.png", dpi=150, bbox_inches="tight", facecolor="white")

# Summary per candidate: methylation and gene density inside vs chromosome-wide.
rows = []
for c in chroms:
    s, e = cand.loc[c, ["start", "end"]]
    ws = range(int(s // W), int(e // W) + 1)
    inside = lambda ser: ser.reindex(pd.MultiIndex.from_product([[c], ws])).mean()
    whole = lambda ser: ser.loc[c].median()
    rows.append((c, cand.loc[c, "satellite"], round(s / 1e6, 2), round(e / 1e6, 2), round(inside(cpg), 1), round(whole(cpg), 1),
                 round(inside(genes.astype(float)), 1), round(whole(genes.astype(float)), 1), round(inside(dep), 1), round(whole(dep), 1)))
out = pd.DataFrame(rows, columns=["chrom", "satellite", "start_Mb", "end_Mb", "cpg_in", "cpg_chr_median", "genes_in", "genes_chr_median", "depth_in", "depth_chr_median"])
out.to_csv(f"{C}/centromere_summary.tsv", sep="\t", index=False)
print(out.to_string(index=False))
