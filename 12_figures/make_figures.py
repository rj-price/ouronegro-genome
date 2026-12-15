"""Main figures for the 'Ouro Negro' G3 Genome Report, all on OuroNegro_v1 coordinates.

Fig. 1  Hi-C contact map (500 kb bins; from hic_to_v1.py)   [function fig2 below; numbered by citation order]
Fig. 2  chromosome overview: gene density, LTR retrotransposon density, CpG methylation, centromeric
        satellite arrays, rDNA arrays, NLR loci, telomeres and gaps (500 kb windows)   [function fig1]
Fig. 3  dot plots against 'USDA Rattler', BAT93 and YP4 (assembly_trial/ref_compare/v1/*)
usage: python make_figures.py OUTDIR [fig1 fig2 fig3]   (env data_science: matplotlib 3.10, pandas 2.2)
Widths follow common GSA/OUP practice (single column 3.4 in, double 7.0 in); G3's own figure page was not found.
"""
import gzip
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

P = Path("/mnt/shared/scratch/jnprice/private/ouronegro")
A = P / "annotation"
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
WANT = set(sys.argv[2:]) or {"fig1", "fig2", "fig3"}
W = 500_000
CHROMS = [f"Chr{i:02d}" for i in range(1, 12)]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 2, "pdf.fonttype": 42, "svg.fonttype": "none"})
INK, MUTED, IDEO = "#1d2731", "#5a6470", "#d9d6cf"
CEN1, CEN2, NLR = "#6a4ce2", "#008a17", "#ec4647"   # validated as a set (all pairs, light surface)
FWD, REV = "#257de0", "#f47230"
BLUE = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
CM_GENE = LinearSegmentedColormap.from_list("gene", BLUE[1:])
CM_LTR = LinearSegmentedColormap.from_list("ltr", ["#fde6d8", "#f8a978", "#f47230", "#b9501c", "#6e2c0c"])
CM_CPG = LinearSegmentedColormap.from_list("cpg", ["#d9f4ee", "#7fd8c3", "#00b894", "#00806a", "#00463a"])
CM_HIC = LinearSegmentedColormap.from_list("hic", BLUE[1:])


def save(fig, name):
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
    print("wrote", OUT / name, file=sys.stderr)


def fasta_lengths_and_gaps(fa):
    lens, gaps, name, seq = {}, [], None, []
    def flush():
        if name in CHROMS:
            s = "".join(seq)
            lens[name] = len(s)
            gaps.extend((name, m.start(), m.end()) for m in re.finditer(r"[Nn]{100,}", s))
    for line in open(fa):
        if line.startswith(">"):
            flush(); name, seq = line[1:].split()[0], []
        elif name in CHROMS:
            seq.append(line.strip())
    flush()
    return lens, pd.DataFrame(gaps, columns=["chrom", "start", "end"])


def window_index(lens):
    return pd.MultiIndex.from_tuples([(c, w) for c in CHROMS for w in range(int(np.ceil(lens[c] / W)))],
                                     names=["chrom", "w"])


def bp_per_window(df, lens):
    """Bases of [start, end) intervals per window, split exactly at window edges, as % of the window."""
    df = df[df.chrom.isin(CHROMS)]
    out = {}
    for c, g in df.groupby("chrom"):
        n = int(np.ceil(lens[c] / W))
        cov = np.zeros(lens[c] + 1, dtype=np.int32)
        np.add.at(cov, g.start.values, 1); np.add.at(cov, g.end.values, -1)
        covered = (np.cumsum(cov)[:-1] > 0).astype(np.int64)  # overlapping records count once
        csum = np.concatenate([[0], np.cumsum(covered)])
        edges = np.minimum(np.arange(n + 1) * W, lens[c])
        span = np.diff(edges)
        out[c] = 100 * np.diff(csum[edges]) / span
    return out


def fig1():
    lens, gaps = fasta_lengths_and_gaps(A / "genome/OuroNegro_v1.fa")
    assert len(gaps) == 29, len(gaps)
    idx = window_index(lens)
    span = pd.Series([min(W, lens[c] - w * W) for c, w in idx], index=idx)
    # genes: count by gene start, per Mb
    gff = pd.read_csv(A / "merge/final_hx/OuroNegro_v1.genes.gff3", sep="\t", comment="#", header=None,
                      usecols=[0, 2, 3], names=["chrom", "type", "start"])
    gff = gff[(gff.type == "gene") & gff.chrom.isin(CHROMS)]
    genes = gff.assign(w=gff.start // W).groupby(["chrom", "w"]).size().reindex(idx, fill_value=0) / span * 1e6
    # LTR retrotransposons (EarlGrey v2), % of window
    rep = pd.read_csv(A / "earlgrey_v2/OuroNegro_EarlGrey/OuroNegro_summaryFiles/OuroNegro.filteredRepeats.bed",
                      sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "cls"])
    ltr = bp_per_window(rep[rep.cls.str.startswith("LTR")], lens)
    # CpG 5mC: mean per-site modification probability (pb-CpG-tools, combined strands) per window
    cpg = pd.read_csv(A / "centromeres/meth/OuroNegro_v1_cpg.combined.bed.gz", sep="\t", comment="#", header=None,
                      usecols=[0, 1, 3], names=["chrom", "start", "score"])
    cpg = cpg[cpg.chrom.isin(CHROMS)]
    cpg = cpg.assign(w=cpg.start // W).groupby(["chrom", "w"]).score.mean().reindex(idx)
    cen = pd.read_csv(A / "centromeres/centromere_candidates.tsv", sep="\t").set_index("chrom")
    nlr = pd.read_csv(A / "nlr_annotator/OuroNegro_v1_NLR.bed", sep="\t", comment="#", header=None,
                      usecols=[0, 1, 2], names=["chrom", "start", "end"])
    nlr = nlr[nlr.chrom.isin(CHROMS) & ~nlr.chrom.astype(str).str.startswith("track")]
    # rDNA arrays: 500 kb windows with >= 10 barrnap 18S (45S unit) or >= 10 5S copies
    rr = pd.read_csv(A / "centromeres/rrna_euk.gff3", sep="\t", comment="#", header=None,
                     usecols=[0, 3, 8], names=["chrom", "start", "attr"])
    rr["kind"] = rr.attr.str.extract(r"Name=([^;]+)")[0].map({"18S_rRNA": "45S", "5S_rRNA": "5S"})
    rr = rr.dropna(subset=["kind"]).assign(w=lambda d: d.start // W)
    rdna = rr.groupby(["chrom", "kind", "w"]).size().reset_index(name="n").query("n >= 10")
    # telomeres: arrays within 10 kb of a chromosome end (telomere_scan.py on v1)
    tel = pd.read_csv(P / "assembly_trial/curation/v1/telomere_arrays.tsv", sep="\t")
    tel = tel[tel.contig.isin(CHROMS) & (tel.dist_from_end <= 10_000) & tel.position.isin(["start", "end"])]
    tel = set(zip(tel.contig, tel.position))
    assert len(tel) == 14, sorted(tel)

    gmax = np.nanpercentile(genes.values, 99)
    fig = plt.figure(figsize=(7.0, 7.8))
    maxlen = max(lens.values()) / 1e6
    top, bottom, gapf = 0.985, 0.12, 0.01
    rowh = (top - bottom - 10 * gapf) / 11
    strips = [(genes, CM_GENE, (0, gmax)), (None, CM_LTR, (0, 100)), (cpg, CM_CPG, (0, 100))]
    for r, c in enumerate(CHROMS):
        y0 = top - (r + 1) * rowh - r * gapf
        ax = fig.add_axes([0.075, y0, 0.86, rowh])
        L = lens[c] / 1e6
        n = int(np.ceil(lens[c] / W))
        edges = np.append(np.arange(n) * W / 1e6, L)
        for k, (ser, cm, (lo, hi)) in enumerate(strips):
            v = ltr[c] if ser is None else ser.loc[c].values
            yb = 3.25 - k * 0.95
            ax.pcolormesh(edges, [yb, yb + 0.85], np.ma.masked_invalid(v)[None, :], cmap=cm, vmin=lo, vmax=hi,
                          shading="flat", rasterized=True)
        # ideogram
        ax.add_patch(Rectangle((0, 0.05), L, 0.55, facecolor=IDEO, edgecolor="none"))
        s, e, sat = cen.loc[c, "start"] / 1e6, cen.loc[c, "end"] / 1e6, cen.loc[c, "satellite"]
        for _, gp in gaps[gaps.chrom == c].iterrows():
            ax.plot([gp.start / 1e6] * 2, [0.0, 0.65], color="white", lw=0.9, solid_capstyle="butt", zorder=2)
        # arrays narrower than 0.5 Mb (Chr09, Chr10) are widened about their centre so they stay visible
        w = max(e - s, 0.5); cx = (s + e) / 2
        ax.add_patch(Rectangle((cx - w / 2, 0.05), w, 0.55, facecolor=CEN1 if sat == "CentPv1" else CEN2,
                               edgecolor="none", zorder=3))
        for _, x in rdna[rdna.chrom == c].groupby("kind"):
            a, b = x.w.min() * W / 1e6, min((x.w.max() + 1) * W, lens[c]) / 1e6
            ax.plot([a, b], [-0.25, -0.25], color=INK, lw=1.6, solid_capstyle="butt")
            ax.text(b + 0.4, -0.25, f"{x.kind.iloc[0]} rDNA", va="center", ha="left", fontsize=6, color=INK)
        nl = nlr[nlr.chrom == c]
        ax.vlines((nl.start + nl.end) / 2e6, 0.62, 0.92, color=NLR, lw=0.45)
        for end, xpos in (("start", -0.15), ("end", L + 0.15)):
            if (c, end) in tel:
                ax.plot(xpos, 0.33, marker=">" if end == "end" else "<", ms=3.2, color=INK, mec="none")
        ax.set_xlim(-0.9, maxlen + 0.6); ax.set_ylim(-0.55, 4.15)
        ax.set_yticks([]); ax.spines[["left", "right", "top"]].set_visible(False)
        ax.text(-1.4, 1.9, c, ha="right", va="center", fontsize=7, color=INK)
        ax.text(L + 1.2, 0.33, f"{L:.1f} Mb", ha="left", va="center", fontsize=6, color=MUTED)
        if r < len(CHROMS) - 1:
            ax.spines["bottom"].set_visible(False); ax.set_xticks([])
        else:
            ax.set_xticks(range(0, 70, 10)); ax.set_xlabel("Position (Mb)")
            ax.spines["bottom"].set_bounds(0, 65)
    # colour bars and legend
    cb_y = 0.035
    for i, (lab, cm, (lo, hi)) in enumerate([("Genes per Mb", CM_GENE, (0, gmax)),
                                             ("LTR retrotransposons (%)", CM_LTR, (0, 100)),
                                             ("CpG methylation (%)", CM_CPG, (0, 100))]):
        cax = fig.add_axes([0.075 + i * 0.215, cb_y, 0.17, 0.012])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(lo, hi), cmap=cm), cax=cax, orientation="horizontal")
        cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=6, width=0.4, length=1.5)
        cb.set_label(lab, fontsize=6.5, labelpad=1)
    handles = [Patch(color=CEN1, label="CentPv1 array"), Patch(color=CEN2, label="CentPv2 array"),
               Line2D([], [], color=NLR, marker="|", ls="none", ms=5, mew=0.8, label="NLR locus"),
               Line2D([], [], color=INK, marker=">", ls="none", ms=3.5, label="Telomere")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.72, 0.008), frameon=False, fontsize=6,
               ncol=2, handlelength=1.2, columnspacing=0.8, labelspacing=0.5)
    # track labels beside the first row
    ax0 = fig.axes[0]
    for k, lab in enumerate(["Genes", "LTR", "CpG 5mC"]):
        ax0.text(maxlen + 0.6, 3.67 - k * 0.95, lab, ha="right", va="center", fontsize=6, color=MUTED)
    save(fig, "Fig2_chromosome_overview")


def fig2():
    d = np.load(OUT / "hic_v1_500kb.npz")
    M, binbp, lens = d["M"], int(d["binbp"]), d["lengths"]
    chroms = list(d["chroms"])
    bounds = np.cumsum(lens) / binbp
    mids = (np.concatenate([[0], bounds[:-1]]) + bounds) / 2
    pos = M[M > 0]
    fig, ax = plt.subplots(figsize=(4.6, 4.6))
    im = ax.imshow(np.where(M > 0, M, np.nan), cmap=CM_HIC, norm=LogNorm(vmin=1, vmax=np.percentile(pos, 99.9)),
                   interpolation="none", origin="upper", extent=(0, M.shape[0], M.shape[0], 0), rasterized=True)
    for b in bounds[:-1]:
        ax.axhline(b, color=INK, lw=0.3, alpha=0.6); ax.axvline(b, color=INK, lw=0.3, alpha=0.6)
    ax.set_xticks(mids); ax.set_xticklabels([str(int(c[3:])) for c in chroms], fontsize=6)
    ax.set_yticks(mids); ax.set_yticklabels([str(int(c[3:])) for c in chroms], fontsize=6)
    ax.tick_params(length=0)
    ax.set_xlabel("Chromosome"); ax.set_ylabel("Chromosome")
    cax = fig.add_axes([0.92, 0.25, 0.022, 0.5])
    cb = fig.colorbar(im, cax=cax); cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=6, width=0.4)
    cb.set_label(f"Hi-C contacts per {binbp // 1000} kb bin pair", fontsize=6)
    save(fig, "Fig1_hic_contact_map")


def read_paf(d, ref):
    cols = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "match", "alen", "mapq"]
    paf = pd.read_csv(d / f"ON_vs_{ref}.paf", sep="\t", header=None, usecols=range(12), names=cols)
    win = paf.q.str.extract(r"^(?P<scaf>.+)_sliding:(?P<ws>\d+)-\d+$")
    off = win.ws.astype(int) - 1
    paf["q"], paf["qs"], paf["qe"] = win.scaf, paf.qs + off, paf.qe + off
    return paf[(paf.mapq >= 20) & (paf.alen >= 10_000) & paf.q.isin(CHROMS) & paf.t.isin(CHROMS)]


def fig3():
    lens, _ = fasta_lengths_and_gaps(A / "genome/OuroNegro_v1.fa")
    refs = [("Rattler", "'USDA Rattler'"), ("BAT93-TE", "BAT93"), ("YP4", "YP4")]
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.55), gridspec_kw={"wspace": 0.12})
    qoff = dict(zip(CHROMS, np.cumsum([0] + [lens[c] for c in CHROMS[:-1]])))
    qtot = sum(lens.values())
    for k, (ax, (ref, lab)) in enumerate(zip(axes, refs)):
        d = P / "assembly_trial/ref_compare/v1" / ref
        fai = pd.read_csv(P / f"assembly_trial/ref_compare/refs/{ref}.fa.fai", sep="\t", header=None, index_col=0)[1]
        tlen = {c: fai[c] for c in CHROMS}
        toff = dict(zip(CHROMS, np.cumsum([0] + [tlen[c] for c in CHROMS[:-1]])))
        ttot = sum(tlen.values())
        paf = read_paf(d, ref)
        for strand, col in (("+", FWD), ("-", REV)):
            p = paf[paf.strand == strand]
            x0 = (p.t.map(toff) + p.ts) / 1e6; x1 = (p.t.map(toff) + p.te) / 1e6
            y0 = (p.q.map(qoff) + p.qs) / 1e6; y1 = (p.q.map(qoff) + p.qe) / 1e6
            if strand == "-":
                y0, y1 = y1, y0
            segs = np.stack([np.column_stack([x0, y0]), np.column_stack([x1, y1])], axis=1)
            ax.add_collection(LineCollection(segs, colors=col, linewidths=0.8, capstyle="round"))
        for v in list(toff.values())[1:]:
            ax.axvline(v / 1e6, color=IDEO, lw=0.4, zorder=0)
        for v in list(qoff.values())[1:]:
            ax.axhline(v / 1e6, color=IDEO, lw=0.4, zorder=0)
        ax.set_xlim(0, ttot / 1e6); ax.set_ylim(0, qtot / 1e6)
        ax.set_xticks([(toff[c] + tlen[c] / 2) / 1e6 for c in CHROMS])
        ax.set_xticklabels([str(int(c[3:])) for c in CHROMS], fontsize=6)
        ax.set_yticks([(qoff[c] + lens[c] / 2) / 1e6 for c in CHROMS])
        ax.set_yticklabels([str(int(c[3:])) for c in CHROMS] if k == 0 else [], fontsize=6)
        ax.tick_params(length=0)
        ax.set_xlabel(f"{lab} chromosome", fontsize=6.5)
        ax.set_box_aspect(1)
        ax.text(0.0, 1.03, "ABC"[k], transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    axes[0].set_ylabel("'Ouro Negro' chromosome", fontsize=6.5)
    axes[2].legend(handles=[Line2D([], [], color=FWD, lw=1.2, label="Forward"),
                            Line2D([], [], color=REV, lw=1.2, label="Reverse")],
                   loc="lower right", frameon=False, fontsize=6, handlelength=1.2)
    save(fig, "Fig3_dotplots")


for f in ("fig1", "fig2", "fig3"):
    if f in WANT:
        globals()[f]()
