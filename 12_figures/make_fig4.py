"""Fig. 4 for the 'Ouro Negro' G3 Genome Report: the disease resistance region on chromosome Pv04.

(a) The marker-defined Co-3^4/Phg-3 and Ur-14 intervals on OuroNegro_v1 Chr04, with NLR-Annotator
    loci, annotated genes and khipu satellite arrays.
(b) Order of the same ten Valentini et al. (2017) markers in 'Ouro Negro' and in G19833 v2.0, which
    places KASP146 and BARCPVSSR04590-04596 beyond BARCPVSSR04599.

Inputs (all written by scripts in the release repository):
  annotation/rgenes/valentini_markers.tsv            BLASTn positions of the published primers
  annotation/nlr_annotator/OuroNegro_v1_NLR.bed      NLR-Annotator loci
  annotation/merge/final_hx/OuroNegro_v1.genes.gff3  final gene models
  annotation/centromeres/trf/sat_families.tsv        TRF satellite arrays (F2 = khipu)

usage: python make_fig4.py OUTDIR    (env data_science: matplotlib 3.10, pandas 2.2)
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import pandas as pd

P = Path("/mnt/shared/scratch/jnprice/private/ouronegro")
A = P / "annotation"
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else P / "manuscript/figures/out")
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 2, "pdf.fonttype": 42, "svg.fonttype": "none"})
# the palette of Figs 1-3 (make_figures.py), validated as a set on a light surface
INK, MUTED, IDEO = "#1d2731", "#5a6470", "#d9d6cf"
NLR_C, GENE_C, SAT_C = "#ec4647", "#257de0", "#f2a600"
BAND = "#e7ebf1"      # marker-defined interval
MOVED = "#f47230"     # the markers that sit elsewhere in G19833 v2.0

CHR = "Chr04"
PANEL_A = (0.60e6, 1.80e6)   # window of panel (a)
PANEL_B = (0.0, 2.20e6)      # window of panel (b)
MAX_POS = 2.5e6              # primer hits beyond this are off-target (see valentini_markers.sh)
MOVED_SET = {"KASP146", "SSR04590", "SSR04592", "SSR04595", "SSR04596"}
# the two marker-defined intervals: (label, first marker, last marker)
INTERVALS = [("$\\it{Co}$-$\\it{3^4}$/$\\it{Phg}$-$\\it{3}$", "KASP152", "KASP153"),
             ("$\\it{Ur}$-$\\it{14}$", "SSR04596", "SSR04599")]


def nice(name):
    return name.replace("SSR", "BARCPVSSR")


def markers():
    """One row per marker per assembly: the span its primers cover on Chr04."""
    t = pd.read_csv(A / "rgenes/valentini_markers.tsv", sep="\t")
    t["marker"] = t.primer.str.replace(r"_(F_allele1|R|L)$", "", regex=True)
    t = t.assign(lo=t[["start", "end"]].min(axis=1), hi=t[["start", "end"]].max(axis=1))
    t = t[t.lo < MAX_POS]                     # drop the off-target BARCPVSSR04599 hits
    g = t.groupby(["assembly", "marker"]).agg(lo=("lo", "min"), hi=("hi", "max")).reset_index()
    g["mid"] = (g.lo + g.hi) / 2
    return g


def nlr_loci():
    b = pd.read_csv(A / "nlr_annotator/OuroNegro_v1_NLR.bed", sep="\t", comment="#", header=None,
                    usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "id"])
    return b[b.chrom == CHR].sort_values("start")


def genes():
    rows = []
    with open(A / "merge/final_hx/OuroNegro_v1.genes.gff3") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != CHR or f[2] != "gene":
                continue
            rows.append((int(f[3]), int(f[4]), f[6], re.search(r"ID=([^;]+)", f[8]).group(1)))
    return pd.DataFrame(rows, columns=["start", "end", "strand", "id"]).sort_values("start")


def khipu():
    """F2 arrays on Chr04, merged: TRF reports the same array once per period that fits it."""
    s = pd.read_csv(A / "centromeres/trf/sat_families.tsv", sep="\t")
    s = s[(s.fam == "F2") & (s.chrom == CHR)].sort_values("start")
    out = []
    for st, en in zip(s.start, s.end):
        if out and st <= out[-1][1]:
            out[-1][1] = max(out[-1][1], en)
        else:
            out.append([st, en])
    return pd.DataFrame(out, columns=["start", "end"])


def spread(xs, gap, lo, hi):
    """Label positions: start under the feature, then push apart until none are closer than gap."""
    out = list(xs)
    for _ in range(800):
        moved = False
        for i in range(len(out) - 1):
            d = out[i + 1] - out[i]
            if d < gap:
                shift = (gap - d) / 2
                out[i] -= shift
                out[i + 1] += shift
                moved = True
        out[0], out[-1] = max(out[0], lo), min(out[-1], hi)
        if not moved:
            break
    return out


def blocks(ax, df, y, h, colour, lo, hi, min_w=1500):
    """Draw features as rectangles on one track, widening anything too thin to see."""
    for st, en in zip(df.iloc[:, 0], df.iloc[:, 1]):
        if en < lo or st > hi:
            continue
        ax.add_patch(Rectangle((st, y), max(en - st, min_w), h, facecolor=colour, edgecolor="none"))


def marker_labels(ax, pos, names, y_tick, y_elbow, y_text, lo, hi, gap, colours=None):
    """Ticks at the true positions, labels spread out below and joined by leader lines."""
    order = sorted(range(len(pos)), key=lambda i: pos[i])
    xs = spread([pos[i] for i in order], gap, lo + gap / 2, hi - gap / 2)
    for x_label, i in zip(xs, order):
        c = (colours or {}).get(names[i], INK)
        ax.plot([pos[i], pos[i], x_label, x_label], [y_tick, y_elbow, y_elbow - 0.04, y_text],
                lw=0.5, color=c, zorder=3, clip_on=False, solid_joinstyle="miter")
        ax.text(x_label, y_text - 0.03, nice(names[i]), rotation=90, ha="center", va="top",
                fontsize=5.5, color=c)


def panel_a(ax, mk, nlr, gn, kp):
    lo, hi = PANEL_A
    on = mk[mk.assembly == "OuroNegro_v1"].set_index("marker")
    tracks = [("NLR loci", 3.05, NLR_C, nlr[["start", "end"]]),
              ("Genes", 2.50, GENE_C, gn[["start", "end"]]),
              ("khipu satellite", 1.95, SAT_C, kp[["start", "end"]])]

    for label, first, last in INTERVALS:          # shaded interval bands, behind everything
        a, b = on.loc[first, "lo"], on.loc[last, "hi"]
        ax.add_patch(Rectangle((a, 1.85), b - a, 1.55, facecolor=BAND, edgecolor="none", zorder=0))
        ax.text((a + b) / 2, 3.97, label, ha="center", va="bottom", fontsize=7.5, color=INK)
        ax.annotate("", xy=(a, 3.88), xytext=(b, 3.88),
                    arrowprops=dict(arrowstyle="|-|,widthA=0.25,widthB=0.25", lw=0.6, color=INK))
        ax.text((a + b) / 2, 3.81, f"{(b - a) / 1e3:.0f} kb", ha="center", va="top",
                fontsize=6, color=MUTED)

    for label, y, colour, df in tracks:
        ax.add_patch(Rectangle((lo, y), hi - lo, 0.30, facecolor=IDEO, edgecolor="none", zorder=0.5))
        blocks(ax, df, y, 0.30, colour, lo, hi)
        ax.text(lo - 0.012e6, y + 0.15, label, ha="right", va="center", fontsize=7, color=INK)

    # the single gene inside the Ur-14 interval, called out above the gene track
    g = gn[(gn.start > on.loc["SSR04596", "hi"]) & (gn.end < on.loc["SSR04599", "lo"])]
    for st, en, gid in zip(g.start, g.end, g.id):
        ax.annotate(gid.replace("OuroNegro_", ""), xy=((st + en) / 2, 2.82),
                    xytext=((st + en) / 2 + 0.075e6, 3.55), ha="left", va="center", fontsize=6,
                    color=GENE_C, arrowprops=dict(arrowstyle="-", lw=0.5, color=GENE_C))

    inside = [m for m in on.index if lo <= on.loc[m, "mid"] <= hi]
    marker_labels(ax, [on.loc[m, "mid"] for m in inside], inside,
                  y_tick=1.91, y_elbow=1.66, y_text=1.56, lo=lo, hi=hi, gap=0.082e6)

    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.10, 4.30)
    ticks = [0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8]
    ax.set_xticks([x * 1e6 for x in ticks])
    ax.set_xticklabels([f"{x:.1f}" for x in ticks])
    ax.set_xlabel("Position on chromosome Pv04 (Mb)", fontsize=7, labelpad=2)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)


def panel_b(ax, mk):
    lo, hi = PANEL_B
    on = mk[mk.assembly == "OuroNegro_v1"].set_index("marker")
    g1 = mk[mk.assembly == "G19833_v2.0"].set_index("marker")
    shared = [m for m in on.index if m in g1.index]
    y_on, y_g1, half = 1.0, 0.0, 0.05

    for label, y in (("'Ouro Negro'", y_on), ("G19833 v2.0", y_g1)):
        ax.add_patch(Rectangle((lo, y - half), hi - lo, 2 * half, facecolor=IDEO, edgecolor="none"))
        ax.text(lo - 0.022e6, y, label, ha="right", va="center", fontsize=7, color=INK)

    for m in shared:
        a, b = on.loc[m, "mid"], g1.loc[m, "mid"]
        c = MOVED if m in MOVED_SET else MUTED
        ax.plot([a, b], [y_on - half, y_g1 + half], lw=0.7, color=c, zorder=2)
        for pos, y in ((a, y_on), (b, y_g1)):
            ax.plot([pos, pos], [y - half, y + half], lw=1.0, color=c, zorder=3)

    def bracket(x0, x1, y, text, colour, up):
        """Span bracket above (up) or below a row, with its label beyond it."""
        tip, lab = (y + 0.17, y + 0.24) if up else (y - 0.17, y - 0.24)
        ax.annotate("", xy=(x0, tip), xytext=(x1, tip),
                    arrowprops=dict(arrowstyle="|-|,widthA=0.2,widthB=0.2", lw=0.6, color=colour))
        for x in (x0, x1):
            ax.plot([x, x], [y + half if up else y - half, tip], lw=0.5, color=colour, zorder=1)
        ax.text((x0 + x1) / 2, lab, text, ha="center", va="bottom" if up else "top",
                fontsize=6, color=colour)

    mv = sorted(MOVED_SET, key=lambda m: on.loc[m, "mid"])
    txt = "KASP146, BARCPVSSR04590-04596"
    bracket(on.loc[mv[0], "mid"], on.loc[mv[-1], "mid"], y_on, txt, MOVED, up=True)
    mvg = sorted(MOVED_SET, key=lambda m: g1.loc[m, "mid"])
    bracket(g1.loc[mvg[0], "mid"], g1.loc[mvg[-1], "mid"], y_g1, "the same five markers",
            MOVED, up=False)

    for y, tab in ((y_on, on), (y_g1, g1)):            # the marker the five are compared against
        x = tab.loc["SSR04599", "mid"]
        ax.text(x, y + (0.17 if y == y_g1 else -0.10), "BARCPVSSR04599", ha="center",
                va="bottom" if y == y_g1 else "top", fontsize=6, color=MUTED, zorder=4,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8))

    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.60, 1.62)
    ticks = [0, 0.5, 1.0, 1.5, 2.0]
    ax.set_xticks([x * 1e6 for x in ticks])
    ax.set_xticklabels(["0", "0.5", "1.0", "1.5", "2.0"])
    ax.set_xlabel("Position on chromosome Pv04 (Mb)", fontsize=7, labelpad=2)
    ax.set_yticks([])
    for s_ in ("left", "right", "top"):
        ax.spines[s_].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)


def main():
    mk, nlr, gn, kp = markers(), nlr_loci(), genes(), khipu()
    fig = plt.figure(figsize=(7.0, 5.5))
    ax_a = fig.add_axes([0.135, 0.520, 0.845, 0.410])
    ax_b = fig.add_axes([0.135, 0.130, 0.845, 0.232])
    panel_a(ax_a, mk, nlr, gn, kp)
    panel_b(ax_b, mk)

    handles = [Patch(facecolor=NLR_C, label="NLR-Annotator locus"),
               Patch(facecolor=GENE_C, label="Annotated gene"),
               Patch(facecolor=SAT_C, label="khipu satellite array"),
               Patch(facecolor=BAND, label="Marker-defined interval"),
               Line2D([], [], color=MOVED, lw=1.0,
                      label="Markers placed beyond BARCPVSSR04599 in G19833 v2.0")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.55, 0.002), handlelength=1.4, columnspacing=1.6)

    for ax, letter in ((ax_a, "a"), (ax_b, "b")):
        ax.text(-0.128, 1.0, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
                va="bottom", ha="left", color=INK)

    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"Fig4_pv04_resistance.{ext}", dpi=600 if ext == "png" else None,
                    facecolor="white")
    plt.close(fig)

    on = mk[mk.assembly == "OuroNegro_v1"].set_index("marker")
    for label, first, last in INTERVALS:
        a, b = on.loc[first, "lo"], on.loc[last, "hi"]
        sat = kp[(kp.start < b) & (kp.end > a)]
        covered = sum(min(e, b) - max(s, a) for s, e in zip(sat.start, sat.end))
        print(f"{re.sub(r'[$\\\\]|it|[{}]', '', label):14} {a:>9}-{b:<9} {(b - a) / 1e3:6.1f} kb  "
              f"NLR {((nlr.start < b) & (nlr.end > a)).sum()}  "
              f"genes {((gn.start < b) & (gn.end > a)).sum()}  "
              f"khipu {len(sat)} arrays, {covered / (b - a) * 100:.0f}% of the interval", file=sys.stderr)
    print(f"-> {OUT}/Fig4_pv04_resistance.png / .pdf", file=sys.stderr)


main()
