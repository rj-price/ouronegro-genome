"""Assign Ouro Negro scaffolds (aligned as 1 Mb windows) to G19833 chromosomes from a minimap2 PAF and draw a dot plot.

usage: python summarise_paf.py <paf> <outdir>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

MIN_MAPQ = 20
MIN_ALN = 10_000

cols = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "match", "alen", "mapq"]
paf = pd.read_csv(sys.argv[1], sep="\t", header=None, usecols=range(12), names=cols)
out = Path(sys.argv[2])
# Optional: reference short name (file names) and axis label; defaults are the G19833 comparison.
ref = sys.argv[3] if len(sys.argv) > 3 else "G19833"
ref_label = sys.argv[4] if len(sys.argv) > 4 else "G19833 v2.0 (Andean)"
# Query records are 1 Mb windows named <scaffold>_sliding:<start>-<end>; map back to scaffold coordinates
win = paf.q.str.extract(r"^(?P<scaf>.+)_sliding:(?P<ws>\d+)-\d+$")
off = win.ws.astype(int) - 1
paf["q"], paf["qs"], paf["qe"] = win.scaf, paf.qs + off, paf.qe + off
lens = pd.read_csv(out / "scaffold_lengths.tsv", sep="\t", header=None, names=["q", "len"])
paf["qlen"] = paf.q.map(dict(zip(lens.q, lens.len)))
paf = paf[(paf.mapq >= MIN_MAPQ) & (paf.alen >= MIN_ALN)]
paf["qspan"] = paf.qe - paf.qs

# Per scaffold: aligned bases to each reference sequence, best hit, and its share
by = paf.groupby(["q", "qlen", "t"]).agg(bp=("qspan", "sum"),
        fwd=("qspan", lambda s: s[paf.loc[s.index, "strand"] == "+"].sum())).reset_index()
rows = []
for (q, qlen), g in by.groupby(["q", "qlen"]):
    g = g.sort_values("bp", ascending=False)
    top = g.iloc[0]
    tot = g.bp.sum()
    rows.append({"scaffold": q, "len_Mb": qlen / 1e6, "aligned_Mb": tot / 1e6,
                 "best_ref": top.t, "pct_to_best": 100 * top.bp / tot,
                 "orient": "+" if top.fwd >= top.bp / 2 else "-",
                 "second_ref": g.iloc[1].t if len(g) > 1 else "",
                 "pct_to_second": 100 * g.iloc[1].bp / tot if len(g) > 1 else 0})
summ = pd.DataFrame(rows).sort_values("len_Mb", ascending=False)

# Span of each scaffold's best-hit alignments on the reference chromosome
spans = paf.merge(summ[["scaffold", "best_ref"]], left_on=["q", "t"], right_on=["scaffold", "best_ref"])
sp = spans.groupby("q").agg(ref_start_Mb=("ts", lambda s: s.quantile(0.01) / 1e6),
                            ref_end_Mb=("te", lambda s: s.quantile(0.99) / 1e6))
summ = summ.merge(sp, left_on="scaffold", right_index=True, how="left")
summ.to_csv(out / f"scaffold_to_{ref}.tsv", sep="\t", index=False, float_format="%.2f")
print(summ.head(20).to_string(index=False, float_format=lambda x: f"{x:.2f}"))

# Reference chromosome coverage by the 12 largest scaffolds
chrs = paf[paf.t.str.startswith("Chr")][["t", "tlen"]].drop_duplicates().sort_values("t")
print("\nRef chromosome: covered by scaffolds (bp aligned, scaffold)")
big = summ.head(12).scaffold.tolist()
for t, tlen in chrs.itertuples(index=False):
    sub = paf[(paf.t == t) & paf.q.isin(big)].groupby("q").qspan.sum().sort_values(ascending=False)
    print(f"{t} ({tlen/1e6:.1f} Mb): " + ", ".join(f"{q} {v/1e6:.1f} Mb" for q, v in sub.items() if v > 5e5))

# Dot plot: 12 largest scaffolds vs the 11 chromosomes
qs = summ.head(12).sort_values(["best_ref", "ref_start_Mb"])
qoff, o = {}, 0
for q, l in zip(qs.scaffold, qs.len_Mb * 1e6):
    qoff[q] = o; o += l
toff, o2 = {}, 0
for t, l in chrs.itertuples(index=False):
    toff[t] = o2; o2 += l
d = paf[paf.q.isin(qoff) & paf.t.isin(toff)]
fig, ax = plt.subplots(figsize=(10, 10))
for r in d.itertuples():
    x0, x1 = toff[r.t] + r.ts, toff[r.t] + r.te
    y0, y1 = (qoff[r.q] + r.qs, qoff[r.q] + r.qe) if r.strand == "+" else (qoff[r.q] + r.qe, qoff[r.q] + r.qs)
    ax.plot([x0 / 1e6, x1 / 1e6], [y0 / 1e6, y1 / 1e6], color="#1f6fb4" if r.strand == "+" else "#c0392b", lw=1.2)
for v in toff.values(): ax.axvline(v / 1e6, color="0.85", lw=0.6)
for v in qoff.values(): ax.axhline(v / 1e6, color="0.85", lw=0.6)
ax.set_xticks([(toff[t] + l / 2) / 1e6 for t, l in chrs.itertuples(index=False)], chrs.t, rotation=90)
ax.set_yticks([(qoff[q] + l * 1e6 / 2) / 1e6 for q, l in zip(qs.scaffold, qs.len_Mb)], qs.scaffold)
ax.set_xlim(0, o2 / 1e6); ax.set_ylim(0, o / 1e6)
ax.set_xlabel(ref_label); ax.set_ylabel("Ouro Negro scaffolds")
ax.set_title(f"minimap2 asm20, MAPQ≥{MIN_MAPQ}, alignments ≥{MIN_ALN//1000} kb (blue +, red −)")
fig.tight_layout(); fig.savefig(out / f"dotplot_ON_vs_{ref}.png", dpi=150)
