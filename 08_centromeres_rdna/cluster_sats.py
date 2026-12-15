"""Cluster TRF satellite consensuses (all-vs-all BLAST) into families; report per-chromosome array bp per family."""
import sys
from collections import defaultdict

import pandas as pd

allv, out = sys.argv[1], sys.argv[2]
b = pd.read_csv(allv, sep="\t", names=["q", "s", "pid", "len", "qlen"])
# Link two consensuses if >=75% identity over >=60% of the query (subject is a doubled consensus, so rotations match).
b = b[(b.q != b.s) & (b.pid >= 75) & (b.len >= 0.6 * b.qlen)]
names = [l[1:].strip() for l in open(allv.replace("allv.tsv", "cons.fa")) if l.startswith(">")]
parent = {n: n for n in names}


def find(n):
    while parent[n] != n:
        parent[n] = parent[parent[n]]
        n = parent[n]
    return n


for q, s in zip(b.q, b.s):
    parent[find(q)] = find(s)
groups = defaultdict(set)
for n in names:
    groups[find(n)].add(n)

rows = []
for i, comp in enumerate(sorted(groups.values(), key=lambda c: -sum(int(n.split(":")[1].split("|")[0].split("-")[1]) - int(n.split(":")[1].split("-")[0]) for n in c))):
    for n in comp:
        loc, per = n.split("|")
        chrom, rng = loc.split(":")
        s, e = map(int, rng.split("-"))
        rows.append((f"F{i+1}", chrom, s, e, int(per[1:])))
df = pd.DataFrame(rows, columns=["fam", "chrom", "start", "end", "period"])
df.to_csv(out, sep="\t", index=False)

# Merge overlapping arrays within family before summing bp.
def merged_bp(d):
    tot, cs, ce = 0, None, None
    for s, e in sorted(zip(d.start, d.end)):
        if ce is None or s > ce:
            if ce is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + (ce - cs if ce is not None else 0)

summ = df.groupby(["fam", "chrom"]).apply(merged_bp).unstack(fill_value=0)
summ["total"] = summ.sum(axis=1)
summ = summ.sort_values("total", ascending=False).head(12)
per = df.groupby("fam").period.agg(lambda p: p.mode().iloc[0])
summ.insert(0, "period", per.reindex(summ.index))
chrs = [c for c in summ.columns if c.startswith("Chr")] + ["total"]
summ[chrs] = (summ[chrs] / 1e3).round(0).astype(int)
pd.set_option("display.width", 250)
print("kb of array per chromosome (top families)")
print(summ[["period"] + chrs].to_string())
