"""Summarise evidence for unplaced scaffolds: best Rattler hit and Hi-C contacts to chromosome-scaffold ends."""
import sys
import pandas as pd
fai = pd.read_csv("asm.fa.fai", sep="\t", header=None, usecols=[0, 1], names=["s", "len"]).set_index("s")["len"]
unp = [l.strip() for l in open("unplaced.txt")]
chroms = [f"scaffold_{i}" for i in range(1, 12)]
name = dict(zip(chroms, "Chr08 Chr07 Chr11 Chr01 Chr03 Chr04 Chr02 Chr05 Chr10 Chr09 Chr06".split()))
p = pd.read_csv("unplaced_vs_rattler.paf", sep="\t", header=None, usecols=range(12))
p = p[p[11] >= 20]
best = p.groupby([0, 5]).agg(aln=(10, "sum"), tstart=(7, "min"), tend=(8, "max"), tlen=(6, "first")).reset_index()
best = best.sort_values("aln", ascending=False).drop_duplicates(0).set_index(0)
px = pd.read_csv("pixels_64k.tsv.gz", sep="\t", header=None, names=["c1", "s1", "e1", "c2", "s2", "e2", "n"])
px = px[(px.c1 != px.c2)]
def region(c, s):  # chromosome-scaffold end bins (first/last 1 Mb)
    if c not in name: return None
    if s < 1_000_000: return f"{name[c]}:{c}:start"
    if s >= fai[c] - 1_000_000: return f"{name[c]}:{c}:end"
    return f"{name[c]}:{c}:mid"
rows = []
for u in unp:
    a = px[px.c1 == u][["c2", "s2", "n"]].rename(columns={"c2": "c", "s2": "s"})
    b = px[px.c2 == u][["c1", "s1", "n"]].rename(columns={"c1": "c", "s1": "s"})
    x = pd.concat([a, b])
    x["reg"] = [region(c, s) for c, s in zip(x.c, x.s)]
    tot = x.n.sum(); chromtot = x[x.reg.notna()].n.sum()
    g = x.dropna().groupby("reg").n.sum().sort_values(ascending=False)
    top = f"{g.index[0]} ({g.iloc[0]}, {100*g.iloc[0]/max(chromtot,1):.0f}%)" if len(g) else "-"
    r = best.loc[u] if u in best.index else None
    ref = f"{r[5]}:{r.tstart/1e6:.2f}-{r.tend/1e6:.2f} ({100*r.aln/fai[u]:.0f}%)" if r is not None else "-"
    rows.append((u, fai[u], ref, tot, top))
out = pd.DataFrame(rows, columns=["scaffold", "len", "rattler_best(aln%)", "hic_trans", "hic_top_region(n,%chrom)"])
out.to_csv("unplaced_evidence.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(out.sort_values("len", ascending=False).head(40).to_string(index=False))
