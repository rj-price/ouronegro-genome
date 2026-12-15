"""Where along each chromosome the main satellite families sit (1 Mb bins with >=20 kb of array)."""
import pandas as pd
df = pd.read_csv("trf/sat_families.tsv", sep="\t")
fai = pd.read_csv("../genome/OuroNegro_v1.fa.fai", sep="\t", header=None, index_col=0)[1]
df = df[df.fam.isin(["F1", "F2", "F3", "F4", "F5", "F6"])]
df["len"] = df.end - df.start
print("unplaced kb:", (df[~df.chrom.str.startswith("Chr")].groupby("fam").len.sum() / 1e3).round().to_dict())
d = df[df.chrom.str.startswith("Chr")]
d = d.assign(mb=(d.start // 1e6).astype(int))
g = d.groupby(["chrom", "fam", "mb"]).len.sum()
g = g[g >= 20000]
for c in sorted(d.chrom.unique()):
    s = g.loc[c]
    print(f"{c} ({fai[c]/1e6:.1f} Mb): " + "; ".join(f"{f}@{m}:{v//1000}" for (f, m), v in s.items()))
