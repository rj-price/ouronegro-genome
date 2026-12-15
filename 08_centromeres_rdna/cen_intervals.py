"""Candidate centromere per chromosome: largest cluster of CentPv1-like (F1) or CentPv2-like (F4) arrays, merged within 500 kb; gaps inside."""
import re
import pandas as pd
df = pd.read_csv("trf/sat_families.tsv", sep="\t")
df = df[df.chrom.str.startswith("Chr") & df.fam.isin(["F1", "F4"])].sort_values(["chrom", "start"])
gaps = []
seq, name = [], None
for line in open("../genome/OuroNegro_v1.fa"):
    if line.startswith(">"):
        if name and name.startswith("Chr"):
            gaps += [(name, m.start(), m.end()) for m in re.finditer("N+", "".join(seq))]
        name, seq = line[1:].split()[0], []
    else:
        seq.append(line.strip())
gaps = pd.DataFrame(gaps, columns=["chrom", "start", "end"])
rows = []
for c, d in df.groupby("chrom"):
    clus, cur = [], None
    for s, e, f in zip(d.start, d.end, d.fam):
        if cur and s - cur[1] <= 500_000:
            cur[2] += max(0, e - max(s, cur[1])); cur[1] = max(cur[1], e); cur[3].add(f)
        else:
            cur = [s, e, e - s, {f}]; clus.append(cur)
    s, e, bp, fams = max(clus, key=lambda x: x[2])
    g = gaps[(gaps.chrom == c) & (gaps.end > s - 100_000) & (gaps.start < e + 100_000)]
    rows.append((c, "CentPv1" if "F1" in fams else "CentPv2", s, e, round((e - s) / 1e6, 2), round(bp / 1e6, 2), len(g)))
out = pd.DataFrame(rows, columns=["chrom", "satellite", "start", "end", "span_Mb", "array_Mb", "gaps_within_100kb"])
out.to_csv("centromere_candidates.tsv", sep="\t", index=False)
print(out.to_string(index=False))
print("all gaps on Chr:", len(gaps))
