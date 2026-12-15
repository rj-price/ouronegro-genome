"""Run from annotation/centromeres/trf/. Fraction of each satellite family's TRF consensuses that carry a published FISH probe (Iwata-Otsubo et al. 2016), <=3 mismatches, either strand, rotations allowed."""
import sys
from collections import defaultdict
import pandas as pd

PROBES = {"CentPv1": "CACATGAAATTGTTTTTCAAAGATA", "CentPv2": "CAATAAATTCATGCAACTACCACAA", "khipu": "GACACAGTGACGAATGTCTGGTAAA"}
rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
cons, name = {}, None
for l in open("cons.fa"):
    if l.startswith(">"):
        name = l[1:].strip(); cons[name] = ""
    else:
        cons[name] += l.strip().upper()
fam = pd.read_csv("sat_families.tsv", sep="\t")
fam["name"] = fam.chrom + ":" + fam.start.astype(str) + "-" + fam.end.astype(str) + "|p" + fam.period.astype(str)
def best(seq, p):
    s = seq + seq[: len(p) - 1]
    m = len(p)
    out = m
    for q in (p, rc(p)):
        for i in range(len(s) - m + 1):
            d = sum(a != b for a, b in zip(s[i:i + m], q))
            if d < out:
                out = d
    return out
res = defaultdict(lambda: defaultdict(int))
n = defaultdict(int)
for f, nm in zip(fam.fam, fam.name):
    n[f] += 1
    for k, p in PROBES.items():
        if best(cons[nm], p) <= 3:
            res[f][k] += 1
for f in sorted(n, key=lambda x:int(x[1:])):
    if not any(res[f].values()): continue
    per = fam[fam.fam == f].period.median()
    print(f, "n =", n[f], "median period", per, {k: f"{res[f][k]}/{n[f]}" for k in PROBES})
