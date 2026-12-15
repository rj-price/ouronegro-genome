#!/usr/bin/env python
"""How well do the four ab initio gene sets model the NLR-Annotator loci of OuroNegro v1?

Per locus and tool: the model with most CDS overlap with the locus is the tool's model. It is
classed none / split (>1 models touch the locus) / fused (the model also covers another locus)
/ partial (the model does not contain the locus) / contained. Exon agreement between tools is
judged on the CDS (intron chain, start, stop +-3 bp; bean_nlr compare()). As a truth proxy the
curated NLR proteins of six bean genomes are projected with miniprot; the top-scoring projection
is the proxy if it is >=95% identical, covers >=95% of the panel protein and has no frameshift or stop.

Outputs: loci.tsv (per locus), summary.tsv (per tool).
"""
import collections
import sys
from pathlib import Path

import pandas as pd
import pysam

sys.path.insert(0, "/home/jnprice/scratch/private/bean_nlr/scripts")
import curation_phaseA as pa  # noqa: E402

D = Path("/mnt/shared/scratch/jnprice/private/ouronegro/annotation")
TOOLS = ["Helixer", "Tiberius", "ANNEVO", "OrionGeno"]
MIN_ID, MIN_COV = 0.95, 0.95
NEAR = 0.95        # CDS-base Jaccard for near-identical models
MIN_TOUCH = 100     # bp of CDS inside the locus for a model to count as touching it


def gff(tool):
    return D / f"abinitio/{tool.lower()}/OuroNegro_{tool.lower()}.gff3"


def read_projections(path, plen):
    models = {m.id: m for m in pa.read_models(path, "projection")}
    meta = {}
    for line in open(path):
        p = line.split("\t")
        if len(p) < 9 or p[2] != "mRNA":
            continue
        tid = pa.attr(p[8], "ID")
        tgt = pa.attr(p[8], "Target").split(" ")
        meta[tid] = dict(target=tgt[0], score=int(p[5]), identity=float(pa.attr(p[8], "Identity")),
                         cov=(int(tgt[2]) - int(tgt[1]) + 1) / plen[tgt[0]],
                         frameshift=int(pa.attr(p[8], "Frameshift") or 0),
                         stopcodon=int(pa.attr(p[8], "StopCodon") or 0))
    good = [m for t, m in models.items() if meta[t]["identity"] >= MIN_ID and meta[t]["cov"] >= MIN_COV
            and meta[t]["frameshift"] == 0 and meta[t]["stopcodon"] == 0]
    return good, meta


def cds_in(m, s, e):
    return sum(pa.overlap(a, b, s, e) for a, b in m.cds)


def key(m):
    return (tuple(m.introns), m.five_prime, m.three_prime)


def jaccard(m1, m2):
    if m1.strand != m2.strand:
        return 0.0
    inter = pa.cds_overlap(m1, m2)
    n1, n2 = (sum(b - a + 1 for a, b in m.cds) for m in (m1, m2))
    return inter / (n1 + n2 - inter)


def verdict(ref, m):
    """identical (bean_nlr compare) / near_identical (>=95% of CDS bases shared) / differs."""
    if pa.compare(ref, m) == "identical":
        return "identical"
    return "near_identical" if jaccard(ref, m) >= NEAR else "differs"


def same(m1, m2):
    return verdict(m1, m2) != "differs"


def load():
    fa = pysam.FastaFile(str(D / "genome/OuroNegro_v1.fa"))
    loci = pa.read_nlr_annotator(D / "nlr_annotator/OuroNegro_v1_NLR.gff")
    idx = {t: pa.Index(pa.read_models(gff(t), t)) for t in TOOLS}
    plen = {r.name: len(r.sequence) for r in pysam.FastxFile(str(D / "nlr_eval/panel_curated6.faa"))}
    proj, pmeta = read_projections(D / "nlr_eval/projections.gff", plen)
    return fa, loci, idx, pa.Index(proj), pmeta


def evaluate(fa, loci, idx, pidx, pmeta):
    seqlens = dict(zip(fa.references, fa.lengths))
    lidx = collections.defaultdict(list)
    for L in loci:
        lidx[(L["seqid"], L["strand"])].append(L)
    rows = []
    for L in loci:
        s, e, st = L["start"], L["end"], L["strand"]
        r = dict(locus=L["locus"], seqid=L["seqid"], start=s, end=e, strand=st, nlr_class=L["nlr_class"])
        projs = sorted([m for m in pidx.overlapping(L["seqid"], s, e, st) if cds_in(m, s, e) >= MIN_TOUCH],
                       key=lambda m: -pmeta[m.id]["score"])
        best_proj = projs[0] if projs else None
        r["projection"] = pmeta[best_proj.id]["target"] if best_proj else ""
        r["projection_id"] = round(pmeta[best_proj.id]["identity"], 4) if best_proj else None
        chosen = {}
        for t in TOOLS:
            touch = [m for m in idx[t].overlapping(L["seqid"], s, e) if cds_in(m, s, e) >= MIN_TOUCH]
            if not touch:
                r[t] = "none"
                continue
            m = max(touch, key=lambda m: cds_in(m, s, e))
            chosen[t] = m
            others = [o for o in lidx[(L["seqid"], m.strand)] if o is not L and cds_in(m, o["start"], o["end"]) >= MIN_TOUCH]
            r[t] = ("split" if len(touch) > 1 else "fused" if others else
                    "contained" if m.start <= s and m.end >= e else "partial")
            orf = pa.orf_checks(fa, m, seqlens[L["seqid"]])
            r[f"{t}_model"] = m.id
            r[f"{t}_strand_ok"] = m.strand == st
            r[f"{t}_clean_orf"] = orf["has_start"] and orf["has_stop"] and orf["internal_stops"] == 0 and orf["frame_ok"]
            r[f"{t}_vs_projection"] = verdict(best_proj, m) if best_proj else ""
        # largest group of tools with identical CDS
        groups = collections.Counter(key(m) for m in chosen.values())
        r["n_tools_modelled"] = len(chosen)
        r["max_tools_identical"] = max(groups.values()) if groups else 0
        r["max_tools_agree"] = max((sum(same(m, o) for o in chosen.values()) for m in chosen.values()), default=0)
        r["n_tools_match_projection"] = sum(same(best_proj, m) for m in chosen.values()) if best_proj else None
        rows.append(r)
    return pd.DataFrame(rows)


def summarise(df):
    out = []
    hasp = df["projection"].ne("")
    for t in TOOLS:
        c = df[t].value_counts()
        out.append(dict(tool=t, **{k: int(c.get(k, 0)) for k in ["contained", "partial", "fused", "split", "none"]},
                        clean_orf=int(df[f"{t}_clean_orf"].eq(True).sum()),
                        loci_with_projection=int(hasp.sum()),
                        identical_to_projection=int(df.loc[hasp, f"{t}_vs_projection"].eq("identical").sum()),
                        near_or_identical_to_projection=int(df.loc[hasp, f"{t}_vs_projection"].isin(["identical", "near_identical"]).sum())))
    return pd.DataFrame(out)


def main():
    df = evaluate(*load())
    df.to_csv(D / "nlr_eval/loci.tsv", sep="\t", index=False)
    sm = summarise(df)
    sm.to_csv(D / "nlr_eval/summary.tsv", sep="\t", index=False)
    print(sm.to_string(index=False))
    print("\nmax tools with identical CDS:", df["max_tools_identical"].value_counts().sort_index().to_dict())
    print("max tools agreeing (identical or near):", df["max_tools_agree"].value_counts().sort_index().to_dict())
    p = df[df["projection"].ne("")]
    print("loci with a good projection:", len(p), "; tools matching it:",
          p["n_tools_match_projection"].value_counts().sort_index().to_dict())
    print("all four identical AND match projection:", int(((p["max_tools_identical"] == 4) & (p["n_tools_match_projection"] == 4)).sum()))
    print("all four identical, no projection / not matching:",
          int(((df["max_tools_identical"] == 4) & ~(df["n_tools_match_projection"] == 4)).sum()))


if __name__ == "__main__":
    main()
