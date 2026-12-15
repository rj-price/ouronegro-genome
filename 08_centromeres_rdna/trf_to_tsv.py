"""Convert Tandem Repeats Finder -ngs output to a table, and write the consensus sequences of long satellite arrays.

Reconstructed on 15 Dec 2026: the original step was run interactively and not saved. This script reproduces
trf.tsv, cons.fa and cons2.fa byte for byte from OuroNegro_v1.trf.dat.

usage: python trf_to_tsv.py OuroNegro_v1.trf.dat trf.tsv cons.fa cons2.fa
trf.tsv columns (no header): sequence, start (0-based), end, period, copy number, consensus length,
percent matches, consensus sequence.
cons.fa: consensus of every array >= 5 kb long with a period >= 90 bp, named <seq>:<start>-<end>|p<consensus length>.
cons2.fa: the same consensus written twice in a row, so that BLAST hits can span any rotation of the repeat unit.
"""
import sys

dat, tsv, cons, cons2 = sys.argv[1:5]
MIN_LEN, MIN_PERIOD = 5000, 90
with open(dat) as f, open(tsv, "w") as t, open(cons, "w") as c, open(cons2, "w") as c2:
    seq = None
    for line in f:
        if line.startswith("@"):
            seq = line[1:].split()[0]
            continue
        p = line.split()
        if len(p) < 15:
            continue
        start, end, period, copies, cons_len, pmatch, unit = int(p[0]) - 1, int(p[1]), int(p[2]), p[3], p[4], p[5], p[13]
        t.write(f"{seq}\t{start}\t{end}\t{period}\t{copies}\t{cons_len}\t{pmatch}\t{unit}\n")
        if end - start >= MIN_LEN and period >= MIN_PERIOD:
            name = f"{seq}:{start}-{end}|p{cons_len}"
            c.write(f">{name}\n{unit}\n")
            c2.write(f">{name}\n{unit}{unit}\n")
