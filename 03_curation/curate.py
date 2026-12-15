"""Curate the OuroNegro hifiasm/YaHS assembly -> v1.

usage: curate.py <asm.fa> <organelle_screen.tsv> <outdir>
- Removes organelle contigs (mito_screen MITO calls, plus scaffold_13: 735 kb, two mitogenome copies).
- Chr04: scaffold_6 ends in a telomere-telomere fusion (TTTAGGG, ~2.5 kb degenerate G-rich, CCCTAAA) followed by
  41.6 kb that is collinear with Rattler Chr04 beyond scaffold_6 position 1. Move that tail to the start (100 N gap)
  and drop the junction junk, giving telomeres at both ends.
- Names chromosome scaffolds Chr01-Chr11 in G19833/Rattler orientation; unplaced keep their YaHS names.
"""
import re, sys
from pathlib import Path

CHROMS = {  # YaHS scaffold -> (name, reverse-complement?)
    "scaffold_1": ("Chr08", False), "scaffold_2": ("Chr07", False), "scaffold_3": ("Chr11", True),
    "scaffold_4": ("Chr01", False), "scaffold_5": ("Chr03", True), "scaffold_6": ("Chr04", True),
    "scaffold_7": ("Chr02", False), "scaffold_8": ("Chr05", True), "scaffold_9": ("Chr10", True),
    "scaffold_10": ("Chr09", True), "scaffold_11": ("Chr06", False),
}
EXTRA_ORGANELLE = {"scaffold_13"}
GAP = "N" * 100
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(p):
    seqs, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf)
    return seqs


def write_fasta(p, recs):
    with open(p, "w") as f:
        for n, s in recs:
            f.write(f">{n}\n")
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + "\n")


def fix_scaffold_6(s, log):
    # junction window found by inspection (telomere arrays at 54.266-54.274 Mb, no scaffold gap)
    w0 = 54_266_000
    win = s[w0:54_276_000]
    keep_end = w0 + max(m.end() for m in re.finditer("TTTAGGG", win[:2_500]))   # last clean forward repeat
    tail_start = w0 + 4_000 + re.search("CCCTAAA", win[4_000:]).start()           # first reverse repeat after the junk
    assert 54_268_000 < keep_end < 54_268_500 and 54_270_700 < tail_start < 54_271_000, (keep_end, tail_start)
    log.append(f"scaffold_6\tmove tail {tail_start + 1}-{len(s)} ({len(s) - tail_start} bp) to start with 100 N gap; "
               f"drop junction {keep_end + 1}-{tail_start} ({tail_start - keep_end} bp)")
    return s[tail_start:] + GAP + s[:keep_end]


def main():
    asm, screen, out = read_fasta(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    org = {l.split("\t")[1] for l in open(screen) if l.split("\t")[6] == "MITO"} | EXTRA_ORGANELLE
    log = []
    chroms, unplaced, organelle = [], [], []
    for n, s in asm.items():
        if n in CHROMS:
            name, flip = CHROMS[n]
            if n == "scaffold_6":
                s = fix_scaffold_6(s, log)
            chroms.append((name, rc(s) if flip else s))
            log.append(f"{n}\trenamed {name}{' (reverse-complemented)' if flip else ''}")
        elif n in org:
            organelle.append((n, s))
        else:
            unplaced.append((n, s))
    chroms.sort()
    log.append(f"organelle\tremoved {len(organelle)} contigs ({sum(len(s) for _, s in organelle)} bp)")
    write_fasta(out / "OuroNegro_v1.fa", chroms + unplaced)
    write_fasta(out / "OuroNegro_v1_organelle_contigs.fa", organelle)
    (out / "curation_log.tsv").write_text("\n".join(log) + "\n")
    print("\n".join(log))
    print(f"chromosomes {sum(len(s) for _, s in chroms)} bp; unplaced {len(unplaced)} ({sum(len(s) for _, s in unplaced)} bp)")


if __name__ == "__main__":
    main()
