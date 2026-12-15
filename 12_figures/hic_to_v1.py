"""Transfer the YaHS-scaffold Hi-C contacts to OuroNegro_v1 chromosome coordinates and bin them for Fig. 2.

The contact map (sanger-tol/genomeassembly, cooler 0.10.4, asm_hap1.mcool) is on the pre-curation scaffolds.
Curation (assembly_trial/curation/curate.py) only renamed, reverse-complemented and, for scaffold_6, moved a
39 kb telomeric tail to the other end and dropped a 2,437 bp junction, so every 1 kb bin maps to a known v1
position. Bins are placed by their midpoint; bins in the dropped junction are discarded.
usage (env with h5py + numpy, e.g. earlgrey): python hic_to_v1.py asm_hap1.mcool BIN_BP out.npz
"""
import sys
import h5py
import numpy as np

mcool, binbp, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
RES = "1000"
# scaffold -> (v1 name, reverse-complemented); from v1/curation_log.tsv
CHROMS = {"scaffold_1": ("Chr08", False), "scaffold_2": ("Chr07", False), "scaffold_3": ("Chr11", True),
          "scaffold_4": ("Chr01", False), "scaffold_5": ("Chr03", True), "scaffold_6": ("Chr04", True),
          "scaffold_7": ("Chr02", False), "scaffold_8": ("Chr05", True), "scaffold_9": ("Chr10", True),
          "scaffold_10": ("Chr09", True), "scaffold_11": ("Chr06", False)}
V1LEN = {"Chr01": 56505044, "Chr02": 51053741, "Chr03": 54700452, "Chr04": 54307519, "Chr05": 46666606,
         "Chr06": 35465191, "Chr07": 60157200, "Chr08": 65533738, "Chr09": 40403429, "Chr10": 44741200,
         "Chr11": 58999024}
# scaffold_6 repair (curate.py): new = s[TAIL0:] + 100 N + s[:KEEP]; 0-based TAIL0, KEEP exclusive end
KEEP, TAIL0, GAP = 54_268_419, 54_270_856, 100

g = h5py.File(mcool, "r")[f"resolutions/{RES}"]
names = [n.decode() for n in g["chroms/name"][:]]
lens = g["chroms/length"][:]
bchrom = g["bins/chrom"][:]
bstart = g["bins/start"][:].astype(np.int64)
bend = g["bins/end"][:].astype(np.int64)
mid = (bstart + bend) // 2  # 0-based midpoint on the scaffold

order = sorted(V1LEN)  # Chr01..Chr11
offset = dict(zip(order, np.cumsum([0] + [V1LEN[c] for c in order[:-1]])))
v1pos = np.full(len(mid), -1, dtype=np.int64)  # genome-wide v1 coordinate, -1 = not on a chromosome
for i, n in enumerate(names):
    if n not in CHROMS:
        continue
    c, flip = CHROMS[n]
    sel = bchrom == i
    p = mid[sel]
    L = lens[i]
    if n == "scaffold_6":
        q = np.full(p.shape, -1, dtype=np.int64)
        tail = p >= TAIL0
        head = p < KEEP
        q[tail] = p[tail] - TAIL0
        q[head] = p[head] + (L - TAIL0) + GAP
        assert (L - TAIL0) + GAP + KEEP == V1LEN[c]
        p = q
        L = V1LEN[c]
    else:
        assert L == V1LEN[c], (n, L, V1LEN[c])
    ok = p >= 0
    p = np.where(flip, L - 1 - p, p)
    v1pos[np.flatnonzero(sel)[ok]] = offset[c] + p[ok]

total = sum(V1LEN.values())
nb = int(np.ceil(total / binbp))
M = np.zeros((nb, nb), dtype=np.float64)
b1, b2, cnt = g["pixels/bin1_id"], g["pixels/bin2_id"], g["pixels/count"]
step = 5_000_000
used = dropped = 0
for s in range(0, cnt.shape[0], step):
    i, j, k = b1[s:s + step], b2[s:s + step], cnt[s:s + step].astype(np.float64)
    pi, pj = v1pos[i], v1pos[j]
    ok = (pi >= 0) & (pj >= 0)
    used += k[ok].sum(); dropped += k[~ok].sum()
    x, y = pi[ok] // binbp, pj[ok] // binbp
    np.add.at(M, (x, y), k[ok])
    off = x != y
    np.add.at(M, (y[off], x[off]), k[ok][off])  # symmetric
np.savez_compressed(out, M=M, binbp=binbp, chroms=np.array(order), lengths=np.array([V1LEN[c] for c in order]))
print(f"contacts on chromosomes {used:,.0f}; other (unplaced scaffolds, dropped junction) {dropped:,.0f}", file=sys.stderr)
