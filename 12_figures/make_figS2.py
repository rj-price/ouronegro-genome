#!/usr/bin/env python3
"""Supplementary Figure S2: the GenomeScope2 linear plots of the haploid (p = 1) and
diploid (p = 2) models side by side, as panels a and b.

The two panels are the plots GenomeScope wrote; this script only trims their white
margins and places them side by side with panel letters.

usage: python3 make_figS2.py [out.png]
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np

P = Path(__file__).resolve().parents[2]
PANELS = [
    ("a", P / "qc_combined_full/genomescope2_p1/OuroNegro_linear_plot.png"),
    ("b", P / "qc_combined_full/genomescope2_p2/OuroNegro_linear_plot.png"),
]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "out/FigS2_genomescope_p1_p2.png"
DPI = 300
PAD = 12  # pixels of white kept around the trimmed plot


def trim(img, pad=PAD):
    """Crop the white border off a GenomeScope PNG."""
    grey = img[:, :, :3].mean(axis=2) if img.ndim == 3 else img
    ink = grey < 0.99
    rows = np.flatnonzero(ink.any(axis=1))
    cols = np.flatnonzero(ink.any(axis=0))
    r0, r1 = max(rows[0] - pad, 0), min(rows[-1] + pad + 1, img.shape[0])
    c0, c1 = max(cols[0] - pad, 0), min(cols[-1] + pad + 1, img.shape[1])
    return img[r0:r1, c0:c1]


def main():
    panels = [(letter, trim(mpimg.imread(path))) for letter, path in PANELS]
    heights = [p.shape[0] / p.shape[1] for _, p in panels]  # aspect of each panel
    fig_w = 6.5
    panel_w = (fig_w - 0.1) / 2
    fig_h = panel_w * max(heights) + 0.18
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=DPI)
    for i, (letter, img) in enumerate(panels):
        ax = fig.add_axes([i * (panel_w + 0.1) / fig_w, 0, panel_w / fig_w,
                           panel_w * heights[i] / fig_h])
        ax.imshow(img)
        ax.set_axis_off()
        fig.text(i * (panel_w + 0.1) / fig_w + 0.005, 1 - 0.02, letter,
                 fontsize=12, fontweight="bold", va="top", ha="left", color="#191919")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=DPI, facecolor="white")
    print(f"wrote {OUT} ({fig_w:.2f} x {fig_h:.2f} in at {DPI} dpi)")


if __name__ == "__main__":
    main()
