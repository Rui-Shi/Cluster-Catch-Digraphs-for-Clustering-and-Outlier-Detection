"""31h_compare_pngs.py -- numeric comparison of two folders of same-named PNGs (new vs current figures).

Usage: python -B -I 31h_compare_pngs.py --new <folder> --current <folder> [--diff-out <folder>] name1.png name2.png ...
For each name: pixel size of both, share of pixels that differ at all, share that differ by more than 32 grey levels,
mean absolute difference (0-255), and bounding box of the differing region (> 32).  Optionally writes a diff image
(white = same, dark = differing) to --diff-out.
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new", required=True)
    ap.add_argument("--current", required=True)
    ap.add_argument("--diff-out", default=None)
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    for name in a.names:
        x = Image.open(Path(a.new) / name).convert("L")
        y = Image.open(Path(a.current) / name).convert("L")
        print("%s: new %s, current %s" % (name, x.size, y.size))
        if x.size != y.size:
            print("   sizes differ; no pixel comparison")
            continue
        ax, ay = np.asarray(x, dtype=np.int16), np.asarray(y, dtype=np.int16)
        d = np.abs(ax - ay)
        big = d > 32
        bb = "none"
        if big.any():
            rows, cols = np.where(big)
            bb = "x %d-%d, y %d-%d" % (cols.min(), cols.max(), rows.min(), rows.max())
        print("   pixels differing at all: %.3f%%, by more than 32 grey levels: %.3f%%, mean abs difference %.3f, region of large differences: %s"
              % (100 * (d > 0).mean(), 100 * big.mean(), d.mean(), bb))
        if a.diff_out:
            Path(a.diff_out).mkdir(parents=True, exist_ok=True)
            Image.fromarray((255 - np.clip(d * 4, 0, 255)).astype(np.uint8)).save(Path(a.diff_out) / ("diff_" + name))


if __name__ == "__main__":
    main()
