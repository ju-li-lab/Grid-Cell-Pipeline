#!/usr/bin/env python3
"""Mark every grid event for GridCAT's quarter split (event usage code 9).

    python3 tools/add_quarter_split.py IN_DIR OUT_DIR

Copies every *EventData.txt under IN_DIR to the same place under OUT_DIR and
adds two columns to each grid event (a row with a heading): use in GLM1, use in
GLM2. Each run's grid events are cut into four quarters by onset; quarters 1
and 3 estimate the grid orientation (GLM1), quarters 2 and 4 test it (GLM2).
Rows without a heading are copied unchanged, as GridCAT requires.

WHY
---
Halves compares the start of a run with its end. Odd/even puts training and
test events ~8 s apart, where their HRFs overlap and push the contrast up
(+0.30 SD at 1-fold, +0.10 SD at 6-fold under pure noise). Quarters alternate
in blocks of ~2.5 min: no overlap bias, and an orientation that drifts slowly
within a run is still mostly shared by the two sets.

IN_DIR is left alone: tools/head_direction/hd_glm.m and R/paths.R read event
tables as four columns and would break on six.
"""

import argparse
import pathlib
import sys


def quarter_flags(onsets):
    """GLM1 flags (1 = quarter 1 or 3 by onset order) for a run's grid events."""
    n = len(onsets)
    rank = {i: r for r, i in enumerate(sorted(range(n), key=onsets.__getitem__))}
    return [int(min(4 * rank[i] // n, 3) in (0, 2)) for i in range(n)]


def add_quarter_split(src, dst):
    """Write src to dst with GLM1/GLM2 columns on its grid events."""
    with open(src, newline="") as fh:
        lines = fh.readlines()
    rows = [line.rstrip("\r\n").split(",") for line in lines]
    grid = [i for i, p in enumerate(rows) if len(p) > 3 and p[3].strip()]
    use1 = quarter_flags([float(rows[i][1]) for i in grid])
    for i, u in zip(grid, use1):
        end = lines[i][len(lines[i].rstrip("\r\n")):]
        lines[i] = ",".join(rows[i][:4] + [str(u), str(1 - u)]) + end
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w", newline="") as fh:
        fh.writelines(lines)
    return len(grid), sum(use1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("in_dir", type=pathlib.Path)
    ap.add_argument("out_dir", type=pathlib.Path)
    a = ap.parse_args()
    if a.out_dir.resolve() == a.in_dir.resolve():
        sys.exit("OUT_DIR must be a different folder; IN_DIR stays as it is.")
    files = [f for f in sorted(a.in_dir.rglob("*EventData*.txt")) if not f.name.startswith("._")]
    for f in files:
        n, n1 = add_quarter_split(f, a.out_dir / f.relative_to(a.in_dir))
        print(f"{f.name}: {n} grid events, GLM1 {n1} (Q1+Q3), GLM2 {n - n1} (Q2+Q4)")
    print(f"{len(files)} tables written to {a.out_dir}")


if __name__ == "__main__":
    main()
