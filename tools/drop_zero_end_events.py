#!/usr/bin/env python3
"""Drop the zero-length events at the end of GridCAT event tables.

    python3 tools/drop_zero_end_events.py "/Volumes/train_juli/Event Data"

Takes EventData files, or folders that are searched (including subfolders) for
*EventData*.txt, and rewrites each file in place without those rows. Every
dropped row is printed, so the output is the record of what was removed.
Running it a second time changes nothing.

WHY
---
The task stops itself 600 s after the first scanner trigger. When that moment
falls in a rotation or in the pause after it, the log still closes the next
translate, with a duration of 0 s and, most of the time, a heading the camera
never faced. GridCAT counts that row as a grid event. In the files as of
26 Nov 2026 this affects 79 of 403 runs. One of them (CIPHER sub-a08c11 ses-01
task-3) also has a rotate of 0 s that never started.

Only zero-length rows after the last translate that actually moved are dropped:
those are the events the timer cut off. The rotation and pause before them
stay, because the participant did see them.
"""

import argparse
import pathlib


def event_files(paths):
    for p in map(pathlib.Path, paths):
        found = sorted(p.rglob("*EventData*.txt")) if p.is_dir() else [p]
        for f in found:
            if not f.name.startswith("._"):  # macOS resource forks, not data
                yield f


def drop_zero_end_events(path):
    """Rewrite one event table without its zero-length end events.

    Rows are type,onset,duration[,heading]; a row with a heading is a grid
    event. Returns the dropped rows as text.
    """
    with open(path, newline="") as fh:
        lines = fh.readlines()
    rows = [line.split(",") for line in lines]

    def duration(p):
        return float(p[2]) if len(p) >= 3 else None

    moved = [i for i, p in enumerate(rows) if len(p) > 3 and p[3].strip() and duration(p) > 0]
    last_move = moved[-1] if moved else -1
    drop = {i for i, p in enumerate(rows) if i > last_move and duration(p) == 0}

    if drop:
        with open(path, "w", newline="") as fh:
            fh.writelines(line for i, line in enumerate(lines) if i not in drop)
    return [lines[i].rstrip("\r\n") for i in sorted(drop)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("paths", nargs="+", help="EventData files, or folders to search")
    args = ap.parse_args()

    n_files = n_changed = n_rows = 0
    for f in event_files(args.paths):
        n_files += 1
        try:
            dropped = drop_zero_end_events(f)
        except ValueError as err:
            print(f"skipped {f}: {err}")
            continue
        if dropped:
            n_changed += 1
            n_rows += len(dropped)
            print(f)
            for row in dropped:
                print("    dropped", row)
    print(f"{n_rows} rows dropped from {n_changed} of {n_files} files")


if __name__ == "__main__":
    main()
