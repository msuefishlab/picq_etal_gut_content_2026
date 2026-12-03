#!/usr/bin/env python3
"""Fill blank EOD_FILE cells in the fish metadata by matching sampleid numbers to
.mat filenames in input_data/2019_EODs/.

Matching rule: sampleid MSU-<N> matches the file whose trailing specimen number equals
int(N) (leading zeros collapsed, so MSU-004 -> PKING_004.mat, MSU-100 -> PKING_0100.mat).
Duplicate-recording files (*-2.mat / *_2.mat) are excluded from the unique map; the two
known duplicate specimens are hardcoded to their 2-suffixed file.

Run from anywhere; paths are resolved relative to the repository root (two levels above this file).
Writes fish_id_metadata.eods.added.tsv next to the input, in input_data/metadata/.
"""
import os
import re
import csv

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
META = os.path.join(ROOT, "input_data", "metadata")
# Not public: raw EOD recordings (input_data/2019_EODs/); available from the authors on request.
EOD_DIR = os.path.join(ROOT, "input_data", "2019_EODs")
IN_TSV = os.path.join(META, "fish_id_metadata.tsv")
OUT_TSV = os.path.join(META, "fish_id_metadata.eods.added.tsv")

EOD_COL = "EOD_FILE"
DUP_MARKER = re.compile(r"[-_]2\.mat$")

# Specimens with two recordings -> use the 2-suffixed file.
DUP_OVERRIDE = {256: "IMARC_256-2.mat", 235: "PNGOU_235_2.mat"}


def file_number(fname):
    """Trailing specimen number of a .mat filename, or None."""
    stem = fname[:-4]  # drop .mat
    if stem.isdigit():
        return int(stem)
    m = re.search(r"_(\d+)", stem)
    return int(m.group(1)) if m else None


def build_num_map():
    nummap = {}
    for f in os.listdir(EOD_DIR):
        if not f.endswith(".mat"):
            continue
        if DUP_MARKER.search(f):
            continue  # duplicate recordings handled via DUP_OVERRIDE
        n = file_number(f)
        if n is None:
            continue
        if n in nummap:
            raise SystemExit(f"Non-unique number {n}: {nummap[n]} vs {f}")
        nummap[n] = f
    return nummap


def main():
    nummap = build_num_map()

    with open(IN_TSV, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, qtypes = rows[0], rows[1]
    eod_idx = header.index(EOD_COL)

    filled, stayblank, changed = [], [], []
    for row in rows[2:]:
        while len(row) <= eod_idx:  # guard ragged rows
            row.append("")
        sid = row[0]
        n = int(re.match(r"MSU-(\d+)", sid).group(1))
        cur = row[eod_idx]
        new = DUP_OVERRIDE.get(n, nummap.get(n, ""))
        if n in DUP_OVERRIDE and new and cur != new:
            row[eod_idx] = new
            changed.append((sid, cur, new))
        elif not cur and new:
            row[eod_idx] = new
            filled.append((sid, new))
        elif not cur and not new:
            stayblank.append(sid)

    with open(OUT_TSV, "w", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows(rows)

    # Integrity: every non-empty EOD_FILE must name a real file.
    present = set(os.listdir(EOD_DIR))
    for row in rows[2:]:
        v = row[eod_idx]
        if v and v not in present:
            raise SystemExit(f"Referenced file missing on disk: {v} ({row[0]})")

    print(f"Wrote {OUT_TSV}")
    print(f"Blank cells filled : {len(filled)}")
    print(f"Duplicate overrides: {len(changed)} -> {changed}")
    print(f"Left blank (no file): {len(stayblank)} -> {stayblank}")


if __name__ == "__main__":
    main()
