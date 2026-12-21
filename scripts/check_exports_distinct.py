"""Check that a set of export folders really are different datasets.

    python scripts/check_exports_distinct.py data/iat2_panel/* [--expect SURVEY_LOG]

Two exports with the same cell barcodes are the same cells, whatever the
folders are called. That happened: a decompression cache keyed on the file
name gave twelve objects all named `sc.Rds` the first object's cells, and
every per-export integrity check passed. This looks across exports, which is
the only place that failure is visible.

With --expect, each export that carries a `source.json` is also compared with
what `survey_seurat.py` printed for the same .Rds path: the cell count must
match. The survey streams the object directly and never used the cache, so it
is an independent reading.

Exits 1 on any duplicate or mismatch.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path


def fingerprint(d: Path) -> dict:
    raw = (d / "barcodes.tsv").read_bytes()
    out = {"name": d.name, "n_cells": raw.count(b"\n"),
           "sha": hashlib.sha1(raw).hexdigest()[:12], "rds": None, "pops": ""}
    if (d / "source.json").exists():
        out["rds"] = json.loads((d / "source.json").read_text())["rds"]
    meta = d / "metadata.csv"
    if meta.exists():
        import pandas as pd
        m = pd.read_csv(meta, usecols=lambda c: c == "population")
        if "population" in m.columns:
            vc = m["population"].value_counts()
            out["pops"] = ", ".join(f"{k}={v:,}" for k, v in vc.head(4).items())
            if len(vc) > 4:
                out["pops"] += f", ... ({len(vc)} in all)"
    return out


def survey_counts(log: Path) -> dict[str, int]:
    """{rds path: n cells} from a survey_seurat.py log."""
    out, path = {}, None
    for line in log.read_text().splitlines():
        s = line.strip()
        if s.startswith("/") and s.lower().endswith(".rds"):
            path = s
        m = re.match(r"cells\s+([\d,]+)\s+genes", s)
        if m and path:
            out[path] = int(m.group(1).replace(",", ""))
            path = None
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("exports", nargs="+")
    ap.add_argument("--expect", default=None, help="a survey_seurat.py log to compare against")
    args = ap.parse_args()

    dirs = [Path(e) for e in args.exports if (Path(e) / "barcodes.tsv").exists()]
    skipped = [e for e in args.exports if Path(e) not in dirs]
    if skipped:
        print("not export folders, skipped:", ", ".join(skipped))
    if not dirs:
        raise SystemExit("no export folders given")
    fps = [fingerprint(d) for d in dirs]
    w = max(len(f["name"]) for f in fps)
    for f in fps:
        print(f"  {f['name']:<{w}}  {f['n_cells']:>8,} cells  {f['sha']}  {f['pops']}")

    bad = 0
    by_sha: dict[str, list[str]] = {}
    for f in fps:
        by_sha.setdefault(f["sha"], []).append(f["name"])
    for names in by_sha.values():
        if len(names) > 1:
            bad += 1
            print(f"\n!! SAME CELLS under {len(names)} names: {', '.join(names)}")

    if args.expect:
        want = survey_counts(Path(args.expect))
        matched = 0
        print()
        for f in fps:
            if f["rds"] is None:
                print(f"  {f['name']:<{w}}  no source.json - cannot be compared with the survey")
            elif f["rds"] not in want:
                print(f"  {f['name']:<{w}}  not in the survey log")
            elif want[f["rds"]] != f["n_cells"]:
                bad += 1
                print(f"!! {f['name']:<{w}}  export has {f['n_cells']:,} cells, "
                      f"survey read {want[f['rds']]:,} from the same file")
            else:
                matched += 1
                print(f"  {f['name']:<{w}}  matches the survey ({f['n_cells']:,} cells)")

    if bad:
        print(f"\n{bad} problem(s). Do not score these exports.")
        return 1
    print(f"\n{len(fps)} exports, all different"
          + (f"; {matched} of {len(fps)} checked against the survey" if args.expect else "") + ".")
    return 0


if __name__ == "__main__":
    sys.exit(main())
