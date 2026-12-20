#!/usr/bin/env python3
"""Refuse to run when the code about to run is not the code that is in git.

Why this exists. On 17-19 Dec 2026 five fidelity jobs produced output that
looked clean and was wrong: `run_fidelity_iat1.qsub` and
`run_fidelity_ilm.qsub` had been edited in the working tree with hardcoded
TAG / LINEAGE / H5AD values, so every parameter passed with `-v` or exported
into the environment was silently ignored. Only OUTDIR, which had not been
hardcoded, changed -- so each run wrote a new folder full of the previous
run's analysis. The logs looked normal. `git checkout --` on the two scripts
fixed it.

The same shape is still reachable any time a tracked script is edited for a
one-off and not reverted, which is a normal thing to do. So the check is not
"did you remember" but "the job refuses".

UNTRACKED files are deliberately ignored. New scratch analyses are a normal
state of this repo and have never caused this failure; a tracked file that
differs from its committed version is the thing that has.

Usage, from a qsub, after the resolved-parameters block:

    python scripts/check_clean_tree.py "$0" analysis src

Override for a deliberate test of uncommitted code:

    ALLOW_DIRTY=1 qsub ...        (or --allow-dirty)

The override is printed loudly and recorded in the log, so a result produced
from uncommitted code says so on its face.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys


def dirty_tracked(porcelain: str) -> list[str]:
    """Lines of `git status --porcelain` that are tracked-and-changed.

    Porcelain v1 gives a two-character status then a space then the path.
    `??` is untracked and `!!` is ignored; everything else is a tracked file
    that differs from HEAD or the index, which is what this guard is about.
    """
    out = []
    for line in porcelain.splitlines():
        if not line.strip():
            continue
        if line[:2] in ("??", "!!"):
            continue
        out.append(line)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*", default=["."],
                    help="paths to check; default the whole tree")
    ap.add_argument("--allow-dirty", action="store_true",
                    help="run anyway, and say so in the log")
    args = ap.parse_args()
    allow = args.allow_dirty or os.environ.get("ALLOW_DIRTY", "") not in ("", "0")

    try:
        subprocess.run(["git", "rev-parse", "--is-inside-work-tree"],
                       check=True, capture_output=True)
    except (subprocess.CalledProcessError, FileNotFoundError):
        print("  check_clean_tree: not a git checkout, nothing to check")
        return 0

    sha = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                         capture_output=True, text=True).stdout.strip()
    res = subprocess.run(["git", "status", "--porcelain", "--"] + args.paths,
                         capture_output=True, text=True)
    dirty = dirty_tracked(res.stdout)

    if not dirty:
        print(f"  check_clean_tree: clean at {sha} for {' '.join(args.paths)}")
        return 0

    print(f"\n  check_clean_tree: {len(dirty)} tracked file(s) differ from {sha}:\n")
    for line in dirty:
        print(f"    {line}")
    diffstat = subprocess.run(["git", "diff", "--stat", "--"] + args.paths,
                              capture_output=True, text=True).stdout
    if diffstat.strip():
        print("\n" + "\n".join("    " + l for l in diffstat.splitlines()))

    if allow:
        print("\n  ALLOW_DIRTY is set. Running against UNCOMMITTED code. Any "
              "result from this job must say so.\n")
        return 0

    print("\n  Refusing to run. A tracked script that differs from git has "
          "already produced five wrong-but-plausible results in this project: "
          "hardcoded values override everything passed in, and only the "
          "output path changes.\n"
          "  Either commit the change, or revert it:\n"
          f"      git checkout -- {' '.join(args.paths)}\n"
          "  or, if the uncommitted code is the point, rerun with ALLOW_DIRTY=1.\n")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
