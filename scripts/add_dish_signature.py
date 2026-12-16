"""Put a response measured in a dish into a signature library, as one more column.

    python scripts/add_dish_signature.py \\
        --library data/signatures/speed2/speed2_signatures.tsv \\
        --centroids results/private/centroids_inhouse/centroids_orig_ident.csv.gz \\
        --origin "iAT2s CK+DCI" --group "iAT1s L+DCI" --name YAP_iAT2 --replace Hippo \\
        --out results/private/yap_in_iat2/library_yap_iat2.tsv

The column is the group's centroid minus the origin's, over every gene the
centroids carry; genes the library has and the centroids do not get 0, and
vice versa. `--remove-group G` additionally takes out the component shared
with G's own movement (a sensitivity variant, see below). The output is derived
from whatever data the centroids came from: write it where that data lives.

WHY THIS EXISTS, AND THE TEST, fixed before any direction was scored (11 Dec 2026)
---------------------------------------------------------------------------------
SPEED2's YAP signature came out NEGATIVE for the atlas AT2 -> AT1 axis and
first for proliferating cells (results/signature_speed2_habermann). It was
measured by knocking YAP down in dividing cancer lines. The question now is
whether the same signal, measured in iAT2 themselves, behaves differently.

Two iAT2 YAP responses exist. Only one is in hand today:

  in-house     iAT1s L+DCI minus iAT2s CK+DCI. LATS-IN-1 added AND CHIR and
               KGF withdrawn, so it is YAP activation plus growth-factor
               withdrawal (Burgess et al. 2024 show both push toward AT1).
  public       GSE221342: YAP5SA versus WT YAP lentivirus in iAT2, same
               medium, day 7 (Burgess et al. 2024, Figure 3). YAP alone. Not
               reachable from here; scripts/fetch_geo.sh fetches it on SCC.

What is circular and what is not. Testing a dish-measured YAP response against
the Habermann atlas axes is NOT circular: different cells, different lab,
different patients. It is, however, close to analysis/13 run again -- the
in-house movement was already shown to point at AT1 (cosine 0.44) -- and the
biology it would "find" is Burgess et al.'s own result. What it adds is the
comparison: the same signal measured in two kinds of cell, against the same
atlas axis, in the same 16-signal library. Testing it against the dish
movements IS circular (a movement against itself) and is not done. Testing it
against the missing direction is meaningless by construction, because that
direction is defined as the part of the AT1 axis the movement does not
contain; it is reported only to show that.

Rules, `--top 1` in analysis/24 with the SPEED2 Hippo column replaced:

  T1  YAP_iAT2 is first of 16 for AT2 -> AT1, positive, in every donor fold.
      EXPECTED TO PASS; a weak test, stated as such.
  T2  YAP_iAT2's joint score is higher for AT2 -> AT1 than for
      AT2 -> KRT5-/KRT17+ in every fold. (Specificity: YAP1 regulon scored
      for both in the CollecTRI run.)
  T3  YAP_iAT2 is NEGATIVE for AT2 -> Proliferating, where SPEED2's cancer
      YAP signature was first at +0.15. That axis has 3 donors and cannot be
      jackknifed: a sign, read as suggestive.
  T4  Sensitivity, --remove-group "iAT2s TGFB+DCI": the TGF-beta arm also
      withdrew CHIR and KGF, so removing its direction removes much of the
      withdrawal -- and also any YAP/TAZ activity TGF-beta itself causes. T1
      and T2 are re-checked; a pass here is not required, only reported.

The public signature, when it arrives, takes the same four tests unchanged.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--library", required=True, help="genes x signals TSV, e.g. SPEED2")
    ap.add_argument("--centroids", required=True, help="genes x groups CSV(.gz), log-normalised means")
    ap.add_argument("--origin", required=True)
    ap.add_argument("--group", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--replace", default=None, help="drop this library column")
    ap.add_argument("--remove-group", default=None,
                    help="project out the direction of THIS group's movement from the new column")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    L = pd.read_csv(args.library, sep="\t", index_col=0)
    C = pd.read_csv(args.centroids, index_col=0)
    for g in (args.origin, args.group, args.remove_group):
        if g and g not in C.columns:
            raise SystemExit(f"{g!r} not among the centroid groups {list(C.columns)}")
    if args.replace:
        if args.replace not in L.columns:
            raise SystemExit(f"--replace {args.replace!r}: not a library column ({list(L.columns)})")
        L = L.drop(columns=args.replace)
    v = (C[args.group] - C[args.origin]).astype(float)
    if args.remove_group:
        w = (C[args.remove_group] - C[args.origin]).astype(float)
        before = float(v @ w / np.sqrt((v @ v) * (w @ w)))
        v = v - (v @ w) / (w @ w) * w
        print(f"removed the {args.remove_group!r} direction: cosine with it was {before:.3f}, now "
              f"{float(v @ w / np.sqrt((v @ v) * (w @ w))):.3f}")
    genes = L.index.union(C.index)
    out = L.reindex(genes).fillna(0.0)
    out[args.name] = v.reindex(genes).fillna(0.0)
    out.index.name = "gene"
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t")
    top = v.sort_values(ascending=False)
    print(f"{args.name}: {args.group} minus {args.origin}; {out.shape[0]:,} genes x {out.shape[1]} signals -> {args.out}")
    print("  highest:", ", ".join(top.index[:12]))
    print("  lowest: ", ", ".join(top.index[-8:][::-1]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
