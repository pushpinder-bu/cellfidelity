"""Turn SPEED2's packaged signatures into a genes x pathways table, without R.

    python scripts/speed2_to_matrix.py data/signatures/speed2/sysdata.rda \\
        data/signatures/speed2/speed2_signatures.tsv

SPEED2 (Rydenfelt, Klinger, Kluenemann & Bluethgen, NAR 2020) scores genes by
what they did in curated pathway-perturbation experiments, not by pathway
membership. The signatures ship inside an R package as `R/sysdata.rda`:

    https://raw.githubusercontent.com/molsysbio/speed2/master/R/sysdata.rda

Nothing is redistributed here; fetch that file, then run this.

What the number is. `zrank_signed_mean`: a gene's normalised z-rank (-1 to +1)
averaged over the experiments for one pathway, SIGNED TOWARD ACTIVATION of the
pathway. An inhibition experiment is flipped before averaging
(`data-raw/generate_signatures.r`, `signZvalue`). So positive means "goes up
when this pathway is switched on".

**Read the Hippo column with its experiments in mind.** In SPEED2's experiment
table all 18 "Hippo" experiments perturb YAP or TAZ: sixteen knockdowns,
annotated `inhibition`, and two inducible-YAP experiments, annotated
`activation`. Positive in the Hippo column therefore means **YAP/TAZ activity
high** -- which is the Hippo kinase cascade being OFF. The column is named for
the pathway and signed for its effector.

**What is written is not the raw mean.** Ranked by `zrank_signed_mean` alone, the
top of every pathway is genes seen in two or three experiments -- microRNAs,
snoRNAs, histone genes -- because a mean of two numbers reaches +1 easily. The
package itself ranks by a p-value that accounts for the number of experiments.
The equivalent standardisation is used here: under SPEED2's own null a mean of
n z-ranks on [-1, 1] has standard deviation 1/sqrt(3n), so the table holds

    z = zrank_signed_mean * sqrt(3 * nexp)

With that weighting the top of the Hippo column is YAP1, CCN1 (CYR61), AJUBA,
AXL, WWC1, ANKRD1, AMOTL2, CCN2 (CTGF), and the top of TGFb includes SERPINE1,
SMAD7 and KLF10. That check was made on the library alone, before any direction
was scored against it.

A gene with fewer than two experiments for a pathway has no entry; it is
written as 0, meaning "no evidence", so that every pathway covers the same
genes.

Reads the .rda with scripts/rds_walk.py (an .rda is an xz/gzip/bzip2 stream of
"RDX3\\n" followed by an ordinary serialized pairlist). numpy and pandas only.
"""
from __future__ import annotations

import bz2
import gzip
import lzma
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rds_walk as rw  # noqa: E402


def decompress(raw: bytes) -> bytes:
    for magic, fn in ((b"\xfd7zXZ\x00", lzma.decompress), (b"\x1f\x8b", gzip.decompress), (b"BZh", bz2.decompress)):
        if raw.startswith(magic):
            return fn(raw)
    return raw


def frame(node) -> pd.DataFrame:
    names = node.a["names"].v
    cols = {}
    for name, col in zip(names, node.v):
        v = col.v
        if col.t == 16:
            v = np.array(v, dtype=object)
        elif "levels" in col.a:                                   # a factor
            lev = np.array(col.a["levels"].v, dtype=object)
            v = lev[np.asarray(v) - 1]
        else:
            v = np.asarray(v).astype(v.dtype.newbyteorder("="))
            if col.t == 10:
                v = v.astype(bool)
        cols[name] = v
    return pd.DataFrame(cols)


def main() -> int:
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    body = decompress(src.read_bytes())
    if not body.startswith(b"RDX"):
        raise SystemExit(f"{src} does not look like an .rda (starts {body[:6]!r})")
    sys.setrecursionlimit(100000)
    with tempfile.NamedTemporaryFile(suffix=".rds") as tmp:
        tmp.write(body[5:]); tmp.flush()
        top = rw.R(tmp.name).item()
    objs = {(t.v if isinstance(t, rw.Node) else t): v for t, v in top.v}
    need = ["speed2_signatures", "df_entrezID", "speed2_pathways"]
    if any(n not in objs for n in need):
        raise SystemExit(f"expected {need}, found {sorted(objs)}")
    sig, ent, pw = (frame(objs[n]) for n in need)
    print("signatures:", sig.shape, list(sig.columns))
    print("pathways:", pw.to_string(index=False))
    d = sig.merge(ent, on="g_id").merge(pw[["pathway_number", "p_id"]], on="pathway_number")
    d["z"] = d["zrank_signed_mean"] * np.sqrt(3.0 * d["nexp"])
    M = d.pivot_table(index="gene", columns="p_id", values="z", aggfunc="mean")
    n_exp = d.groupby("p_id")["nexp"].max() if "nexp" in d.columns else None
    cover = M.notna().sum()
    M = M.fillna(0.0)
    M.index.name = "gene"
    dst.parent.mkdir(parents=True, exist_ok=True)
    M.to_csv(dst, sep="\t")
    print(f"\n{M.shape[0]:,} genes x {M.shape[1]} pathways -> {dst}")
    print(pd.DataFrame({"genes_with_evidence": cover,
                        **({"max_experiments_per_gene": n_exp} if n_exp is not None else {})}).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
