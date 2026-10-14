"""Turn GSE193716's per-sample CellRanger .h5 files into the export layout
``cellfidelity.io.load_engineered`` reads.

Why a script rather than a note
-------------------------------
The three arms in this series are the point -- fresh primary AEC2, the cultured
progeny of the same donors, and iAEC2 -- and which file is which arm is the one
thing that cannot be guessed. The mapping is therefore an explicit TSV that the
user writes after reading the GSM titles, and this script fails loudly if it is
incomplete. A silent mis-assignment here would invert the result.

The four columns
----------------
``file``    the .h5 file name, as downloaded.
``arm``     one of ``primary_fresh`` / ``primary_cultured`` / ``iAEC2``. This is
            the one that cannot be guessed and the script refuses to try.
``sample``  a short unique label for the library. It prefixes every barcode
            (``<sample>:AAACCTGAGA...``) so a cell can be traced back to its
            file, and it becomes the population name in the optional per-sample
            run. Optional -- the file stem is used when blank -- but worth
            setting to something readable.
``donor``   who the cells came from. **Not optional in practice**, though the
            script tolerates a blank.

Why donor is not decoration
---------------------------
The fresh and cultured arms are the *same two donors*, PL1 and PL2. That makes
the cost of culture a **within-donor paired** contrast -- the strongest
comparison this dataset contains, and the only one in the whole project measured
on cells whose identity is not in question. Pooling the arms across donors
throws it away.

Nothing here uses ``donor`` directly; ``analysis/06`` does, via
``--timepoint-col donor``, which names the populations ``<arm>_<donor>`` and
builds pairs within each donor. Give the iAEC2 rows a donor value too (the line
name, e.g. ``SPC2``). It is not a donor, and that is exactly the point: no pair
can form between it and a primary arm, so the engineered contrast stays pooled
where it belongs while the culture contrast is paired.

QC
--
Deliberately minimal and stated, not tuned. Cells below ``--min-genes`` or above
``--max-mito`` are dropped. Nothing else: no doublet call, no normalisation, no
gene filtering. The composition machinery downstream classifies every cell
against a 23-type primary reference, so a contaminating population shows up as
off-target rather than as a silent shift in a median -- which is the whole
reason that readout exists, and a reason not to pre-clean the input into
agreement.

The one asymmetry worth knowing about: three of the seven libraries were sorted
(EPCAM+ or live) and the others were not. Sorting is part of the arm, not
something this script can undo, and it belongs in any caption.

Usage
-----
    python scripts/prepare_gse193716.py \\
        --dir data/GSE193716 --arms data/GSE193716/arms.tsv \\
        --outdir data/gse193716_export
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ARMS = {"primary_fresh", "primary_cultured", "iAEC2"}


def read_arms(path: Path) -> pd.DataFrame:
    rows = []
    for ln, raw in enumerate(path.read_text().splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("\t")]
        # A header row pasted from a spreadsheet is the likeliest first line.
        # Skipping it beats failing with "arm 'arm' is not one of ...".
        if ln == 1 and len(parts) > 1 and parts[1].lower() == "arm":
            continue
        if len(parts) < 2:
            raise SystemExit(
                f"{path}:{ln}: need at least file<TAB>arm, got {raw!r}. "
                "Columns are file, arm, sample, donor.")
        f, arm = parts[0], parts[1]
        sample = parts[2] if len(parts) > 2 and parts[2] else Path(f).stem
        donor = parts[3] if len(parts) > 3 and parts[3] else ""
        if arm not in ARMS:
            raise SystemExit(
                f"{path}:{ln}: arm {arm!r} is not one of {sorted(ARMS)}. The "
                "three-arm decomposition is the point of this dataset; an arm "
                "this script does not recognise would silently become a fourth "
                "population.")
        rows.append({"file": f, "arm": arm, "sample": sample, "donor": donor})
    df = pd.DataFrame(rows)
    if df.empty:
        raise SystemExit(f"{path} has no entries")
    missing = ARMS - set(df["arm"])
    if missing:
        raise SystemExit(
            f"{path} has no file for {sorted(missing)}. Every arm must be "
            "present: the decomposition is a difference between arms, and with "
            "one missing there is nothing to subtract.")
    dup = df["sample"][df["sample"].duplicated()].tolist()
    if dup:
        raise SystemExit(f"duplicate sample names: {dup}")
    return df


def main() -> int:
    ap = argparse.ArgumentParser(description="GSE193716 -> engineered export layout")
    ap.add_argument("--dir", required=True, help="directory holding the .h5 files")
    ap.add_argument("--arms", required=True, help="TSV: file, arm, sample, donor")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-genes", type=int, default=500)
    ap.add_argument("--max-mito", type=float, default=0.20)
    ap.add_argument("--min-cells-per-sample", type=int, default=100)
    args = ap.parse_args()

    import scanpy as sc
    import scipy.io as sio
    import scipy.sparse as sp

    src = Path(args.dir)
    arms = read_arms(Path(args.arms))
    print(arms.to_string(index=False))
    print()

    mats, metas, qc_rows, gene_ref = [], [], [], None
    for r in arms.itertuples():
        f = src / r.file
        if not f.exists():
            raise SystemExit(f"{f} does not exist")
        a = sc.read_10x_h5(f)
        a.var_names_make_unique()
        X = sp.csr_matrix(a.X)
        genes = np.asarray(a.var_names).astype(str)

        n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
        total = np.asarray(X.sum(axis=1)).ravel()
        mito = np.array([g.upper().startswith("MT-") for g in genes])
        mito_frac = (np.asarray(X[:, mito].sum(axis=1)).ravel() /
                     np.maximum(total, 1.0)) if mito.any() else np.zeros(X.shape[0])
        lowgene = n_genes < args.min_genes
        highmito = mito_frac > args.max_mito
        keep = ~lowgene & ~highmito
        # Which filter did the dropping, per sample. QC is itself a composition
        # filter, and in a study whose whole point is comparing arms, a filter
        # that bites one arm harder than another is a confound introduced by
        # the analyst. Printing only the surviving count hides that.
        print(f"{r.sample:>24}  {X.shape[0]:>6,} -> {int(keep.sum()):>6,} "
              f"({keep.mean():5.1%} kept)   dropped: "
              f"{int(lowgene.sum()):>5,} low-gene, {int(highmito.sum()):>5,} "
              f"high-mito, {int((lowgene & highmito).sum()):>5,} both")
        qc_rows.append({"sample": r.sample, "arm": r.arm,
                        "n_in": int(X.shape[0]), "n_kept": int(keep.sum()),
                        "frac_kept": float(keep.mean()),
                        "frac_lowgene": float(lowgene.mean()),
                        "frac_highmito": float(highmito.mean()),
                        "median_umi_prefilter": float(np.median(total))})
        if keep.sum() < args.min_cells_per_sample:
            raise SystemExit(
                f"{r.sample} keeps only {int(keep.sum())} cells. Either the QC "
                "is wrong for this library or the file is not what the mapping "
                "says it is -- check before lowering the threshold.")

        if gene_ref is None:
            gene_ref = genes
        elif not np.array_equal(gene_ref, genes):
            # Same CellRanger reference across one batch is the expected case;
            # if it is not true, intersecting silently would change the feature
            # space between arms, which is exactly the kind of difference this
            # project exists to not confuse with biology.
            raise SystemExit(
                f"{r.sample} has a different feature list from the first file "
                f"({len(genes):,} vs {len(gene_ref):,}). Do not intersect "
                "silently -- find out why they differ first.")

        mats.append(X[keep])
        metas.append(pd.DataFrame({
            "cell_id": [f"{r.sample}:{b}" for b in
                        np.asarray(a.obs_names).astype(str)[keep]],
            "arm": r.arm, "sample": r.sample, "donor": r.donor,
            "n_genes": n_genes[keep], "n_umi": total[keep],
            "mito_frac": mito_frac[keep],
        }))

    M = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, ignore_index=True)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    # load_engineered reads genes x cells, as Seurat writes it.
    sio.mmwrite(str(out / "counts.mtx"), M.T.tocoo())
    (out / "features.tsv").write_text("\n".join(gene_ref) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(meta["cell_id"]) + "\n")
    meta.to_csv(out / "metadata.csv", index=False)

    print(f"\n{M.shape[0]:,} cells x {M.shape[1]:,} genes -> {out}")
    print(meta.groupby(["arm", "sample"]).size().to_string())
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(out / "qc_summary.csv", index=False)
    by_arm = qc.groupby("arm")["frac_kept"].agg(["min", "max"])
    worst, best = by_arm["min"].min(), by_arm["max"].max()
    if best - worst > 0.20:
        print(f"\n  WARNING: QC keeps {worst:.0%} of cells in one sample and "
              f"{best:.0%} in another, a {100 * (best - worst):.0f}-point "
              "spread. This comparison is BETWEEN arms, so a filter that bites "
              "one arm harder is a confound you introduced. Re-run with "
              "--min-genes 0 --max-mito 1.0 into a second export and check the "
              "conclusion survives before quoting it.")

    print("\nDepth by arm -- read this before reading any fidelity number:")
    print(meta.groupby("arm")[["n_umi", "n_genes"]].median().to_string())

    # --- does the arm mapping agree with the paper? -----------------------
    # The one thing this script cannot check is whether `arm` is right, and a
    # swapped fresh/cultured label would inverse the headline -- "the cost of
    # culture" would come out as its negative. But the paper reports a strong,
    # published ordering on proliferation: ~66.5% of iAEC2 in S/G2/M against
    # 18% of cultured primary and 0.1% of pre-culture primary (Alysandratos et
    # al., JCI Insight 2023). That is a ground truth the authors already
    # published, so use it.
    #
    # This is a detection fraction on two markers, not Seurat's cell-cycle
    # score, so the absolute values will not match. The ORDERING must.
    cycle = [g for g in ("MKI67", "TOP2A") if g in set(gene_ref)]
    if cycle:
        idx = [int(np.flatnonzero(gene_ref == g)[0]) for g in cycle]
        det = np.asarray((M[:, idx] > 0).sum(axis=1)).ravel() > 0
        frac = pd.Series(det).groupby(meta["arm"].to_numpy()).mean()
        print(f"\nArm-mapping check -- cells detecting {' or '.join(cycle)}:")
        for arm in ("primary_fresh", "primary_cultured", "iAEC2"):
            if arm in frac:
                print(f"  {arm:>18}  {frac[arm]:6.1%}")
        order = [a for a in ("primary_fresh", "primary_cultured", "iAEC2")
                 if a in frac]
        vals = [frac[a] for a in order]
        if vals == sorted(vals):
            print("  ordering is fresh < cultured < iAEC2, as the paper "
                  "reports (0.1% / 18% / 66.5% in S/G2/M). The arm mapping is "
                  "consistent with the published result.")
        else:
            print("  *** ORDERING DISAGREES WITH THE PAPER, which reports "
                  "fresh < cultured < iAEC2 (0.1% / 18% / 66.5% in S/G2/M). "
                  "Check `arm` in the TSV before going further -- a swapped "
                  "fresh/cultured label inverts the cost-of-culture result. ***")
    dep = meta.groupby("arm")["n_umi"].median()
    if len(dep) > 1 and dep.max() / max(dep.min(), 1) > 1.3:
        print(f"\n  WARNING: median depth differs {dep.max() / dep.min():.1f}-fold "
              "between arms, and the arms are what this dataset compares. "
              "Distance to a reference depends on depth, so the depth control "
              "(RankPCA, --embedder rank) is REQUIRED here, not optional: a "
              "difference between arms that disappears under a depth-invariant "
              "encoding was depth.")

    print("\nNext -- pooled by arm, which is the headline. --corrected-label is")
    print("the arm every contrast is taken against, so naming the cultured")
    print("primary arm gives both differences that matter in one run:")
    print("  cultured - fresh  = the cost of being in a dish")
    print("  cultured - iAEC2  = what is left that is about being engineered")
    print(f"  python analysis/06_composition.py --h5ad <HLCA> --engineered {out} \\")
    print("      --lineage AT2 --genotype-col arm --corrected-label primary_cultured \\")
    print("      --cell-calls --tag gse193716 --outdir results/gse193716")
    if (meta["donor"].astype(str).str.strip() != "").any():
        print("\nThen the within-donor paired run -- the cost of culture")
        print("measured on the SAME donors, which is the strongest contrast in")
        print("this dataset. No pair forms with iAEC2, which is correct: it")
        print("shares no donor with the primary arms.")
        print("  ... --timepoint-col donor --tag gse193716_bydonor")
    print("\nAnd per sample, to see the within-arm spread the pooled run hides")
    print("(7 populations; the iAEC2 three are culture conditions of one")
    print("differentiation, not independent replicates):")
    print(f"  ... --timepoint-col sample --tag gse193716_bysample")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
