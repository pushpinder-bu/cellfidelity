"""The annotation-aware gene space: what is a zero and what was never measured."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from cellfidelity import genespace as gs

ROOT = Path(__file__).resolve().parents[1]

# Two annotations of the same five genes. B renames G3 and lacks nothing; A has
# an extra gene (ONLY_A) that B was never counted against.
ANN_A = [("E1", "SFTPC"), ("E2", "KRT5"), ("E3", "ZCCHC11"), ("E4", "AFP"), ("E5", "MT_X"), ("E9", "ONLY_A")]
ANN_B = [("E1", "SFTPC"), ("E2", "KRT5"), ("E3", "TUT4"), ("E4", "AFP"), ("E5", "MT_X")]


def _ann(tmp, name, rows):
    p = tmp / f"{name}.features.tsv"
    p.write_text("".join(f"{i}\t{s}\n" for i, s in rows))
    return p


def _export(tmp, name, genes, counts, pops):
    d = tmp / name
    d.mkdir()
    M = sp.csr_matrix(np.asarray(counts, dtype=np.int32))
    sp.save_npz(d / "counts.npz", M)
    (d / "features.tsv").write_text("\n".join(genes) + "\n")
    cells = [f"{name}_c{i}" for i in range(M.shape[0])]
    (d / "barcodes.tsv").write_text("\n".join(cells) + "\n")
    pd.DataFrame({"cell_id": cells, "population": pops}).to_csv(d / "metadata.csv", index=False)
    return d


def _merge(tmp, exports, names, extra=()):
    out = tmp / ("out_" + "_".join(names) + ("_ann" if extra else "_int"))
    cmd = [sys.executable, str(ROOT / "scripts" / "merge_exports.py"),
           "--exports", *map(str, exports), "--names", *names,
           "--labels", *["population"] * len(names), "--outdir", str(out),
           "--min-shared", "1", *map(str, extra)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return r, out


def _read(out):
    M = sp.load_npz(out / "counts.npz").toarray()
    genes = (out / "features.tsv").read_text().split("\n")[:-1]
    meta = pd.read_csv(out / "metadata.csv")
    return pd.DataFrame(M, columns=genes, index=meta["dataset"])


def test_seurat_names_dash_and_make_unique():
    assert list(gs.seurat_names(["A_B", "X", "X", "X"])) == ["A-B", "X", "X.1", "X.2"]


def test_place_fills_zero_and_drops():
    M = sp.csr_matrix(np.array([[1, 2, 3], [0, 5, 0]]))
    out = gs.place(M, np.array([2, -1, 0]), 4).toarray()
    assert out.tolist() == [[3, 0, 1, 0], [0, 0, 0, 0]]


@pytest.fixture
def two(tmp_path):
    # object a (annotation A): its cells express no KRT5 and no AFP, so Seurat dropped them
    a = _export(tmp_path, "a", ["SFTPC", "ZCCHC11", "MT-X", "ONLY-A"],
                [[9, 2, 5, 7], [8, 1, 4, 6]], ["p", "p"])
    # object b (annotation B): expresses KRT5 and AFP, no SFTPC
    b = _export(tmp_path, "b", ["KRT5", "TUT4", "AFP", "MT-X"],
                [[4, 3, 6, 5], [5, 2, 7, 4]], ["q", "q"])
    return tmp_path, a, b, _ann(tmp_path, "A", ANN_A), _ann(tmp_path, "B", ANN_B)


def test_intersection_loses_what_tells_them_apart(two):
    tmp, a, b, A, B = two
    r, out = _merge(tmp, [a, b], ["a", "b"])
    assert r.returncode == 0, r.stderr
    assert list(_read(out).columns) == ["MT-X"]          # the old rule: one gene left


def test_annotated_keeps_true_zeros_merges_renames_drops_unmeasured(two):
    tmp, a, b, A, B = two
    r, out = _merge(tmp, [a, b], ["a", "b"], ["--annotations", A, B])
    assert r.returncode == 0, r.stderr + r.stdout
    X = _read(out)
    # five ids are in both annotations; ONLY_A is not, and is gone for everyone
    assert sorted(X.columns) == ["AFP", "KRT5", "MT-X", "SFTPC", "ZCCHC11"]
    assert X.loc["a", "KRT5"].tolist() == [0, 0]          # in A's annotation, undetected: zero
    assert X.loc["b", "SFTPC"].tolist() == [0, 0]
    assert X.loc["a", "ZCCHC11"].tolist() == [2, 1]       # one gene under two names
    assert X.loc["b", "ZCCHC11"].tolist() == [3, 2]
    assert X.loc["b", "AFP"].tolist() == [6, 7]
    u = pd.read_csv(out / "gene_universe.tsv", sep="\t").set_index("symbol")
    assert u.loc["KRT5", "n_exports_carrying"] == 1 and u.loc["MT-X", "n_exports_carrying"] == 2


def test_wrong_annotation_is_refused(two):
    tmp, a, b, A, B = two
    r, _ = _merge(tmp, [a, b], ["a", "b"], ["--annotations", B, B])   # a's genes are not B's
    assert r.returncode != 0
    assert "wrong annotation" in (r.stderr + r.stdout)


def test_own_refuses_a_filtered_object(two):
    tmp, a, b, A, B = two
    r, _ = _merge(tmp, [a, b], ["a", "b"], ["--annotations", A, "own"])
    assert r.returncode != 0 and "filtered object" in (r.stderr + r.stdout)


def test_reference_names_win(two, tmp_path):
    import anndata as ad
    tmp, a, b, A, B = two
    var = pd.DataFrame({"feature_name": ["SFTPC", "KRT5", "TUT4", "AFP"]}, index=["E1", "E2", "E3", "E4"])
    ref = ad.AnnData(X=sp.csr_matrix((2, 4), dtype=np.float32), var=var)
    ref.write_h5ad(tmp_path / "ref.h5ad")
    r, out = _merge(tmp, [a, b], ["a", "b"],
                    ["--annotations", A, B, "--reference-h5ad", tmp_path / "ref.h5ad"])
    assert r.returncode == 0, r.stderr + r.stdout
    X = _read(out)
    assert "TUT4" in X.columns and "ZCCHC11" not in X.columns
    u = pd.read_csv(out / "gene_universe.tsv", sep="\t").set_index("id")
    assert u.loc["E3", "in_reference"] and not u.loc["E5", "in_reference"]


def test_symbol_only_annotation_resolves_through_the_others(tmp_path):
    A = pd.DataFrame(ANN_A, columns=["id", "symbol"])
    own = pd.DataFrame({"id": "", "symbol": ["SFTPC", "KRT5", "NOT_ANYWHERE"]})
    ids, annotated = gs.resolve(["SFTPC", "NOT-ANYWHERE"], own, gs.name_lookup([A, own]))
    assert ids.tolist() == ["E1", ""] and annotated == {"E1", "E2"}
