"""scripts/check_reference_h5ad.py carries its own copy of the lineage targets
so it can run without the package installed. Its comment said a test kept the
copy in step with cellfidelity.io.LINEAGE_PATTERNS; no such test existed, and
the copies drifted -- the Tsukui targets were added to one and not the other,
which would have killed the iLM/IPF job at its pre-flight check.
"""
import importlib.util
from pathlib import Path

from cellfidelity.io import LINEAGE_PATTERNS


def _checker():
    p = Path(__file__).resolve().parents[1] / "scripts" / "check_reference_h5ad.py"
    spec = importlib.util.spec_from_file_location("check_reference_h5ad", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_same_targets():
    assert set(_checker().LINEAGES) == set(LINEAGE_PATTERNS)


def test_same_patterns_per_target():
    chk = _checker().LINEAGES
    for key, pats in LINEAGE_PATTERNS.items():
        assert sorted(p.lower() for p in chk[key]) == sorted(p.lower() for p in pats), key
