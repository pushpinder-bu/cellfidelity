"""The decompression cache must never hand one object's bytes to another.

It did: the cache was keyed on the file name, nearly every object in the lab is
called sc.Rds, and a twelve-object export came out as the first object twelve
times with every integrity check passing.
"""
import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from seurat_centroids import cache_name, decompress, default_tmpdir  # noqa: E402


def _gz(path: Path, payload: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as f:
        f.write(payload)
    return path


def test_same_file_name_in_two_projects_gives_two_copies(tmp_path):
    a = _gz(tmp_path / "proj_a" / "rds" / "sc.Rds", b"cells of project A")
    b = _gz(tmp_path / "proj_b" / "rds" / "sc.Rds", b"cells of project B")
    tmp = tmp_path / "cache"
    pa, made_a = decompress(a, tmp)
    pb, made_b = decompress(b, tmp)
    assert made_a and made_b
    assert pa != pb
    assert pa.read_bytes() == b"cells of project A"
    assert pb.read_bytes() == b"cells of project B"


def test_a_rewritten_object_is_not_served_from_the_old_copy(tmp_path):
    src = _gz(tmp_path / "rds" / "sc.Rds", b"first version")
    tmp = tmp_path / "cache"
    first, _ = decompress(src, tmp)
    _gz(src, b"second version, longer")
    second, _ = decompress(src, tmp)
    assert second.read_bytes() == b"second version, longer"
    assert first != second


def test_same_object_twice_reuses_the_copy(tmp_path):
    src = _gz(tmp_path / "rds" / "sc.Rds", b"x" * 1000)
    tmp = tmp_path / "cache"
    one, _ = decompress(src, tmp)
    stamp = one.stat().st_mtime_ns
    two, _ = decompress(src, tmp)
    assert one == two and two.stat().st_mtime_ns == stamp


def test_a_failed_decompression_leaves_nothing_to_reuse(tmp_path):
    src = tmp_path / "rds" / "sc.Rds"
    src.parent.mkdir(parents=True)
    whole = gzip.compress(b"y" * 200_000)
    src.write_bytes(whole[: len(whole) // 2])          # a truncated gzip stream
    tmp = tmp_path / "cache"
    with pytest.raises(Exception):
        decompress(src, tmp)
    assert list(tmp.iterdir()) == []


def test_uncompressed_file_is_used_in_place(tmp_path):
    src = tmp_path / "plain.rds"
    src.write_bytes(b"X\n\x00\x00\x00\x03 not compressed")
    out, made = decompress(src, tmp_path / "cache")
    assert out == src and made is False
    assert not (tmp_path / "cache").exists()


def test_default_tmpdir_is_beside_the_output_whatever_home_is(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "somewhere_else"))
    d = default_tmpdir(tmp_path / "panel" / "kristy.part")
    assert d == (tmp_path / "panel" / "_rds_tmp").resolve()


def test_cache_name_differs_by_path_not_only_by_name(tmp_path):
    a = _gz(tmp_path / "a" / "sc.Rds", b"same bytes")
    b = _gz(tmp_path / "b" / "sc.Rds", b"same bytes")
    assert cache_name(a) != cache_name(b)
