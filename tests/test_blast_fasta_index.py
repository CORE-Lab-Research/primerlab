"""
FASTA databases are indexed for BLAST+ before blastn runs.

Before this, a FASTA passed as the database went straight to `blastn -db`,
which only opens indexed databases, so every local search failed.
"""

import os
import shutil
from pathlib import Path

import pytest

from primerlab.core.tools import blast_wrapper
from primerlab.core.tools.blast_wrapper import BlastWrapper

EXAMPLE_DB = Path(__file__).parent.parent / "examples" / "blast" / "test_db.fasta"
FWD = "GATTTGGTCGTATTGGGCGC"

requires_blast = pytest.mark.skipif(
    not (shutil.which("blastn") and shutil.which("makeblastdb")),
    reason="BLAST+ not installed",
)


@pytest.fixture
def cache_dir(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    monkeypatch.setattr(blast_wrapper, "BLAST_DB_CACHE_DIR", cache)
    return cache


@pytest.fixture
def fasta(tmp_path):
    path = tmp_path / "data" / "test_db.fasta"
    path.parent.mkdir()
    shutil.copy(EXAMPLE_DB, path)
    return path


def test_existing_blast_database_is_used_as_is(tmp_path, cache_dir):
    prefix = tmp_path / "mydb"
    (tmp_path / "mydb.nin").write_bytes(b"")

    resolved, error = BlastWrapper().resolve_database(str(prefix))

    assert error is None
    assert resolved == str(prefix)
    assert not cache_dir.exists()


def test_named_database_is_passed_through(cache_dir):
    resolved, error = BlastWrapper().resolve_database("nt")

    assert (resolved, error) == ("nt", None)
    assert not cache_dir.exists()


def test_makeblastdb_failure_is_reported_and_leaves_no_partial_index(
    fasta, cache_dir, monkeypatch
):
    wrapper = BlastWrapper()
    monkeypatch.setattr(wrapper, "make_database", lambda *a, **k: False)

    resolved, error = wrapper.resolve_database(str(fasta))

    assert resolved == str(fasta)
    assert "Could not build a BLAST database" in error
    assert list(cache_dir.iterdir()) == []


@requires_blast
def test_fasta_is_indexed_once_into_the_cache(fasta, cache_dir):
    wrapper = BlastWrapper()

    first, error = wrapper.resolve_database(str(fasta))
    assert error is None
    assert Path(first).parent.parent == cache_dir
    assert blast_wrapper._is_blast_database(first)
    # The FASTA's own directory is left untouched.
    assert sorted(p.name for p in fasta.parent.iterdir()) == ["test_db.fasta"]

    index_files = {p: p.stat().st_mtime_ns for p in Path(first).parent.iterdir()}
    second, error = wrapper.resolve_database(str(fasta))
    assert error is None
    assert second == first
    assert {p: p.stat().st_mtime_ns for p in Path(first).parent.iterdir()} == index_files


@requires_blast
def test_edited_fasta_gets_a_new_index(fasta, cache_dir):
    wrapper = BlastWrapper()
    first, _ = wrapper.resolve_database(str(fasta))

    with open(fasta, "a") as handle:
        handle.write(">extra extra sequence\nACGTACGTACGTACGTACGTACGT\n")
    os.utime(fasta, ns=(fasta.stat().st_atime_ns, fasta.stat().st_mtime_ns + 10**9))

    second, error = wrapper.resolve_database(str(fasta))
    assert error is None
    assert second != first


@requires_blast
def test_run_blastn_searches_a_plain_fasta(fasta, cache_dir):
    result = BlastWrapper().run_blastn(FWD, str(fasta), query_id="forward")

    assert result.success, result.error
    assert any(hit.subject_id == "NC_012967.1_partial" for hit in result.hits)
