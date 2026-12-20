"""Integrity tests for the committed benchmark reference loci.

These run without network access. They guard the data that the published
benchmarks are built from: if a locus is edited by hand, loses its provenance,
or picks up a low-complexity window, the suite fails here rather than in a
table in the manuscript.
"""
import hashlib
import json
from pathlib import Path

import pytest
import yaml

BENCH_DIR = Path(__file__).resolve().parent.parent / "benchmarks"
PROVENANCE = BENCH_DIR / "reference_loci.json"
SPEC = BENCH_DIR / "loci_spec.yaml"

pytestmark = pytest.mark.skipif(
    not PROVENANCE.exists(), reason="benchmark reference loci not generated"
)


@pytest.fixture(scope="module")
def loci():
    return json.loads(PROVENANCE.read_text(encoding="utf-8"))["loci"]


def _kmer_ratio(sequence, k=25):
    if len(sequence) < k:
        return 1.0
    total = len(sequence) - k + 1
    return len({sequence[i:i + k] for i in range(total)}) / total


def test_every_spec_entry_is_resolved(loci):
    spec_ids = {entry["id"] for entry in yaml.safe_load(
        SPEC.read_text(encoding="utf-8"))["loci"]}
    assert spec_ids == {locus["id"] for locus in loci}


def test_sequences_are_unambiguous(loci):
    offenders = {
        locus["id"]: sorted(set(locus["sequence"]) - set("ACGT"))
        for locus in loci
        if set(locus["sequence"]) - set("ACGT")
    }
    assert not offenders


def test_sequences_are_not_low_complexity(loci):
    offenders = {
        locus["id"]: round(_kmer_ratio(locus["sequence"]), 2)
        for locus in loci
        if _kmer_ratio(locus["sequence"]) < 0.95
    }
    assert not offenders, f"low-complexity or tandem-duplicated: {offenders}"


def test_no_duplicate_sequences(loci):
    seen = {}
    duplicates = []
    for locus in loci:
        if locus["sequence"] in seen:
            duplicates.append((seen[locus["sequence"]], locus["id"]))
        seen[locus["sequence"]] = locus["id"]
    assert not duplicates


def test_recorded_metadata_matches_sequence(loci):
    for locus in loci:
        sequence = locus["sequence"]
        assert hashlib.sha256(sequence.encode()).hexdigest() == locus["sha256"], locus["id"]
        assert len(sequence) == locus["length_nt"], locus["id"]
        gc = sum(sequence.count(b) for b in "GC") / len(sequence) * 100.0
        assert abs(gc - locus["gc_pct"]) < 0.01, locus["id"]


def test_every_locus_carries_provenance(loci):
    required = (
        "accession_retrieved", "feature_location", "feature_strand",
        "window_offset_in_feature", "retrieved_utc",
    )
    for locus in loci:
        for field in required:
            assert locus.get(field) not in (None, ""), f"{locus['id']}: {field}"
