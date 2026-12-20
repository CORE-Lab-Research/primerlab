"""
A failed off-target search must never be reported as a specific primer.

Regression tests for searches that error out (missing or unindexed database,
BLAST crash, timeout): the result has to say the search failed, carry the
error, score as not acceptable, and make the CLI exit non-zero.
"""

import json
import subprocess
import sys

import pytest

from primerlab.core.models.blast import AlignmentMethod, BlastResult
from primerlab.core.offtarget.finder import OfftargetFinder
from primerlab.core.offtarget.report import generate_specificity_report
from primerlab.core.offtarget.scorer import SpecificityScorer

FWD = "GATTTGGTCGTATTGGGCGC"
REV = "TTCCCGTTCTCAGCCTTGAC"
ERROR = "BLAST Database error: No alias or index file found"


def _finder_with_failing_search(failing_ids):
    """An OfftargetFinder whose searches fail for the given primer ids."""
    finder = OfftargetFinder(database="unused.fasta", mode="biopython")

    def search_primer(primer_seq, database, primer_id="primer", remote=False):
        if primer_id in failing_ids:
            return BlastResult(
                query_id=primer_id,
                query_seq=primer_seq,
                query_length=len(primer_seq),
                method=AlignmentMethod.BLAST,
                success=False,
                error=ERROR + "\n",
            )
        return BlastResult(
            query_id=primer_id,
            query_seq=primer_seq,
            query_length=len(primer_seq),
            method=AlignmentMethod.BLAST,
            success=True,
        )

    finder.aligner.search_primer = search_primer
    return finder


def test_failed_search_is_flagged_not_scored_as_specific():
    finder = _finder_with_failing_search({"forward"})

    result = finder.find_offtargets(FWD, primer_id="forward")

    assert result.search_failed is True
    assert result.error == ERROR
    assert result.specificity_score == 0.0
    assert result.to_dict()["search_failed"] is True


def test_one_failed_primer_fails_the_pair():
    finder = _finder_with_failing_search({"reverse"})

    pair = finder.find_primer_pair_offtargets(FWD, REV)

    assert pair.search_failed is True
    assert pair.is_specific is False
    assert pair.errors == [f"reverse: {ERROR}"]
    assert pair.to_dict()["search_failed"] is True


def test_successful_pair_is_not_flagged():
    finder = _finder_with_failing_search(set())

    pair = finder.find_primer_pair_offtargets(FWD, REV)

    assert pair.search_failed is False
    assert pair.errors == []
    assert pair.is_specific is True


def test_scorer_grades_failed_search_as_not_assessed():
    finder = _finder_with_failing_search({"forward", "reverse"})
    scorer = SpecificityScorer()

    single = scorer.score_primer(finder.find_offtargets(FWD, primer_id="forward"))
    _, _, combined = scorer.score_primer_pair(finder.find_primer_pair_offtargets(FWD, REV))

    for score in (single, combined):
        assert score.search_failed is True
        assert score.grade == "N/A"
        assert score.is_acceptable is False
        assert score.overall_score == 0.0


def test_report_states_that_the_search_failed(tmp_path):
    finder = _finder_with_failing_search({"forward"})
    pair = finder.find_primer_pair_offtargets(FWD, REV)
    _, _, combined = SpecificityScorer().score_primer_pair(pair)

    report = generate_specificity_report(pair, combined, tmp_path).read_text()

    assert "Search failed" in report
    assert "✅ Specific" not in report
    assert ERROR in report


def test_cli_exits_non_zero_and_reports_failure(tmp_path):
    empty_db = tmp_path / "empty.fasta"
    empty_db.write_text("")
    out_dir = tmp_path / "out"

    proc = subprocess.run(
        [
            sys.executable, "-m", "primerlab.cli.main", "blast",
            "-p", f"{FWD},{REV}",
            "-d", str(empty_db),
            "--mode", "biopython",
            "-o", str(out_dir),
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )

    assert proc.returncode != 0
    assert "NOT assessed" in proc.stdout
    data = json.loads((out_dir / "blast_result.json").read_text())
    assert data["search_failed"] is True
    assert data["is_specific"] is False
    assert data["grade"] == "N/A"
