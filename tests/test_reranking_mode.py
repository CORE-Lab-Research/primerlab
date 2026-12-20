"""Tests for candidate ordering (ranking_mode) in the re-ranking engine."""
import pytest
from unittest.mock import Mock, patch

from primerlab.core.reranking import RerankingEngine


def _raw_results(n=3):
    """Minimal Primer3-shaped payload; penalty rises with the candidate index."""
    raw = {"PRIMER_LEFT_NUM_RETURNED": n, "PRIMER_RIGHT_NUM_RETURNED": n}
    for i in range(n):
        raw[f"PRIMER_LEFT_{i}_SEQUENCE"] = "ATGCGATCGATCGATCGC"
        raw[f"PRIMER_RIGHT_{i}_SEQUENCE"] = "GCTAGCTAGCTAGCTAGC"
        raw[f"PRIMER_LEFT_{i}_TM"] = 60.0
        raw[f"PRIMER_RIGHT_{i}_TM"] = 60.0
        raw[f"PRIMER_LEFT_{i}_GC_PERCENT"] = 55.0
        raw[f"PRIMER_RIGHT_{i}_GC_PERCENT"] = 55.0
        raw[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"] = 150
        raw[f"PRIMER_PAIR_{i}_PENALTY"] = float(i)  # candidate 0 has the best penalty
    return raw


_CLEAN_DETAILS = {
    "hairpin_fwd_dg": 0.0, "hairpin_rev_dg": 0.0,
    "homodimer_fwd_dg": 0.0, "homodimer_rev_dg": 0.0,
    "heterodimer_dg": 0.0,
    "end_stability_fwd_dg": -3.0, "end_stability_rev_dg": -3.0,
    "gc_clamp_fwd": True, "gc_clamp_rev": True,
    "poly_x_fwd": True, "poly_x_rev": True,
    "passes_qc": True, "rejection_reasons": [],
}

# Candidate 1 scores best while candidate 0 keeps the lowest Primer3 penalty,
# so the two orderings must disagree.
_SCORES = {0: 70, 1: 95, 2: 80}


def _config(mode=None):
    qc = {"mode": "standard"}
    if mode is not None:
        qc["ranking_mode"] = mode
    return {"parameters": {"show_alternatives": 3}, "qc": qc}


def _score_for(primer3_penalty, **kwargs):
    index = int(round(primer3_penalty))
    return Mock(score=_SCORES[index], category="Good",
                category_emoji="*", penalties={})


@pytest.fixture
def patched():
    with patch.object(RerankingEngine, "evaluate_candidate",
                      return_value=(True, dict(_CLEAN_DETAILS))), \
         patch("primerlab.core.reranking.calculate_quality_score",
               side_effect=_score_for):
        yield


class TestRankingMode:
    def test_defaults_to_quality(self):
        assert RerankingEngine(_config()).ranking_mode == "quality"

    def test_rejects_unknown_mode(self):
        with pytest.raises(ValueError, match="ranking_mode"):
            RerankingEngine(_config("cheapest"))

    def test_quality_mode_picks_highest_score(self, patched):
        best, _ = RerankingEngine(_config("quality")).select_best(_raw_results())
        assert best["index"] == 1
        assert best["quality_score"] == 95

    def test_penalty_mode_preserves_primer3_order(self, patched):
        best, _ = RerankingEngine(_config("penalty")).select_best(_raw_results())
        assert best["index"] == 0
        assert best["quality_score"] == 70

    def test_quality_mode_orders_all_candidates_by_score(self, patched):
        ranked = RerankingEngine(_config("quality")).rank_candidates(_raw_results())
        assert [c["quality_score"] for c in ranked] == [95, 80, 70]

    def test_qc_failures_sort_last_regardless_of_score(self):
        """A rejected candidate never outranks a surviving one, however it scores."""
        def evaluate(self, fwd, rev, penalty=0.0):
            details = dict(_CLEAN_DETAILS)
            passes = int(round(penalty)) != 1  # candidate 1 fails QC
            details["passes_qc"] = passes
            return passes, details

        with patch.object(RerankingEngine, "evaluate_candidate", evaluate), \
             patch("primerlab.core.reranking.calculate_quality_score",
                   side_effect=_score_for):
            ranked = RerankingEngine(_config("quality")).rank_candidates(_raw_results())

        assert ranked[-1]["index"] == 1          # best score, but rejected
        assert [c["index"] for c in ranked[:2]] == [2, 0]
