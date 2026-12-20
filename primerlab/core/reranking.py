"""
Multi-Candidate Re-ranking Engine for v0.1.3+

This module evaluates multiple primer candidates from Primer3,
applies Primer3 ThermoAnalysis QC thresholds, and selects the best candidate.

Engine selection:
- ThermocalcWrapper (Primer3 native): individual primer/probe QC
  (hairpin, homodimer, heterodimer, end-stability)
- ViennaRNA: amplicon secondary structure analysis only (separate module)

v0.1.4: Added quality scoring and rationale tracking.
"""

import random
from typing import Dict, Any, List, Tuple, Optional
from dataclasses import dataclass
from primerlab.core.models import Primer
from primerlab.core.tools.thermocalc_wrapper import ThermocalcWrapper
from primerlab.core.logger import get_logger
from primerlab.core.scoring import calculate_quality_score, ScoringResult
from primerlab.core.rationale import RationaleTracker

logger = get_logger()


@dataclass
class CandidateScore:
    """Holds scoring data for a primer candidate set (FP+RP or FP+RP+Probe)."""
    index: int
    primer3_penalty: float
    hairpin_dg: float
    homodimer_dg: float
    end_stability_dg: float = 0.0
    passes_qc: bool = True
    rejection_reason: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Export to dictionary for JSON serialization."""
        return {
            "index": self.index,
            "primer3_penalty": self.primer3_penalty,
            "hairpin_dg": self.hairpin_dg,
            "homodimer_dg": self.homodimer_dg,
            "end_stability_dg": self.end_stability_dg,
            "passes_qc": self.passes_qc,
            "rejection_reason": self.rejection_reason
        }


class RerankingEngine:
    """
    Evaluates multiple primer candidates (sets of FP+RP or FP+RP+Probe)
    from Primer3 and selects the best set using Primer3 ThermoAnalysis.

    Primer3 generates N ranked candidate SETS — each set already contains
    a matched (FP, RP, Probe) combination. This engine re-evaluates those
    sets using native thermodynamics and applies additional QC filters.
    """

    # Default QC thresholds
    DEFAULT_THRESHOLDS = {
        "strict": {
            "hairpin_dg_max": -6.0, "homodimer_dg_max": -6.0, "heterodimer_dg_max": -6.0,
            "end_stability_dg_min": -4.0, "end_stability_dg_max": -1.0
        },
        "standard": {
            "hairpin_dg_max": -9.0, "homodimer_dg_max": -9.0, "heterodimer_dg_max": -9.0,
            "end_stability_dg_min": -6.0, "end_stability_dg_max": -1.0
        },
        "relaxed": {
            "hairpin_dg_max": -12.0, "homodimer_dg_max": -12.0, "heterodimer_dg_max": -12.0,
            "end_stability_dg_min": -8.0, "end_stability_dg_max": -0.5
        }
    }

    def __init__(self, config: Dict[str, Any]):
        """
        Initialize the re-ranking engine with QC thresholds.
        
        Args:
            config: Full workflow configuration dict
        """
        params = config.get("parameters", {})
        qc_config = config.get("qc", {})
        advanced = config.get("advanced", {})
        thermo_config = params.get("thermodynamics", {})
        
        self.thermo = ThermocalcWrapper(
            mv_conc=thermo_config.get("salt_monovalent", 50.0),
            dv_conc=thermo_config.get("salt_divalent", 1.5),
            dntp_conc=thermo_config.get("dntp_conc", 0.6),
            dna_conc=thermo_config.get("dna_conc", 50.0),
            tm_method=thermo_config.get("tm_method", "santalucia"),
            salt_corrections=thermo_config.get("salt_corrections", "santalucia")
        )

        # Get QC mode preset or individual thresholds
        qc_mode = qc_config.get("mode", "standard")
        preset = self.DEFAULT_THRESHOLDS.get(qc_mode, self.DEFAULT_THRESHOLDS["standard"])

        self.hairpin_dg_max = qc_config.get("hairpin_dg_max", preset["hairpin_dg_max"])
        self.homodimer_dg_max = qc_config.get("homodimer_dg_max", preset["homodimer_dg_max"])
        self.heterodimer_dg_max = qc_config.get("heterodimer_dg_max", preset["heterodimer_dg_max"])
        self.end_stability_dg_min = qc_config.get("end_stability_dg_min", preset.get("end_stability_dg_min", -6.0))
        self.end_stability_dg_max = qc_config.get("end_stability_dg_max", preset.get("end_stability_dg_max", -1.0))

        self.show_alternatives = params.get("show_alternatives", 5)

        # Candidate ordering. "quality" ranks by the composite quality score
        # this engine computes; "penalty" reproduces the pre-1.3 behaviour of
        # keeping Primer3's own penalty order among QC survivors.
        self.ranking_mode = qc_config.get("ranking_mode", "quality")
        if self.ranking_mode not in ("quality", "penalty"):
            raise ValueError(
                f"ranking_mode must be 'quality' or 'penalty', got {self.ranking_mode!r}"
            )

        # v0.1.3: Seed for reproducible selection
        self.seed = advanced.get("seed", None)
        if self.seed is not None:
            random.seed(self.seed)
            logger.info(f"Reproducibility seed set: {self.seed}")

        # v0.1.4: Store QC mode for scoring
        self.qc_mode = qc_mode

        # v0.1.4: Rationale tracker
        self.rationale_tracker = RationaleTracker()

        logger.info(f"Re-ranking Engine initialized with QC mode: {qc_mode}")

    def evaluate_candidate(self, fwd_seq: str, rev_seq: str, primer3_penalty: float = 0.0) -> Tuple[bool, Dict[str, Any]]:
        """
        Evaluate a single primer pair candidate.
        
        Returns:
            Tuple of (passes_qc, details_dict)
        """
        from primerlab.core.sequence_qc import check_gc_clamp, check_poly_x

        details = {
            "primer3_penalty": primer3_penalty,
            "hairpin_fwd_dg": 0.0,
            "hairpin_rev_dg": 0.0,
            "homodimer_fwd_dg": 0.0,
            "homodimer_rev_dg": 0.0,
            "heterodimer_dg": 0.0,
            "end_stability_fwd_dg": 0.0,
            "end_stability_rev_dg": 0.0,
            "gc_clamp_fwd": True,
            "gc_clamp_rev": True,
            "poly_x_fwd": True,
            "poly_x_rev": True,
            "passes_qc": True,
            "rejection_reasons": [],
            "warnings": []  # v0.1.3: Separate warnings from failures
        }

        # 0. Sequence-level QC (GC Clamp, Poly-X) - v0.1.3
        # GC Clamp checks - now returns (passed, message, explanation)
        fwd_gc_ok, fwd_gc_msg, fwd_gc_explain = check_gc_clamp(fwd_seq)
        rev_gc_ok, rev_gc_msg, rev_gc_explain = check_gc_clamp(rev_seq)

        details["gc_clamp_fwd"] = fwd_gc_ok
        details["gc_clamp_rev"] = rev_gc_ok

        if not fwd_gc_ok:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Fwd: {fwd_gc_msg} - {fwd_gc_explain}")
        elif "Strong" in fwd_gc_msg:
            # Strong GC is a warning, not failure
            details["warnings"].append(f"Fwd: {fwd_gc_msg} - {fwd_gc_explain}")

        if not rev_gc_ok:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Rev: {rev_gc_msg} - {rev_gc_explain}")
        elif "Strong" in rev_gc_msg:
            details["warnings"].append(f"Rev: {rev_gc_msg} - {rev_gc_explain}")

        # Poly-X checks
        fwd_poly_ok, fwd_poly_msg = check_poly_x(fwd_seq)
        rev_poly_ok, rev_poly_msg = check_poly_x(rev_seq)

        details["poly_x_fwd"] = fwd_poly_ok
        details["poly_x_rev"] = rev_poly_ok

        if not fwd_poly_ok:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Fwd: {fwd_poly_msg}")

        if not rev_poly_ok:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Rev: {rev_poly_msg}")

        # 1. Hairpin checks using ThermoAnalysis (convert cal/mol to kcal/mol)
        fwd_hairpin_res = self.thermo.calc_hairpin(fwd_seq)
        rev_hairpin_res = self.thermo.calc_hairpin(rev_seq)

        fwd_hairpin_dg = fwd_hairpin_res.dg / 1000.0 if fwd_hairpin_res.structure_found else 0.0
        rev_hairpin_dg = rev_hairpin_res.dg / 1000.0 if rev_hairpin_res.structure_found else 0.0

        details["hairpin_fwd_dg"] = fwd_hairpin_dg
        details["hairpin_rev_dg"] = rev_hairpin_dg

        if fwd_hairpin_dg < self.hairpin_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Fwd hairpin too stable ({fwd_hairpin_dg:.1f} < {self.hairpin_dg_max})")

        if rev_hairpin_dg < self.hairpin_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Rev hairpin too stable ({rev_hairpin_dg:.1f} < {self.hairpin_dg_max})")

        # 2. Homodimer checks using ThermoAnalysis (convert cal/mol to kcal/mol)
        fwd_homo_res = self.thermo.calc_homodimer(fwd_seq)
        rev_homo_res = self.thermo.calc_homodimer(rev_seq)

        fwd_homo_dg = fwd_homo_res.dg / 1000.0 if fwd_homo_res.structure_found else 0.0
        rev_homo_dg = rev_homo_res.dg / 1000.0 if rev_homo_res.structure_found else 0.0

        details["homodimer_fwd_dg"] = fwd_homo_dg
        details["homodimer_rev_dg"] = rev_homo_dg

        if fwd_homo_dg < self.homodimer_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Fwd homodimer too stable ({fwd_homo_dg:.1f} < {self.homodimer_dg_max})")

        if rev_homo_dg < self.homodimer_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Rev homodimer too stable ({rev_homo_dg:.1f} < {self.homodimer_dg_max})")

        # 3. Heterodimer check (convert cal/mol to kcal/mol)
        hetero_res = self.thermo.calc_heterodimer(fwd_seq, rev_seq)
        hetero_dg = hetero_res.dg / 1000.0 if hetero_res.structure_found else 0.0

        details["heterodimer_dg"] = hetero_dg

        if hetero_dg < self.heterodimer_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(f"Heterodimer too stable ({hetero_dg:.1f} < {self.heterodimer_dg_max})")

        # 4. End Stability check (two-way: too stable = non-specific, too weak = no binding)
        fwd_end_res = self.thermo.calc_end_stability(fwd_seq)
        rev_end_res = self.thermo.calc_end_stability(rev_seq)
        
        fwd_end_dg = fwd_end_res.dg / 1000.0 if fwd_end_res.structure_found else 0.0
        rev_end_dg = rev_end_res.dg / 1000.0 if rev_end_res.structure_found else 0.0
        
        details["end_stability_fwd_dg"] = fwd_end_dg
        details["end_stability_rev_dg"] = rev_end_dg
        
        if fwd_end_dg < self.end_stability_dg_min:
            details["passes_qc"] = False
            details["rejection_reasons"].append(
                f"Fwd 3' end too stable ({fwd_end_dg:.1f} < {self.end_stability_dg_min}) "
                f"— non-specific priming risk"
            )
        elif fwd_end_dg > self.end_stability_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(
                f"Fwd 3' end too weak ({fwd_end_dg:.1f} > {self.end_stability_dg_max}) "
                f"— primer may not bind"
            )
            
        if rev_end_dg < self.end_stability_dg_min:
            details["passes_qc"] = False
            details["rejection_reasons"].append(
                f"Rev 3' end too stable ({rev_end_dg:.1f} < {self.end_stability_dg_min}) "
                f"— non-specific priming risk"
            )
        elif rev_end_dg > self.end_stability_dg_max:
            details["passes_qc"] = False
            details["rejection_reasons"].append(
                f"Rev 3' end too weak ({rev_end_dg:.1f} > {self.end_stability_dg_max}) "
                f"— primer may not bind"
            )

        return details["passes_qc"], details

    def rank_candidates(self, raw_results: Dict[str, Any]) -> List[Dict[str, Any]]:
        """
        Rank all primer candidates from Primer3 results.
        
        Args:
            raw_results: Raw output from Primer3
            
        Returns:
            List of candidates sorted by quality (best first)
        """
        num_returned = raw_results.get('PRIMER_LEFT_NUM_RETURNED', 0)

        if num_returned == 0:
            return []

        candidates = []

        for i in range(num_returned):
            fwd_seq = raw_results.get(f'PRIMER_LEFT_{i}_SEQUENCE')
            rev_seq = raw_results.get(f'PRIMER_RIGHT_{i}_SEQUENCE')

            if not fwd_seq or not rev_seq:
                continue

            # Get Primer3 penalty score (lower is better)
            penalty = raw_results.get(f'PRIMER_PAIR_{i}_PENALTY', 0.0)

            # Evaluate with ViennaRNA
            passes_qc, details = self.evaluate_candidate(fwd_seq, rev_seq, penalty)

            candidates.append({
                "index": i,
                "fwd_seq": fwd_seq,
                "rev_seq": rev_seq,
                "fwd_tm": raw_results.get(f'PRIMER_LEFT_{i}_TM'),
                "rev_tm": raw_results.get(f'PRIMER_RIGHT_{i}_TM'),
                "fwd_gc": raw_results.get(f'PRIMER_LEFT_{i}_GC_PERCENT'),
                "rev_gc": raw_results.get(f'PRIMER_RIGHT_{i}_GC_PERCENT'),
                "fwd_pos": raw_results.get(f'PRIMER_LEFT_{i}'),
                "rev_pos": raw_results.get(f'PRIMER_RIGHT_{i}'),
                "product_size": raw_results.get(f'PRIMER_PAIR_{i}_PRODUCT_SIZE'),
                "primer3_penalty": penalty,
                "passes_qc": passes_qc,
                "qc_details": details
            })

            # v0.1.4: Calculate quality score
            gc_clamp_fwd = "ok" if details["gc_clamp_fwd"] else "weak"
            gc_clamp_rev = "ok" if details["gc_clamp_rev"] else "weak"

            score_result = calculate_quality_score(
                primer3_penalty=penalty,
                hairpin_dg_fwd=details.get("hairpin_fwd_dg"),
                hairpin_dg_rev=details.get("hairpin_rev_dg"),
                homodimer_dg_fwd=details.get("homodimer_fwd_dg"),
                homodimer_dg_rev=details.get("homodimer_rev_dg"),
                heterodimer_dg=details.get("heterodimer_dg"),
                end_stability_dg_fwd=details.get("end_stability_fwd_dg"),
                end_stability_dg_rev=details.get("end_stability_rev_dg"),
                gc_clamp_fwd=gc_clamp_fwd,
                gc_clamp_rev=gc_clamp_rev,
                poly_x_fwd=not details.get("poly_x_fwd", True),
                poly_x_rev=not details.get("poly_x_rev", True),
                qc_mode=self.qc_mode
            )

            candidates[-1]["quality_score"] = score_result.score
            candidates[-1]["quality_category"] = score_result.category
            candidates[-1]["quality_category_emoji"] = score_result.category_emoji
            candidates[-1]["quality_penalties"] = score_result.penalties

            # v0.1.4: Track for rationale
            if passes_qc:
                self.rationale_tracker.record_pass(i, score_result.score, penalty)
            else:
                for reason in details.get("rejection_reasons", []):
                    self.rationale_tracker.record_rejection(i, reason)

        # Sort: QC-passing candidates first, then by the configured criterion.
        # In "quality" mode the composite score decides and the Primer3 penalty
        # only breaks ties, so the score this engine computes actually governs
        # selection rather than being reported alongside an unchanged order.
        if self.ranking_mode == "quality":
            candidates.sort(
                key=lambda c: (
                    not c["passes_qc"],
                    -c["quality_score"],
                    c["primer3_penalty"],
                )
            )
        else:
            candidates.sort(key=lambda c: (not c["passes_qc"], c["primer3_penalty"]))

        logger.info(f"Evaluated {len(candidates)} candidates, {sum(1 for c in candidates if c['passes_qc'])} pass QC")

        return candidates

    def select_best(self, raw_results: Dict[str, Any]) -> Tuple[Optional[Dict], List[Dict]]:
        """
        Select the best primer pair and return alternatives.
        
        Returns:
            Tuple of (best_candidate, list_of_alternatives)
        """
        candidates = self.rank_candidates(raw_results)

        if not candidates:
            return None, []

        best = candidates[0]
        alternatives = candidates[1:self.show_alternatives + 1]

        if best["passes_qc"]:
            logger.info(f"Selected candidate #{best['index']} (passes QC, penalty={best['primer3_penalty']:.2f}, score={best.get('quality_score', 'N/A')})")
        else:
            logger.warning(f"Best available candidate #{best['index']} does NOT pass QC: {best['qc_details'].get('rejection_reasons', [])}")

        return best, alternatives

    def get_rationale(self, best_candidate: Optional[Dict]) -> Optional[Dict]:
        """
        Get selection rationale for the best candidate.
        
        Args:
            best_candidate: The selected best candidate
            
        Returns:
            Dict with rationale information, or None
        """
        if not best_candidate:
            return None

        rationale = self.rationale_tracker.generate_rationale(
            selected_score=best_candidate.get("quality_score", 0),
            selected_penalty=best_candidate.get("primer3_penalty", 0),
            selected_rank=1
        )

        return rationale.to_dict()

    def get_rationale_markdown(self, best_candidate: Optional[Dict]) -> str:
        """
        Get selection rationale as markdown.
        
        Args:
            best_candidate: The selected best candidate
            
        Returns:
            Markdown formatted rationale string
        """
        if not best_candidate:
            return ""

        rationale = self.rationale_tracker.generate_rationale(
            selected_score=best_candidate.get("quality_score", 0),
            selected_penalty=best_candidate.get("primer3_penalty", 0),
            selected_rank=1
        )

        return rationale.to_markdown()
