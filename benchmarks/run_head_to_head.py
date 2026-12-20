"""
Head-to-head comparison on the verified reference loci.

Three selections are compared on exactly the same Primer3 candidate set:

  naive    Primer3's own rank-0 pair, the pair a penalty-minimising pipeline
           returns by default
  penalty  PrimerLab with ranking_mode="penalty": QC filtering only, Primer3's
           order preserved among survivors (the pre-1.3 behaviour)
  quality  PrimerLab with ranking_mode="quality": the composite quality score
           decides the order

The earlier version of this comparison took its "naive" pair from the already
sorted list, so it compared a selection against itself, and read the thermo-
dynamic fields from the wrong nesting level, so every reported dG was 0.0.
Both are fixed here: the naive pair is located by its original Primer3 index,
and dG values are read from qc_details with no silent default.

Usage:
    python benchmarks/validate_loci.py && python benchmarks/run_head_to_head.py
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

from primerlab.core.reranking import RerankingEngine
from primerlab.core.tools.primer3_wrapper import Primer3Wrapper

BENCH_DIR = Path(__file__).resolve().parent
PROVENANCE = BENCH_DIR / "reference_loci.json"
RESULTS_DIR = BENCH_DIR / "results"

BASE_CONFIG: Dict[str, Any] = {
    "workflow": "pcr",
    "parameters": {
        "num_candidates": 30,
        "primer_size": {"min": 18, "opt": 20, "max": 25},
        "tm": {"min": 57.0, "opt": 60.0, "max": 63.0},
        "product_size_range": [[80, 250]],
        "thermodynamics": {
            "salt_monovalent": 50.0,
            "salt_divalent": 1.5,
            "dntp_conc": 0.6,
            "dna_conc": 50.0,
            "tm_method": "santalucia",
            "salt_corrections": "owczarzy",
        },
    },
    "qc": {"mode": "standard"},
}


def config_for(ranking_mode: str) -> Dict[str, Any]:
    config = json.loads(json.dumps(BASE_CONFIG))
    config["qc"]["ranking_mode"] = ranking_mode
    return config


def thermo(candidate: Dict[str, Any], field: str) -> float:
    """Read a thermodynamic field, failing loudly if the engine stopped emitting it."""
    details = candidate["qc_details"]
    if field not in details:
        raise KeyError(f"{field} missing from qc_details; available: {sorted(details)}")
    return float(details[field])


def summarise(candidate: Dict[str, Any], prefix: str) -> Dict[str, Any]:
    return {
        f"{prefix}_index": candidate["index"],
        f"{prefix}_score": candidate["quality_score"],
        f"{prefix}_passes_qc": candidate["passes_qc"],
        f"{prefix}_primer3_penalty": round(candidate["primer3_penalty"], 4),
        f"{prefix}_hairpin_fwd_dg": round(thermo(candidate, "hairpin_fwd_dg"), 2),
        f"{prefix}_homodimer_fwd_dg": round(thermo(candidate, "homodimer_fwd_dg"), 2),
        f"{prefix}_heterodimer_dg": round(thermo(candidate, "heterodimer_dg"), 2),
        f"{prefix}_product_size": candidate.get("product_size"),
    }


def paired_stats(gains: List[int]) -> Dict[str, Any]:
    """Wilcoxon signed-rank on the paired score differences, with effect size."""
    nonzero = [g for g in gains if g != 0]
    report: Dict[str, Any] = {
        "n_pairs": len(gains),
        "n_nonzero": len(nonzero),
        "median_gain": statistics.median(gains),
        "mean_gain": round(statistics.mean(gains), 3),
    }
    if len(nonzero) < 2:
        report["note"] = "too few non-zero differences for a signed-rank test"
        return report
    try:
        from scipy.stats import wilcoxon
    except ImportError:
        report["note"] = "scipy not installed; test skipped"
        return report
    stat, pvalue = wilcoxon(nonzero, alternative="greater")
    # Matched-pairs rank-biserial correlation.
    n = len(nonzero)
    total_rank = n * (n + 1) / 2
    report["wilcoxon_W"] = float(stat)
    report["p_value_one_sided"] = float(pvalue)
    report["rank_biserial_r"] = round(float(2 * stat / total_rank - 1), 3)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provenance", type=Path, default=PROVENANCE,
                        help="locus provenance file to benchmark")
    parser.add_argument("--out", default="head_to_head",
                        help="basename for the result files")
    args = parser.parse_args()

    if not args.provenance.exists():
        print("run fetch_reference_loci.py first", file=sys.stderr)
        return 2

    loci = json.loads(args.provenance.read_text(encoding="utf-8"))["loci"]
    wrapper = Primer3Wrapper()
    quality_engine = RerankingEngine(config_for("quality"))
    penalty_engine = RerankingEngine(config_for("penalty"))

    rows: List[Dict[str, Any]] = []
    skipped: List[str] = []

    for locus in loci:
        sequence = locus["sequence"]
        started = time.perf_counter()
        raw = wrapper.design_primers(sequence, BASE_CONFIG)
        primer3_ms = (time.perf_counter() - started) * 1000.0

        started = time.perf_counter()
        quality_ranked = quality_engine.rank_candidates(raw)
        rerank_ms = (time.perf_counter() - started) * 1000.0
        penalty_ranked = penalty_engine.rank_candidates(raw)

        if not quality_ranked:
            skipped.append(locus["id"])
            continue

        naive = next((c for c in quality_ranked if c["index"] == 0), None)
        if naive is None:
            skipped.append(locus["id"])
            continue

        best_quality = quality_ranked[0]
        best_penalty = penalty_ranked[0]
        passing = [c for c in quality_ranked if c["passes_qc"]]

        row: Dict[str, Any] = {
            "locus_id": locus["id"],
            "accession": locus["accession_retrieved"],
            "category": locus["category"],
            "gene": locus["gene_label"],
            "length_bp": locus["length_nt"],
            "gc_pct": locus["gc_pct"],
            "candidates_screened": len(quality_ranked),
            "candidates_passing_qc": len(passing),
            "qc_rejection_rate_pct": round(
                100.0 * (len(quality_ranked) - len(passing)) / len(quality_ranked), 1
            ),
            "primer3_time_ms": round(primer3_ms, 2),
            "rerank_time_ms": round(rerank_ms, 2),
        }
        row.update(summarise(naive, "naive"))
        row.update(summarise(best_penalty, "penalty"))
        row.update(summarise(best_quality, "quality"))
        row["quality_gain_vs_naive"] = best_quality["quality_score"] - naive["quality_score"]
        row["quality_gain_vs_penalty"] = (
            best_quality["quality_score"] - best_penalty["quality_score"]
        )
        row["selection_changed_vs_naive"] = best_quality["index"] != naive["index"]
        row["selection_changed_vs_penalty"] = best_quality["index"] != best_penalty["index"]
        rows.append(row)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = RESULTS_DIR / f"{args.out}.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    gains = [r["quality_gain_vs_naive"] for r in rows]
    changed = sum(r["selection_changed_vs_naive"] for r in rows)
    rejects = [r["qc_rejection_rate_pct"] for r in rows]

    print(f"loci evaluated            : {len(rows)}  (skipped {len(skipped)})")
    print(f"QC rejection rate         : median {statistics.median(rejects):.1f}%  "
          f"max {max(rejects):.1f}%  loci with any rejection "
          f"{sum(1 for r in rejects if r > 0)}/{len(rows)}")
    print(f"selection changed vs naive: {changed}/{len(rows)}")
    print(f"quality gain vs naive     : median {statistics.median(gains):.1f}  "
          f"mean {statistics.mean(gains):.2f}  max {max(gains)}")
    print(f"gain > 0 in               : {sum(1 for g in gains if g > 0)}/{len(rows)} loci")
    stats_naive = paired_stats(gains)
    stats_penalty = paired_stats([r["quality_gain_vs_penalty"] for r in rows])
    out_json = RESULTS_DIR / f"{args.out}_stats.json"
    out_json.write_text(
        json.dumps(
            {
                "provenance": args.provenance.name,
                "loci": len(rows),
                "qc_rejection": {
                    "median_pct": statistics.median(rejects),
                    "max_pct": max(rejects),
                    "loci_with_any_rejection": sum(1 for r in rejects if r > 0),
                },
                "selection_changed_vs_naive": changed,
                "selection_changed_vs_penalty": sum(
                    r["selection_changed_vs_penalty"] for r in rows),
                "vs_naive": stats_naive,
                "vs_penalty_mode": stats_penalty,
            },
            indent=2,
        ),
        encoding="utf-8",
        newline="\n",
    )
    print(f"vs naive   : {stats_naive}")
    print(f"vs penalty : {stats_penalty}")
    print(f"\nwrote {out_csv}")
    print(f"wrote {out_json}")
    if skipped:
        print(f"skipped: {', '.join(skipped)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
