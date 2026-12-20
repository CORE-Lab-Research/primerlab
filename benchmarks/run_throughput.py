"""
Throughput benchmark on the verified reference loci.

The superseded benchmark measured throughput over 100 sequences produced by
`random.choices` with a GC bias. Random sequence has no repeats, no homopolymer
tracts and no low-complexity regions, so a 100% design rate on it says little
about real targets. This version runs the same measurement over the verified
loci, and reports the machine it ran on so the number can be compared.

Two passes are timed: a cold pass with the thermodynamic caches cleared, and a
warm pass over the same loci. The ratio isolates the benefit of memoising
repeated Tm and dG calculations.

Outputs results/throughput.json.

Usage:
    python benchmarks/validate_loci.py && python benchmarks/run_throughput.py
"""

from __future__ import annotations

import argparse
import json
import platform
import statistics
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

from primerlab.core.cache import clear_caches, get_cache_stats
from primerlab.core.reranking import RerankingEngine
from primerlab.core.tools.primer3_wrapper import Primer3Wrapper

BENCH_DIR = Path(__file__).resolve().parent
PROVENANCE = BENCH_DIR / "reference_loci.json"
RESULTS_DIR = BENCH_DIR / "results"

CONFIG: Dict[str, Any] = {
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
    "qc": {"mode": "standard", "ranking_mode": "quality"},
}


def timed_pass(
    wrapper: Primer3Wrapper, engine: RerankingEngine, loci: List[Dict[str, Any]]
) -> Dict[str, Any]:
    per_locus_ms: List[float] = []
    designed = 0
    candidates = 0
    failures: List[str] = []

    started_all = time.perf_counter()
    for locus in loci:
        started = time.perf_counter()
        try:
            raw = wrapper.design_primers(locus["sequence"], CONFIG)
            ranked = engine.rank_candidates(raw)
            best, _ = engine.select_best(raw)
            candidates += len(ranked)
            if best is not None:
                designed += 1
            else:
                failures.append(locus["id"])
        except Exception as exc:
            # Recorded, never swallowed: a silent `except: pass` is how a
            # failure rate turns into a 100% success rate.
            failures.append(f"{locus['id']}: {type(exc).__name__}: {exc}")
        per_locus_ms.append((time.perf_counter() - started) * 1000.0)
    total_s = time.perf_counter() - started_all

    return {
        "loci": len(loci),
        "designed": designed,
        "design_rate_pct": round(100.0 * designed / len(loci), 1),
        "candidates_screened": candidates,
        "total_seconds": round(total_s, 3),
        "mean_ms_per_locus": round(statistics.mean(per_locus_ms), 2),
        "median_ms_per_locus": round(statistics.median(per_locus_ms), 2),
        "assays_per_second": round(len(loci) / total_s, 1),
        "failures": failures,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provenance", type=Path, default=PROVENANCE)
    parser.add_argument("--out", default="throughput")
    args = parser.parse_args()

    if not args.provenance.exists():
        print("run fetch_reference_loci.py first", file=sys.stderr)
        return 2

    loci = json.loads(args.provenance.read_text(encoding="utf-8"))["loci"]
    wrapper = Primer3Wrapper()
    engine = RerankingEngine(CONFIG)

    clear_caches()
    cold = timed_pass(wrapper, engine, loci)
    warm = timed_pass(wrapper, engine, loci)

    speedup = cold["mean_ms_per_locus"] / warm["mean_ms_per_locus"]
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "processor": platform.processor() or platform.machine(),
            "threads_used": 1,
        },
        "cold_pass": cold,
        "warm_pass": warm,
        "cache_speedup_factor": round(speedup, 2),
        "cache_stats_after": get_cache_stats(),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / f"{args.out}.json"
    out.write_text(json.dumps(report, indent=2), encoding="utf-8", newline="\n")

    print(f"loci                 : {cold['loci']}")
    print(f"design rate          : {cold['design_rate_pct']}%")
    print(f"cold  : {cold['total_seconds']}s  "
          f"{cold['mean_ms_per_locus']} ms/locus  {cold['assays_per_second']} assays/s")
    print(f"warm  : {warm['total_seconds']}s  "
          f"{warm['mean_ms_per_locus']} ms/locus  {warm['assays_per_second']} assays/s")
    print(f"cache speedup        : {speedup:.2f}x")
    if cold["failures"]:
        print(f"failures: {cold['failures']}")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
