"""
RAA/RPA exo-probe placement benchmark on the verified reference loci.

For each locus the 300 nt window is treated as the amplicon and the engine is
asked to place a TwistAmp-compliant exo-probe inside it: a 46-52 nt oligo with
a THF abasic site at least 30 nt from the 5' end, at least 15 nt of sequence
downstream of it, and a fluorophore/quencher pair separated by no more than 5
intervening nucleotides.

The flanking primers are taken as 32 nt, the midpoint of the 30-35 nt range
recombinase assays require. The superseded benchmark assumed 25 nt primers,
which is a PCR primer length and leaves the probe more room than an RAA assay
actually has.

Outputs results/raa_probes.csv.

Usage:
    python benchmarks/validate_loci.py && python benchmarks/run_raa_probes.py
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

from primerlab.workflows.raa.probe import find_exo_probe

BENCH_DIR = Path(__file__).resolve().parent
PROVENANCE = BENCH_DIR / "reference_loci.json"
RESULTS_DIR = BENCH_DIR / "results"

# Flanking RAA primer length (nt). Recombinase assays use 30-35 nt primers;
# 32 is the midpoint and is what the probe search must work around.
RAA_PRIMER_LEN = 32

RAA_CONFIG: Dict[str, Any] = {
    "parameters": {
        "probe": {
            "type": "exo",
            "min_size": 46,
            "max_size": 52,
            "min_tm": 45.0,
            "max_tm": 80.0,
            "thf_upstream_min": 30,
            "thf_upstream_max": 38,
            "thf_downstream_min": 15,
            "labels": {
                "fluorophore": "FAM",
                "quencher": "BHQ1",
                "abasic": "THF",
                "blocker": "C3-spacer",
            },
        },
        # Isothermal buffer: high magnesium, concentrated oligos (TwistAmp).
        "thermodynamics": {
            "salt_monovalent": 50.0,
            "salt_divalent": 14.0,
            "dntp_conc": 0.8,
            "dna_conc": 480.0,
            "tm_method": "santalucia",
            "salt_corrections": "owczarzy",
        },
    }
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provenance", type=Path, default=PROVENANCE)
    parser.add_argument("--out", default="raa_probes")
    args = parser.parse_args()

    if not args.provenance.exists():
        print("run fetch_reference_loci.py first", file=sys.stderr)
        return 2

    loci = json.loads(args.provenance.read_text(encoding="utf-8"))["loci"]
    rows: List[Dict[str, Any]] = []

    for locus in loci:
        started = time.perf_counter()
        probe = find_exo_probe(
            locus["sequence"],
            fwd_len=RAA_PRIMER_LEN,
            rev_len=RAA_PRIMER_LEN,
            config=RAA_CONFIG,
        )
        runtime_ms = (time.perf_counter() - started) * 1000.0

        row: Dict[str, Any] = {
            "locus_id": locus["id"],
            "accession": locus["accession_retrieved"],
            "category": locus["category"],
            "gene": locus["gene_label"],
            "amplicon_gc_pct": locus["gc_pct"],
            "probe_designed": probe is not None,
            "runtime_ms": round(runtime_ms, 2),
        }
        if probe is not None:
            row.update({
                "probe_length_nt": probe.length,
                "probe_tm_c": round(probe.tm, 1),
                "probe_gc_pct": round(probe.gc, 1),
                "thf_index_5prime": probe.thf_index,
                "label_mismatches": probe.probe_label_mismatches,
                "twistamp_compliant": probe.probe_compliant,
            })
        else:
            row.update({
                "probe_length_nt": None,
                "probe_tm_c": None,
                "probe_gc_pct": None,
                "thf_index_5prime": None,
                "label_mismatches": None,
                "twistamp_compliant": False,
            })
        rows.append(row)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = RESULTS_DIR / f"{args.out}.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    designed = [r for r in rows if r["probe_designed"]]
    compliant = [r for r in designed if r["twistamp_compliant"]]
    mismatch_free = [r for r in designed if r["label_mismatches"] == 0]

    print(f"loci                 : {len(rows)}")
    print(f"probe designed       : {len(designed)}/{len(rows)}")
    print(f"TwistAmp compliant   : {len(compliant)}/{len(rows)}")
    print(f"no label substitution: {len(mismatch_free)}/{len(designed) or 1}")
    if designed:
        tms = [r["probe_tm_c"] for r in designed]
        thf = [r["thf_index_5prime"] for r in designed]
        times = [r["runtime_ms"] for r in rows]
        print(f"probe Tm C           : median {statistics.median(tms):.1f}  "
              f"min {min(tms):.1f}  max {max(tms):.1f}")
        print(f"THF position (nt)    : min {min(thf)}  max {max(thf)}")
        print(f"runtime ms           : median {statistics.median(times):.2f}  "
              f"max {max(times):.2f}")
    failed = [r["locus_id"] for r in rows if not r["probe_designed"]]
    if failed:
        print(f"\nno probe found for   : {', '.join(failed)}")
    print(f"\nwrote {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
