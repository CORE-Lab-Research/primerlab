"""
Quality gate for the benchmark reference loci.

Run this before any benchmark. It is the check that would have caught the
problems in the previous benchmark set: a sequence labelled as one organism
that belonged to another, a target built from a tandem-duplicated block, and
two loci carrying byte-identical sequences.

Checks performed:
  1. round-trip   every sequence really occurs in the cached NCBI record it
                  claims, on the strand the provenance file records
  2. composition  only A/C/G/T
  3. complexity   distinct k-mer ratio above a floor, catching tandem repeats
                  and other low-complexity constructs
  4. uniqueness   no two loci share a sequence
  5. integrity    recorded sha256, length and GC match the sequence

Exit status is non-zero when any check fails, so it can gate a benchmark run.

Usage:
    python benchmarks/validate_loci.py
    python benchmarks/validate_loci.py --min-unique-kmer-ratio 0.97
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict, List

from Bio import SeqIO
from Bio.Seq import Seq

BENCH_DIR = Path(__file__).resolve().parent
CACHE_DIR = BENCH_DIR / "cache"
PROVENANCE = BENCH_DIR / "reference_loci.json"


def kmer_ratio(sequence: str, k: int = 25) -> float:
    if len(sequence) < k:
        return 1.0
    total = len(sequence) - k + 1
    return len({sequence[i:i + k] for i in range(total)}) / total


def validate(min_ratio: float, k: int, provenance: Path = PROVENANCE) -> int:
    if not provenance.exists():
        print(f"missing {provenance}; run fetch_reference_loci.py first", file=sys.stderr)
        return 2

    data = json.loads(provenance.read_text(encoding="utf-8"))
    loci: List[Dict[str, Any]] = data["loci"]
    failures: List[str] = []

    record_cache: Dict[str, str] = {}

    def record_text(accession: str) -> str:
        if accession not in record_cache:
            path = CACHE_DIR / f"{accession}.gb"
            if not path.exists():
                # provenance stores the retrieved accession; the cache is keyed
                # by the requested one, so fall back to a scan
                matches = list(CACHE_DIR.glob("*.gb"))
                found = next(
                    (m for m in matches if SeqIO.read(m, "genbank").id == accession),
                    None,
                )
                if found is None:
                    raise FileNotFoundError(f"no cached record for {accession}")
                path = found
            record_cache[accession] = str(SeqIO.read(path, "genbank").seq).upper()
        return record_cache[accession]

    by_sequence: Dict[str, List[str]] = collections.defaultdict(list)

    for locus in loci:
        locus_id = locus["id"]
        sequence = locus["sequence"].upper()
        by_sequence[sequence].append(locus_id)

        # 2. composition
        bad = set(sequence) - set("ACGT")
        if bad:
            failures.append(f"{locus_id}: non-ACGT bases {sorted(bad)}")

        # 3. complexity
        ratio = kmer_ratio(sequence, k)
        if ratio < min_ratio:
            failures.append(
                f"{locus_id}: distinct {k}-mer ratio {ratio:.2f} < {min_ratio:.2f} "
                f"(low complexity or tandem-duplicated)"
            )

        # 5. integrity
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        if digest != locus["sha256"]:
            failures.append(f"{locus_id}: sha256 mismatch")
        if len(sequence) != locus["length_nt"]:
            failures.append(f"{locus_id}: recorded length {locus['length_nt']} != {len(sequence)}")
        gc = sum(sequence.count(b) for b in "GC") / len(sequence) * 100.0
        if abs(gc - locus["gc_pct"]) > 0.01:
            failures.append(f"{locus_id}: recorded GC {locus['gc_pct']} != {gc:.2f}")

        # 1. round-trip against the record it claims
        try:
            genome = record_text(locus["accession_retrieved"])
        except FileNotFoundError as exc:
            failures.append(f"{locus_id}: {exc}")
            continue

        forward = sequence in genome
        reverse = str(Seq(sequence).reverse_complement()) in genome
        if not (forward or reverse):
            failures.append(
                f"{locus_id}: sequence NOT found in {locus['accession_retrieved']} "
                f"on either strand -- it does not come from the record it claims"
            )
        else:
            observed = "plus" if forward else "minus"
            if observed != locus["feature_strand"]:
                failures.append(
                    f"{locus_id}: found on {observed} strand but provenance "
                    f"records {locus['feature_strand']}"
                )

    # 4. uniqueness
    for sequence, ids in by_sequence.items():
        if len(ids) > 1:
            failures.append(f"duplicate sequence shared by: {', '.join(ids)}")

    lengths = [l["length_nt"] for l in loci]
    gcs = [l["gc_pct"] for l in loci]
    print(f"loci              : {len(loci)}")
    print(f"length nt         : min {min(lengths)}  max {max(lengths)}")
    print(f"GC %              : min {min(gcs):.1f}  max {max(gcs):.1f}")
    print(f"distinct sequences: {len(by_sequence)}")
    print(f"accessions        : {len({l['accession_retrieved'] for l in loci})}")
    print(f"categories        : {len({l['category'] for l in loci})}")

    if failures:
        print(f"\nFAILED ({len(failures)} problem(s)):")
        for failure in failures:
            print(f"  - {failure}")
        return 1

    print("\nall checks passed")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--min-unique-kmer-ratio", type=float, default=0.95)
    parser.add_argument("--kmer", type=int, default=25)
    parser.add_argument("--provenance", type=Path, default=PROVENANCE,
                        help="provenance file to validate")
    args = parser.parse_args()
    return validate(args.min_unique_kmer_ratio, args.kmer, args.provenance)


if __name__ == "__main__":
    raise SystemExit(main())
