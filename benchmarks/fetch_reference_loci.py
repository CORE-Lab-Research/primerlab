"""
Provenance-tracked retrieval of benchmark reference loci from NCBI.

Benchmark sequences must never be hard-coded in source files. Hard-coded
sequences cannot be verified against their claimed accession, do not survive
review, and silently drift from the record they claim to represent.

This script resolves every locus in `loci_spec.yaml` against the live NCBI
record, extracts the requested window from an annotated feature, and writes:

  - reference_loci.fasta   the extracted sequences
  - reference_loci.json    full provenance for every sequence
  - cache/<accession>.gb   the raw GenBank record the extraction came from

The cached GenBank records are what make the extraction reproducible: a
reviewer can re-run the validator against them without network access.

Usage:
    export NCBI_EMAIL="you@institution.edu"   # NCBI policy: identify yourself
    python benchmarks/fetch_reference_loci.py
    python benchmarks/fetch_reference_loci.py --only SARS-CoV-2_N_Gene
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import yaml
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord

BENCH_DIR = Path(__file__).resolve().parent
SPEC_PATH = BENCH_DIR / "loci_spec.yaml"
CACHE_DIR = BENCH_DIR / "cache"
OUT_FASTA = BENCH_DIR / "reference_loci.fasta"
OUT_PROVENANCE = BENCH_DIR / "reference_loci.json"

ENTREZ_TOOL = "primerlab-genomic-benchmark"
# NCBI asks automated clients to identify themselves. Supply your own address
# via NCBI_EMAIL; it is recorded in the provenance file only as a boolean.
ENTREZ_EMAIL = os.environ.get("NCBI_EMAIL", "").strip()


def configure_entrez() -> None:
    Entrez.tool = ENTREZ_TOOL
    if ENTREZ_EMAIL:
        Entrez.email = ENTREZ_EMAIL
    else:
        # Biopython only warns; NCBI throttles anonymous clients harder and may
        # block them. Fine for a one-off run, not for the archival run.
        print(
            "WARNING: NCBI_EMAIL is not set. NCBI policy asks automated clients "
            "to identify themselves. Set it before the final archival run.",
            file=sys.stderr,
        )
    if api_key := os.environ.get("NCBI_API_KEY", "").strip():
        Entrez.api_key = api_key


def fetch_record(accession: str, refresh: bool = False) -> SeqRecord:
    """Fetch a GenBank record, caching the raw text on disk."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cached = CACHE_DIR / f"{accession}.gb"

    if cached.exists() and not refresh:
        return SeqIO.read(cached, "genbank")

    print(f"  fetching {accession} from NCBI ...", flush=True)
    handle = Entrez.efetch(
        db="nuccore", id=accession, rettype="gbwithparts", retmode="text"
    )
    text = handle.read()
    handle.close()
    # NCBI rate limit: 3 requests/second without an API key.
    time.sleep(0.4)

    if not text.lstrip().startswith("LOCUS"):
        raise RuntimeError(f"{accession}: NCBI did not return a GenBank record")

    cached.write_text(text, encoding="utf-8")
    return SeqIO.read(cached, "genbank")


def _qualifier_values(feature: Any, key: str) -> List[str]:
    return [str(v) for v in feature.qualifiers.get(key, [])]


def find_feature(record: SeqRecord, spec: Dict[str, Any]) -> Tuple[Any, str]:
    """
    Locate the annotated feature a locus refers to.

    `match` maps a GenBank qualifier name to a case-insensitive regex. A feature
    matches when every entry in `match` matches one of its qualifier values.
    """
    wanted_types = spec.get("feature_type", ["CDS"])
    if isinstance(wanted_types, str):
        wanted_types = [wanted_types]
    match: Dict[str, str] = spec.get("match", {})

    candidates = []
    for feature in record.features:
        if feature.type not in wanted_types:
            continue
        if all(
            any(re.search(pattern, value, re.IGNORECASE)
                for value in _qualifier_values(feature, qualifier))
            for qualifier, pattern in match.items()
        ):
            candidates.append(feature)

    if not candidates:
        raise LookupError(
            f"no {'/'.join(wanted_types)} feature matching {match} in {record.id}"
        )

    # Several copies of a repeated element (e.g. IS6110) are expected; the spec
    # says which one to take so the choice is recorded rather than incidental.
    copy_index = spec.get("copy_index", 0)
    if copy_index >= len(candidates):
        raise LookupError(
            f"copy_index {copy_index} out of range: {len(candidates)} "
            f"feature(s) matched {match} in {record.id}"
        )
    chosen = candidates[copy_index]
    note = f"{len(candidates)} feature(s) matched; took copy_index {copy_index}"
    return chosen, note


def extract_window(
    record: SeqRecord, feature: Any, spec: Dict[str, Any]
) -> Tuple[str, Dict[str, Any]]:
    """Extract the requested window from a feature, in the feature's own orientation."""
    feature_seq = str(feature.extract(record.seq)).upper()
    length = int(spec["length"])
    offset = spec.get("offset", "center")

    if offset == "center":
        start = max(0, (len(feature_seq) - length) // 2)
    else:
        start = int(offset)

    end = start + length
    if end > len(feature_seq):
        raise ValueError(
            f"window [{start}:{end}] exceeds feature length {len(feature_seq)}"
        )

    subseq = feature_seq[start:end]
    if set(subseq) - set("ACGT"):
        raise ValueError(f"extracted window contains ambiguous bases: {set(subseq)}")

    strand = feature.location.strand
    details = {
        "feature_type": feature.type,
        "feature_location": str(feature.location),
        "feature_strand": "minus" if strand == -1 else "plus",
        "feature_length_nt": len(feature_seq),
        "feature_gene": _qualifier_values(feature, "gene"),
        "feature_product": _qualifier_values(feature, "product"),
        "feature_locus_tag": _qualifier_values(feature, "locus_tag"),
        "window_offset_in_feature": start,
        "window_end_in_feature": end,
    }
    return subseq, details


def build_locus(spec: Dict[str, Any], refresh: bool) -> Dict[str, Any]:
    record = fetch_record(spec["accession"], refresh=refresh)
    feature, match_note = find_feature(record, spec)
    sequence, details = extract_window(record, feature, spec)

    gc = sum(sequence.count(b) for b in "GC") / len(sequence) * 100.0
    return {
        "id": spec["id"],
        "accession_requested": spec["accession"],
        "accession_retrieved": record.id,
        "record_description": record.description,
        "record_length_nt": len(record.seq),
        "organism": record.annotations.get("organism", spec.get("organism", "")),
        "category": spec.get("category", ""),
        "gene_label": spec.get("gene", ""),
        "match_note": match_note,
        "sequence": sequence,
        "length_nt": len(sequence),
        "gc_pct": round(gc, 2),
        "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "entrez_email_provided": bool(ENTREZ_EMAIL),
        **details,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", action="append", help="restrict to these locus ids")
    parser.add_argument("--refresh", action="store_true",
                        help="re-download records instead of using the cache")
    parser.add_argument("--spec", type=Path, default=SPEC_PATH,
                        help="locus specification to resolve")
    parser.add_argument("--out-prefix", default=None,
                        help="basename for the FASTA/JSON outputs "
                             "(default: derived from the spec name)")
    args = parser.parse_args()

    spec_path: Path = args.spec
    prefix = args.out_prefix or (
        "reference_loci" if spec_path == SPEC_PATH
        else spec_path.stem.replace("_spec", "")
    )
    out_fasta = BENCH_DIR / f"{prefix}.fasta"
    out_provenance = BENCH_DIR / f"{prefix}.json"

    configure_entrez()
    specs = yaml.safe_load(spec_path.read_text(encoding="utf-8"))["loci"]
    if args.only:
        wanted = set(args.only)
        specs = [s for s in specs if s["id"] in wanted]

    resolved: List[Dict[str, Any]] = []
    failures: List[Tuple[str, str]] = []

    for spec in specs:
        print(f"[{spec['id']}]", flush=True)
        try:
            resolved.append(build_locus(spec, refresh=args.refresh))
        except Exception as exc:  # reported, never silently defaulted
            failures.append((spec["id"], f"{type(exc).__name__}: {exc}"))
            print(f"  FAILED  {type(exc).__name__}: {exc}", file=sys.stderr)

    if resolved:
        with out_fasta.open("w", encoding="utf-8", newline="\n") as fh:
            for locus in resolved:
                fh.write(
                    f">{locus['id']} {locus['accession_retrieved']} "
                    f"{locus['feature_location']} len={locus['length_nt']}\n"
                )
                seq = locus["sequence"]
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")

        out_provenance.write_text(
            json.dumps(
                {
                    "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    "entrez_tool": ENTREZ_TOOL,
                    "spec_path": spec_path.name,
                    "spec_sha256": hashlib.sha256(
                        spec_path.read_bytes()).hexdigest(),
                    "resolved_count": len(resolved),
                    "failed_count": len(failures),
                    "failures": [{"id": i, "error": e} for i, e in failures],
                    "loci": resolved,
                },
                indent=2,
            ),
            encoding="utf-8",
            newline="\n",
        )

    print(f"\nresolved {len(resolved)} / {len(specs)} loci")
    if failures:
        print(f"{len(failures)} failure(s):")
        for locus_id, error in failures:
            print(f"  {locus_id}: {error}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
