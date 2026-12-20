"""
Build the expanded scale-benchmark locus set from already-cached NCBI records.

The curated set in `loci_spec.yaml` is small on purpose: every entry is a locus
a diagnostic assay would actually target. Statistical statements about the
re-ranking engine need more than that, so this script draws a larger set from
the same cached records under explicit, reproducible inclusion criteria.

It writes a specification, not sequences. `fetch_reference_loci.py` resolves it
and `validate_loci.py` gates it, exactly as for the curated set, so the
expanded loci carry the same provenance and pass the same checks.

Inclusion criteria, applied to every annotated CDS in the cached records:
  - carries a locus_tag, which gives each entry a stable, unique key
  - at least MIN_FEATURE_NT long, so a 300 nt window fits with margin
  - the centred 300 nt window contains only A/C/G/T
  - that window has a distinct 25-mer ratio of at least 0.95

Selection is stratified by record and capped, so that bacterial genomes with
thousands of genes do not swamp the viral records. Ordering is by locus_tag and
sampling uses a fixed seed, so the set is identical on every run.

Usage:
    python benchmarks/expand_loci.py --target 150
    python benchmarks/fetch_reference_loci.py --spec benchmarks/loci_expanded_spec.yaml
    python benchmarks/validate_loci.py --provenance benchmarks/loci_expanded.json
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path
from typing import Any, Dict, List

import yaml
from Bio import SeqIO

BENCH_DIR = Path(__file__).resolve().parent
CACHE_DIR = BENCH_DIR / "cache"
CURATED_SPEC = BENCH_DIR / "loci_spec.yaml"
OUT_SPEC = BENCH_DIR / "loci_expanded_spec.yaml"

WINDOW_NT = 300
MIN_FEATURE_NT = 400
MIN_KMER_RATIO = 0.95
KMER = 25
SEED = 20260101

# Category labels carried over from the curated set, keyed by accession.
CATEGORY_BY_ACCESSION: Dict[str, str] = {}


def kmer_ratio(sequence: str, k: int = KMER) -> float:
    if len(sequence) < k:
        return 1.0
    total = len(sequence) - k + 1
    return len({sequence[i:i + k] for i in range(total)}) / total


def load_categories() -> None:
    spec = yaml.safe_load(CURATED_SPEC.read_text(encoding="utf-8"))
    for entry in spec["loci"]:
        CATEGORY_BY_ACCESSION.setdefault(entry["accession"], entry.get("category", ""))


def candidates_from(record: Any) -> List[Dict[str, Any]]:
    """Every CDS in a record that satisfies the inclusion criteria."""
    found: List[Dict[str, Any]] = []
    seen_tags: set = set()
    seen_windows: set = set()
    for feature in record.features:
        if feature.type != "CDS":
            continue
        locus_tags = feature.qualifiers.get("locus_tag", [])
        if not locus_tags:
            continue
        # Spliced CDS features are joins of several exons. Their coding sequence
        # crosses splice junctions, so it does not occur contiguously in the
        # record and a primer pair designed on it would not bind the template.
        if len(feature.location.parts) > 1:
            continue
        # A locus_tag can be carried by more than one CDS (ribosomal
        # frameshifts, alternative products); keep one entry per tag so the
        # generated ids stay unique.
        if locus_tags[0] in seen_tags:
            continue
        if len(feature) < MIN_FEATURE_NT:
            continue
        try:
            coding = str(feature.extract(record.seq)).upper()
        except Exception:
            continue
        if len(coding) < MIN_FEATURE_NT:
            continue
        start = (len(coding) - WINDOW_NT) // 2
        window = coding[start:start + WINDOW_NT]
        if len(window) != WINDOW_NT:
            continue
        if set(window) - set("ACGT"):
            continue
        if kmer_ratio(window) < MIN_KMER_RATIO:
            continue
        # Repeat families (EBV BWRF1, for one) yield byte-identical windows
        # from distinct locus_tags; one copy is enough.
        if window in seen_windows:
            continue
        seen_tags.add(locus_tags[0])
        seen_windows.add(window)
        found.append({
            "locus_tag": locus_tags[0],
            "gene": (feature.qualifiers.get("gene") or [""])[0],
            "product": (feature.qualifiers.get("product") or [""])[0],
        })
    found.sort(key=lambda c: c["locus_tag"])
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, default=150,
                        help="approximate number of loci to select")
    args = parser.parse_args()

    load_categories()
    records = sorted(CACHE_DIR.glob("*.gb"))
    if not records:
        print("no cached records; run fetch_reference_loci.py first")
        return 2

    pools: Dict[str, Dict[str, Any]] = {}
    for path in records:
        record = SeqIO.read(path, "genbank")
        pool = candidates_from(record)
        if pool:
            pools[record.id] = {
                "organism": record.annotations.get("organism", ""),
                "candidates": pool,
            }

    # Even allocation across records, with the remainder going to the records
    # that can supply it, so small viral genomes stay represented.
    per_record = max(1, args.target // len(pools))
    rng = random.Random(SEED)
    selected: List[Dict[str, Any]] = []

    for accession in sorted(pools):
        pool = pools[accession]["candidates"]
        take = min(per_record, len(pool))
        for candidate in rng.sample(pool, take):
            selected.append({
                "id": f"{accession}_{candidate['locus_tag']}",
                "accession": accession,
                "category": CATEGORY_BY_ACCESSION.get(accession, "Expanded"),
                "organism": pools[accession]["organism"],
                "gene": candidate["gene"] or candidate["product"][:60],
                "feature_type": "CDS",
                "match": {"locus_tag": f"^{candidate['locus_tag']}$"},
                "length": WINDOW_NT,
            })

    # Top up from the deepest pools if the even split fell short.
    shortfall = args.target - len(selected)
    if shortfall > 0:
        chosen_tags = {entry["match"]["locus_tag"] for entry in selected}
        extras: List[Dict[str, Any]] = []
        for accession in sorted(pools, key=lambda a: -len(pools[a]["candidates"])):
            for candidate in pools[accession]["candidates"]:
                key = f"^{candidate['locus_tag']}$"
                if key in chosen_tags:
                    continue
                extras.append((accession, candidate))
        rng.shuffle(extras)
        for accession, candidate in extras[:shortfall]:
            selected.append({
                "id": f"{accession}_{candidate['locus_tag']}",
                "accession": accession,
                "category": CATEGORY_BY_ACCESSION.get(accession, "Expanded"),
                "organism": pools[accession]["organism"],
                "gene": candidate["gene"] or candidate["product"][:60],
                "feature_type": "CDS",
                "match": {"locus_tag": f"^{candidate['locus_tag']}$"},
                "length": WINDOW_NT,
            })

    selected.sort(key=lambda entry: entry["id"])

    header = (
        "# Expanded scale-benchmark loci -- GENERATED, do not edit by hand.\n"
        "# Produced by expand_loci.py from the cached NCBI records.\n"
        f"# Criteria: CDS with locus_tag, >= {MIN_FEATURE_NT} nt, centred "
        f"{WINDOW_NT} nt window, A/C/G/T only, distinct {KMER}-mer ratio "
        f">= {MIN_KMER_RATIO}.\n"
        f"# Stratified by record, seed {SEED}.\n\n"
    )
    OUT_SPEC.write_text(
        header + yaml.safe_dump({"loci": selected}, sort_keys=False, width=100),
        encoding="utf-8",
        newline="\n",
    )

    print(f"records with usable CDS : {len(pools)}")
    print(f"selected loci           : {len(selected)}")
    print(f"per record (even split) : {per_record}")
    print(f"wrote {OUT_SPEC}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
