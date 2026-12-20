"""
Capability comparison against PrimedRPA (Higgins et al., 2019) for exo-probe design.

PrimedRPA selects RPA primer/probe sets and screens each candidate probe for
*labelability*: its `RunFluroProbeAnalysis` returns a boolean indicating that a
thymine exists in the middle 45-75% of the probe with another thymine two or
three bases further on, so a fluorophore and quencher could be attached. The
probe is then exported as a raw sequence, and the paper states the user chooses
where to insert the fluorophore, dSpacer and quencher.

PrimerLab instead solves for the placement: it searches coordinate triplets
(fluorophore, THF, quencher) against the TwistAmp spatial constraints and emits
a labelled sequence, or reports that no compliant placement exists.

This script quantifies the gap between the two, on PrimedRPA's own output:

  1. how often a compliant placement exists at all, and
  2. how often the first site PrimedRPA's acceptance rule finds is compliant.

(2) matters because that site is the one a user following the tool's own
heuristic would pick.

PrimedRPA is run separately; it needs pinned dependencies (it calls the pandas
`DataFrame.append` method removed in pandas 2.0). Record the exact versions
used in the manuscript rather than describing the tool as broken: dependency
drift affects every piece of six-year-old scientific software.

    mamba create -n primedrpa-pinned -c bioconda -c conda-forge \\
        primedrpa "python=3.9" "pandas<2" "numpy<2"
    PrimedRPA --RunID <id> --InputFile <locus>.fasta --InputFileType SS \\
        --ProbeRequired EXO --ProbeLength 48 --PrimerLength 32 \\
        --AmpliconSizeLimit 250 --MaxSets 5

The published comparison uses PrimedRPA 1.0.3 at its default filters, which is
how a user would run it. Record the exact command with --parameters so the
provenance file states what was run rather than what was intended.

The dimerisation filter needs care in the write-up. At the default of 40,
PrimedRPA returns no primer/probe set at all for several of the loci tested,
across both GC extremes. That is NOT a probe-design limitation and must not be
presented as one: hundreds of 48-mer windows in those same loci pass
PrimedRPA's own probe rule, and raising only the dimerisation tolerance to 60,
every other filter at its default, yields 678 to 4680 sets for each of them. The default is simply a strict primer-level filter.

Usage:
    python benchmarks/compare_primedrpa.py <RunID>_Output_Sets.csv [...]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

RESULTS_DIR = Path(__file__).resolve().parent / "results"

# TwistAmp exo-probe geometry (TwistDx assay design manual).
THF_MIN_FROM_5PRIME = 30        # cleaved 5' fragment must stay primer-competent
MIN_DOWNSTREAM_OF_THF = 15      # substrate for exonuclease III / endonuclease IV
MAX_INTERVENING = 5             # fluorophore-quencher separation for quenching


def primedrpa_first_label_site(sequence: str) -> Optional[Tuple[int, int]]:
    """PrimedRPA's own acceptance rule, as implemented in RunFluroProbeAnalysis.

    Scans the middle 45-75% of the probe for a thymine with a second thymine
    three or four positions along, and stops at the first hit.
    """
    low = int(len(sequence) * 0.45)
    high = int(len(sequence) * 0.75)
    for index, base in enumerate(sequence):
        position = index + 1
        if position + 3 >= len(sequence):
            break
        if low < position < high and base == "T":
            if index + 3 < len(sequence) and sequence[index + 3] == "T":
                return index, index + 3
            if index + 4 < len(sequence) and sequence[index + 4] == "T":
                return index, index + 4
    return None


def compliant_placements(sequence: str) -> List[Tuple[int, int, int]]:
    """Every (fluorophore, THF, quencher) triplet satisfying TwistAmp geometry."""
    length = len(sequence)
    found: List[Tuple[int, int, int]] = []
    for fluor in range(length):
        if sequence[fluor] != "T":
            continue
        for quench in range(fluor + 2, min(fluor + MAX_INTERVENING + 2, length)):
            if sequence[quench] != "T":
                continue
            for thf in range(fluor + 1, quench):
                if thf >= THF_MIN_FROM_5PRIME and (length - thf - 1) >= MIN_DOWNSTREAM_OF_THF:
                    found.append((fluor, thf, quench))
    return found


def analyse(csv_path: Path) -> Dict[str, Any]:
    rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
    if not rows:
        raise ValueError(f"{csv_path} contains no probe sets")

    # PrimedRPA enumerates primer/probe combinations, so one probe sequence can
    # appear in many sets. Placement is a property of the probe, so count each
    # distinct probe once; otherwise the percentages track how many primer
    # pairings a probe happened to be offered with.
    sets_returned = len(rows)
    probes = sorted({r["Probe (P)"].strip().upper() for r in rows})
    total = len(probes)
    has_compliant = 0
    naive_compliant = 0
    naive_missing = 0
    thf_positions: List[int] = []

    for sequence in probes:
        if compliant_placements(sequence):
            has_compliant += 1

        site = primedrpa_first_label_site(sequence)
        if site is None:
            naive_missing += 1
            continue
        fluor, quench = site
        thf = (fluor + quench) // 2
        thf_positions.append(thf)
        if thf >= THF_MIN_FROM_5PRIME and (len(sequence) - thf - 1) >= MIN_DOWNSTREAM_OF_THF:
            naive_compliant += 1

    return {
        "source": csv_path.name,
        "probe_sets_returned": sets_returned,
        "distinct_probes": total,
        "with_any_compliant_placement": has_compliant,
        "with_no_compliant_placement": total - has_compliant,
        "pct_with_any_compliant_placement": round(100.0 * has_compliant / total, 1),
        "first_site_compliant": naive_compliant,
        "first_site_non_compliant": total - naive_compliant - naive_missing,
        "pct_first_site_compliant": round(100.0 * naive_compliant / total, 1),
        "thf_position_min": min(thf_positions) if thf_positions else None,
        "thf_position_max": max(thf_positions) if thf_positions else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outputs", nargs="+", type=Path,
                        help="PrimedRPA <RunID>_Output_Sets.csv files")
    parser.add_argument("--parameters", required=True,
                        help="the PrimedRPA options actually used, recorded verbatim")
    parser.add_argument("--version", required=True,
                        help="PrimedRPA version and pinned dependencies used")
    parser.add_argument("--out", default="primedrpa_comparison",
                        help="basename of the JSON written to results/")
    args = parser.parse_args()

    reports = []
    for path in args.outputs:
        if not path.exists():
            print(f"missing {path}", file=sys.stderr)
            return 2
        report = analyse(path)
        reports.append(report)
        print(f"--- {report['source']} ---")
        print(f"  probe sets returned                 : {report['probe_sets_returned']}")
        print(f"  distinct probe sequences            : {report['distinct_probes']}")
        print(f"  a compliant placement exists        : {report['with_any_compliant_placement']} "
              f"({report['pct_with_any_compliant_placement']}%)")
        print(f"  no compliant placement at all       : {report['with_no_compliant_placement']}")
        print(f"  first acceptable site is compliant  : {report['first_site_compliant']} "
              f"({report['pct_first_site_compliant']}%)")
        print(f"  THF position at first site (nt)     : "
              f"{report['thf_position_min']}-{report['thf_position_max']}")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / f"{args.out}.json"
    out.write_text(
        json.dumps(
            {
                "twistamp_rules": {
                    "thf_min_from_5prime_nt": THF_MIN_FROM_5PRIME,
                    "min_downstream_of_thf_nt": MIN_DOWNSTREAM_OF_THF,
                    "max_intervening_nt": MAX_INTERVENING,
                },
                "note": (
                    "PrimedRPA screens probes for labelability and exports raw "
                    "sequences; label placement is left to the user. These "
                    "figures measure the placement problem it leaves open, not "
                    "the quality of the probes it selects."
                ),
                "primedrpa_parameters": args.parameters,
                "primedrpa_version": args.version,
                "reports": reports,
            },
            indent=2,
        ),
        encoding="utf-8",
        newline="\n",
    )
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
