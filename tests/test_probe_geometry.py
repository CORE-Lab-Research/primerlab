"""Geometric correctness of exo-probe placement.

The TwistAmp spatial rules put the abasic site at least 30 nt from the 5' end
and leave at least 15 nt behind it, so for a probe of length L the admissible
positions are [30, L-16] -- a window of exactly one position at L=46, widening
to seven at L=52. These tests assert the engine never leaves that window and
never reports a probe as compliant when it has.
"""
import json
from pathlib import Path

import pytest

from primerlab.workflows.raa.probe import find_exo_probe

THF_MIN = 30
MIN_DOWNSTREAM = 15
RAA_PRIMER_LEN = 32

PROVENANCE = Path(__file__).resolve().parent.parent / "benchmarks" / "reference_loci.json"

CONFIG = {
    "parameters": {
        "probe": {
            "type": "exo", "min_size": 46, "max_size": 52,
            "min_tm": 45.0, "max_tm": 80.0,
            "thf_upstream_min": 30, "thf_upstream_max": 38,
            "thf_downstream_min": 15,
            "labels": {"fluorophore": "FAM", "quencher": "BHQ1",
                       "abasic": "THF", "blocker": "C3-spacer"},
        },
        "thermodynamics": {
            "salt_monovalent": 50.0, "salt_divalent": 14.0, "dntp_conc": 0.8,
            "dna_conc": 480.0, "tm_method": "santalucia",
            "salt_corrections": "owczarzy",
        },
    }
}


def admissible(length):
    return range(THF_MIN, length - MIN_DOWNSTREAM)


@pytest.mark.parametrize("length,expected", [
    (46, 1), (47, 2), (48, 3), (49, 4), (50, 5), (51, 6), (52, 7),
])
def test_solution_space_size(length, expected):
    """The admissible window is this small; it is why placement needs solving."""
    assert len(admissible(length)) == expected


def test_no_admissible_position_below_46nt():
    assert len(admissible(45)) == 0


@pytest.mark.skipif(not PROVENANCE.exists(), reason="reference loci not generated")
def test_designed_probes_respect_geometry():
    loci = json.loads(PROVENANCE.read_text(encoding="utf-8"))["loci"]
    designed = 0
    for locus in loci:
        probe = find_exo_probe(locus["sequence"], fwd_len=RAA_PRIMER_LEN,
                               rev_len=RAA_PRIMER_LEN, config=CONFIG)
        if probe is None:
            continue
        designed += 1
        window = admissible(probe.length)
        assert probe.thf_index in window, (
            f"{locus['id']}: THF {probe.thf_index} outside "
            f"[{window.start}, {window.stop - 1}] for a {probe.length} nt probe"
        )
        if probe.probe_compliant:
            assert probe.thf_index >= THF_MIN
            assert probe.length - probe.thf_index - 1 >= MIN_DOWNSTREAM
    assert designed > 0, "no probe was designed for any reference locus"
