"""Tests that DNA is folded with DNA energy parameters (issue #7)."""
import shutil

import pytest

from primerlab.core.tools import vienna_wrapper
from primerlab.core.tools.vienna_wrapper import (
    DNA_PARAMETERS,
    RNA_PARAMETERS,
    ViennaWrapper,
)

HAIRPIN = "GGGGTTTTCCCCTTGCGCTTTTGCGC"

needs_rnafold = pytest.mark.skipif(
    shutil.which("RNAfold") is None or shutil.which("RNAcofold") is None,
    reason="RNAfold/RNAcofold not installed",
)


def _fake_program(tmp_path, stderr="", exit_code=0):
    """Create a stand-in for RNAfold that records its arguments."""
    program = tmp_path / "RNAfold"
    program.write_text(
        "#!/bin/sh\n"
        f'echo "$@" > "{tmp_path}/args"\n'
        "cat > /dev/null\n"
        f'echo "{stderr}" >&2\n'
        'echo "GGGAAACCC"\n'
        'echo "(((...))) ( -1.20)"\n'
        f"exit {exit_code}\n"
    )
    program.chmod(0o755)
    wrapper = ViennaWrapper()
    wrapper.rnafold_path = str(program)
    return wrapper


@needs_rnafold
def test_dna_is_folded_with_dna_parameters():
    wrapper = ViennaWrapper()
    dna = wrapper.fold(HAIRPIN)
    rna = wrapper.fold(HAIRPIN.replace("T", "U"))

    assert dna["parameters"] == DNA_PARAMETERS
    assert rna["parameters"] == RNA_PARAMETERS
    # DNA hairpins are less stable than the same RNA hairpins
    assert rna["mfe"] < dna["mfe"] < 0


@needs_rnafold
def test_dna_dimers_use_dna_parameters():
    wrapper = ViennaWrapper()
    dna = wrapper.cofold("GGCAAATTCCATGG", "CCATGGAATTTGCC")
    rna = wrapper.cofold("GGCAAAUUCCAUGG", "CCAUGGAAUUUGCC")

    assert dna["parameters"] == DNA_PARAMETERS
    assert rna["parameters"] == RNA_PARAMETERS
    assert rna["mfe"] < dna["mfe"] < 0


@needs_rnafold
@pytest.mark.parametrize("sequence", [HAIRPIN, "GCGCGCGCTTTTGCGCGCGC"])
def test_dna_energy_is_close_to_primer3(sequence):
    primer3 = pytest.importorskip("primer3")
    reference = primer3.calc_hairpin(
        sequence, mv_conc=1000, dv_conc=0, dntp_conc=0
    ).dg / 1000
    assert ViennaWrapper().fold(sequence)["mfe"] == pytest.approx(reference, abs=1.5)


@pytest.mark.skipif(shutil.which("sh") is None, reason="needs a POSIX shell")
class TestParameterSelection:
    def test_dna_requests_the_builtin_set(self, tmp_path):
        result = _fake_program(tmp_path).fold("GGGAAACCC")
        assert "-P DNA" in (tmp_path / "args").read_text()
        assert result["parameters"] == DNA_PARAMETERS

    def test_rna_keeps_the_default_set(self, tmp_path):
        result = _fake_program(tmp_path).fold("gggaaauccc")
        assert "-P" not in (tmp_path / "args").read_text()
        assert result["parameters"] == RNA_PARAMETERS

    def test_old_viennarna_is_reported_as_rna_parameters(self, tmp_path, monkeypatch):
        warnings = []
        monkeypatch.setattr(ViennaWrapper, "_fallback_warned", False)
        monkeypatch.setattr(vienna_wrapper.logger, "warning", warnings.append)
        wrapper = _fake_program(tmp_path, stderr="Can't open file DNA")

        first, second = wrapper.fold("GGGAAACCC"), wrapper.fold("GGGAAACCC")

        assert first["mfe"] == pytest.approx(-1.2)
        assert first["parameters"] == second["parameters"] == RNA_PARAMETERS
        assert len(warnings) == 1
        assert "RNA parameters" in warnings[0]

    def test_failed_run_is_reported_as_error(self, tmp_path):
        result = _fake_program(tmp_path, exit_code=1).fold("GGGAAACCC")
        assert "error" in result
        assert result["mfe"] == 0.0


@needs_rnafold
def test_amplicon_analysis_agrees_with_rnafold():
    RNA = pytest.importorskip("RNA")
    from primerlab.core.amplicon.secondary_structure import SecondaryStructureAnalyzer

    rna_sequence = HAIRPIN.replace("T", "U")
    rna_before = RNA.fold(rna_sequence)[1]
    result = SecondaryStructureAnalyzer().predict(HAIRPIN)

    assert result.delta_g == pytest.approx(ViennaWrapper().fold(HAIRPIN)["mfe"], abs=0.05)
    # Other users of the bindings still get ViennaRNA's default parameters
    assert RNA.fold(rna_sequence)[1] == rna_before


@needs_rnafold
def test_raa_target_structure_records_the_parameters():
    from primerlab.workflows.raa.qc import RAAQC

    result = RAAQC({}).evaluate_target_structure(HAIRPIN * 4)
    assert result["energy_parameters"] == DNA_PARAMETERS


@pytest.mark.parametrize("parameters, mfe, accessible", [
    (DNA_PARAMETERS, -10.9, True),
    (DNA_PARAMETERS, -11.0, False),
    (RNA_PARAMETERS, -24.9, True),
    (RNA_PARAMETERS, -25.0, False),
])
def test_raa_threshold_follows_the_energy_scale(monkeypatch, parameters, mfe, accessible):
    from primerlab.workflows.raa.qc import RAAQC

    monkeypatch.setattr(
        ViennaWrapper, "fold", lambda self, seq: {"mfe": mfe, "parameters": parameters}
    )
    result = RAAQC({}).evaluate_target_structure("A" * 100)
    assert result["accessible"] is accessible
    assert bool(result["warnings"]) is not accessible
