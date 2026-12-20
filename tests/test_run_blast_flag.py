"""
`primerlab run --blast` must run the off-target check or refuse clearly.

Before this, --blast and --blast-db were parsed but never reached the
workflow, so the check silently did not happen.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

EXAMPLES = Path(__file__).parent.parent / "examples"
PCR_CONFIG = EXAMPLES / "pcr_standard.yaml"
QPCR_CONFIG = EXAMPLES / "qpcr_sybr.yaml"
TEST_DB = EXAMPLES / "blast" / "test_db.fasta"


def _run(args, home):
    # A private HOME keeps the BLAST index cache and history DB out of the
    # real home directory.
    env = {**os.environ, "HOME": str(home)}
    return subprocess.run(
        [sys.executable, "-m", "primerlab.cli.main", "run", *args],
        capture_output=True,
        text=True,
        timeout=300,
        env=env,
    )


def test_blast_without_database_is_refused(tmp_path):
    proc = _run(["pcr", "-c", str(PCR_CONFIG), "--out", str(tmp_path / "out"), "--blast"], tmp_path)

    assert proc.returncode == 2
    assert "no database given" in proc.stdout + proc.stderr


def test_blast_on_unsupported_workflow_is_refused(tmp_path):
    proc = _run(
        ["qpcr", "-c", str(QPCR_CONFIG), "--out", str(tmp_path / "out"),
         "--blast", "--blast-db", str(TEST_DB)],
        tmp_path,
    )

    assert proc.returncode == 2
    assert "only" in proc.stdout + proc.stderr
    assert "implemented for the pcr workflow" in proc.stdout + proc.stderr


def test_blast_runs_offtarget_check_and_saves_it(tmp_path):
    out = tmp_path / "out"
    proc = _run(
        ["pcr", "-c", str(PCR_CONFIG), "--out", str(out), "--blast", "--blast-db", str(TEST_DB)],
        tmp_path,
    )

    assert proc.returncode == 0, proc.stdout + proc.stderr
    result_files = list(out.glob("*/result.json"))
    assert len(result_files) == 1
    check = json.loads(result_files[0].read_text())["offtarget_check"]
    assert check["search_failed"] is False, check["errors"]
    assert check["grade"] in {"A", "B", "C", "D", "F"}
