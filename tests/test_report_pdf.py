"""
PDF reports must work from an installed package.

The 1.2.0 wheel shipped without report_pdf.html.j2 and declared weasyprint
while the code imports xhtml2pdf, so PDF reports failed after pip install.
"""

import fnmatch
import logging
from pathlib import Path

import pytest

import primerlab
from primerlab.core.report.generator import ReportGenerator

ROOT = Path(__file__).resolve().parent.parent
PACKAGE_DIR = Path(primerlab.__file__).resolve().parent


def _pyproject():
    try:
        import tomllib
    except ModuleNotFoundError:  # Python 3.10
        tomllib = pytest.importorskip("tomli")
    with open(ROOT / "pyproject.toml", "rb") as handle:
        return tomllib.load(handle)


def test_report_templates_are_package_data():
    patterns = _pyproject()["tool"]["setuptools"]["package-data"]["primerlab"]
    templates = sorted(PACKAGE_DIR.glob("core/report/templates/*.j2"))
    assert templates, "no report templates found"
    for template in templates:
        relative = template.relative_to(PACKAGE_DIR).as_posix()
        assert any(fnmatch.fnmatch(relative, p) for p in patterns), relative


def test_pdf_backend_is_declared():
    dependencies = " ".join(_pyproject()["project"]["dependencies"])
    assert "xhtml2pdf" in dependencies
    assert "weasyprint" not in dependencies


def test_to_pdf_writes_a_pdf(tmp_path):
    pytest.importorskip("xhtml2pdf")
    out = tmp_path / "report.pdf"

    ReportGenerator().to_pdf(str(out))

    assert out.read_bytes().startswith(b"%PDF")


def test_pdf_has_no_missing_glyphs(tmp_path, caplog):
    # The built-in PDF fonts cover Latin-1 only; anything else prints as a box.
    pytest.importorskip("xhtml2pdf")

    with caplog.at_level(logging.WARNING):
        ReportGenerator().to_pdf(str(tmp_path / "report.pdf"))

    missing = [r.getMessage() for r in caplog.records if "No font" in r.getMessage()]
    assert not missing, missing
