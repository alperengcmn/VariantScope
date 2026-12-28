"""Behaviour without the htslib-based packages, as on Windows."""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pytest

from tests.conftest import COHORT, FASTA, GFF3
from variantscope.annotation import annotate_with_tool
from variantscope.config import AnnotationConfig, Config
from variantscope.exceptions import ToolUnavailableError
from variantscope.external import run_bcftools, tool_status
from variantscope.parser import read_vcf
from variantscope.pipeline import AnalysisInputs, analyze
from variantscope.utils import write_vcf_text


@pytest.fixture
def no_htslib(monkeypatch: pytest.MonkeyPatch) -> None:
    for name in ("pysam", "pysam.bcftools", "cyvcf2"):
        monkeypatch.setitem(sys.modules, name, None)
    monkeypatch.setenv("PATH", "")


@pytest.mark.usefixtures("no_htslib")
def test_core_analysis_without_htslib(tmp_path: Path) -> None:
    result = analyze(read_vcf(COHORT), Config(), AnalysisInputs(reference=FASTA, gff3=GFF3))
    assert result.summary["classification"]["n_sites"] == 624
    assert result.validation.is_valid
    write_vcf_text(tmp_path / "x.vcf.gz", ["a", "b"])
    assert gzip.decompress((tmp_path / "x.vcf.gz").read_bytes()) == b"a\nb\n"


@pytest.mark.usefixtures("no_htslib")
def test_missing_tools_are_reported() -> None:
    status = tool_status()
    assert status["bcftools (bundled with pysam)"] == "not available"
    assert status["vep"] == "not found on PATH"
    with pytest.raises(ToolUnavailableError):
        run_bcftools("norm", [])
    with pytest.raises(ToolUnavailableError):
        annotate_with_tool(read_vcf(COHORT), "csq", AnnotationConfig(), FASTA, GFF3)
