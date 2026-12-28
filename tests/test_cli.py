from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

from tests.conftest import COHORT, EXAMPLE_CONFIG, FASTA, GFF3, MALFORMED, SAMPLES, MakeVCF
from variantscope import __version__
from variantscope.cli import app
from variantscope.parser import read_vcf
from variantscope.utils import sha256

runner = CliRunner()


def run(*arguments: object, code: int = 0) -> str:
    result = runner.invoke(app, [str(a) for a in arguments])
    assert result.exit_code == code, result.output
    return result.output


def test_version_and_help() -> None:
    assert __version__ in run("--version")
    text = run("--help")
    for command in (
        "analyze",
        "validate",
        "summarize",
        "filter",
        "normalize",
        "annotate",
        "sample-stats",
        "gene-stats",
        "report",
    ):
        assert command in text
        assert "Usage" in run(command, "--help")


def test_module_entry_point() -> None:
    done = subprocess.run(
        [sys.executable, "-m", "variantscope", "--version"], capture_output=True, text=True, check=True
    )
    assert __version__ in done.stdout


def test_analyze_and_report(tmp_path: Path) -> None:
    before = sha256(COHORT)
    out = tmp_path / "out"
    text = run(
        "analyze",
        "-i",
        COHORT,
        "-o",
        out,
        "-r",
        FASTA,
        "-a",
        GFF3,
        "-m",
        SAMPLES,
        "-c",
        EXAMPLE_CONFIG,
        "--min-maf",
        "0.01",
        "--threads",
        2,
    )
    assert "Passed" in text
    assert "LOW_MAF" in text
    assert sha256(COHORT) == before
    for name in (
        "report.html",
        "report.md",
        "results.json",
        "tables/variants.tsv",
        "tables/genes.tsv",
        "figures/01_variant_types.svg",
    ):
        assert (out / name).stat().st_size > 0
    passed, rejected = read_vcf(out / "vcf/passed.vcf.gz"), read_vcf(out / "vcf/rejected.vcf.gz")
    assert len(passed.records) + len(rejected.records) == 624
    assert not passed.malformed
    summary = json.loads((out / "results.json").read_text())
    assert summary["analysis"]["configuration"]["filtering"]["min_maf"] == 0.01
    assert summary["analysis"]["configuration"]["threads"] == 2

    html = (out / "report.html").read_bytes()
    (out / "report.html").unlink()
    run("report", "-i", out / "results.json", "-f", "html")
    assert (out / "report.html").read_bytes() == html
    run("report", "-i", out / "results.json", "-o", tmp_path / "copy")
    assert (tmp_path / "copy/report.html").read_bytes() == html
    assert (tmp_path / "copy/results.json").is_file()
    assert "nothing" in run("report", "-i", out / "results.json", "-f", "json")


def test_format_selection(truth: Path, tmp_path: Path) -> None:
    run("analyze", "-i", truth, "-o", tmp_path / "o", "-f", "json")
    assert (tmp_path / "o/results.json").is_file()
    assert not (tmp_path / "o/report.html").exists()


def test_validate(tmp_path: Path) -> None:
    assert "Result: valid" in run("validate", "-i", COHORT, "-r", FASTA)
    text = run("validate", "-i", MALFORMED, "-o", tmp_path / "v.json", code=3)
    assert "BAD_POS" in text
    assert "4 error(s)" in text
    assert json.loads((tmp_path / "v.json").read_text())["is_valid"] is False


def test_summarize(truth: Path) -> None:
    result = runner.invoke(app, ["summarize", "-i", str(truth)])
    assert json.loads(result.stdout)["classification"]["n_sites"] == 8


def test_filter(truth: Path, tmp_path: Path) -> None:
    text = run(
        "filter",
        "-i",
        truth,
        "-o",
        tmp_path,
        "--min-qual",
        20,
        "--min-depth",
        10,
        "--max-missing",
        0.5,
        "--require-pass",
    )
    assert "LOW_QUAL: 1 (0 by this filter alone)" in text
    assert "Genotypes set to missing: 2" in text
    summary = json.loads((tmp_path / "filter_summary.json").read_text())
    assert summary["parameters"]["require_pass"] is True
    assert len(read_vcf(tmp_path / "rejected.vcf.gz").records) == summary["n_rejected"]
    assert "REJECTED" in (tmp_path / "filter_decisions.tsv").read_text()


def test_dropped_samples_are_announced(truth: Path, tmp_path: Path) -> None:
    config = tmp_path / "c.yaml"
    config.write_text("filtering: {max_sample_missing: 0.2}\n")
    assert "Samples removed: S2, S4" in run("filter", "-i", truth, "-o", tmp_path, "-c", config)
    assert read_vcf(tmp_path / "passed.vcf.gz").samples == ["S1", "S3"]


def test_normalize(tmp_path: Path) -> None:
    out = tmp_path / "n.vcf.gz"
    text = run("normalize", "-i", COHORT, "-o", out, "-r", FASTA, "--assembly", "synthetic-1")
    assert "624 records in, 669 records out" in text
    assert all(len(r.alts) == 1 for r in read_vcf(out).records)
    assert (tmp_path / "n.transformations.tsv").read_text().count("\n") == 670
    assert json.loads((tmp_path / "n.normalization.json").read_text())["assembly"] == "synthetic-1"


def test_annotate(tmp_path: Path) -> None:
    out = tmp_path / "a.vcf"
    text = run("annotate", "-i", COHORT, "-o", out, "-a", GFF3)
    assert "computational predictions" in text
    assert "VS_ANN=" in out.read_text()
    assert (tmp_path / "a.annotations.tsv").is_file()
    assert "Error" in run("annotate", "-i", COHORT, "-o", out, code=1)
    assert "Error" in run("annotate", "-i", COHORT, "-o", out, "--annotator", "none", code=1)


def test_tables(truth: Path, tmp_path: Path) -> None:
    result = runner.invoke(app, ["sample-stats", "-i", str(truth)])
    assert result.stdout.splitlines()[1].startswith("S1\t8\t7")
    run("sample-stats", "-i", truth, "-o", tmp_path / "s.tsv")
    assert (tmp_path / "s.tsv").read_text().count("\n") == 5
    assert "SYNG" in run("gene-stats", "-i", COHORT, "-a", GFF3)
    assert "No genes table" in run("gene-stats", "-i", COHORT, code=1)


@pytest.mark.parametrize(
    ("arguments", "code", "message"),
    [
        (["analyze", "-i", "absent.vcf"], 1, "not found"),
        (["analyze"], 2, "Missing option"),
        (["analyze", "-i", COHORT, "--min-maf", "0.9"], 2, "Invalid value"),
        (["analyze", "-i", COHORT, "--annotator", "magic"], 2, "Invalid value"),
        (["explode"], 2, "No such command"),
        (["normalize", "-i", COHORT, "-o", COHORT, "-r", FASTA], 1, "Refusing to overwrite"),
        (["validate", "-i", COHORT, "-o", COHORT], 1, "Refusing to overwrite"),
        (["report", "-i", COHORT], 1, "not valid JSON"),
        (["annotate", "-i", COHORT, "-o", "x.vcf", "--annotator", "gff3"], 1, "needs a GFF3"),
    ],
)
def test_errors(
    arguments: list[object], code: int, message: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    assert message in run(*arguments, code=code)


def test_malformed_lines_are_announced(tmp_path: Path) -> None:
    run("filter", "-i", MALFORMED, "-o", tmp_path)
    table = (tmp_path / "malformed_records.tsv").read_text()
    assert table.count("\n") == 5


def test_wrong_reference_stops_normalisation(make_vcf: MakeVCF, fasta: Path, tmp_path: Path) -> None:
    out = tmp_path / "o.vcf"
    assert "REF alleles disagree" in run(
        "normalize", "-i", make_vcf(["1 2 . C G . . ."]), "-o", out, "-r", fasta, code=1
    )
    assert not out.exists()
