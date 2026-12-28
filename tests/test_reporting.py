from __future__ import annotations

import json
from html.parser import HTMLParser
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tests.conftest import COHORT, EXAMPLE_CONFIG, FASTA, GFF3, SAMPLES, MakeVCF
from variantscope.config import Config, load_config
from variantscope.exceptions import InputFileError
from variantscope.parser import read_vcf
from variantscope.pipeline import AnalysisInputs, AnalysisResult, analyze
from variantscope.reporting import (
    DISCLAIMER,
    interpretation,
    load_summary,
    number,
    percent,
    write_reports,
    write_tables,
)
from variantscope.utils import to_jsonable
from variantscope.visualization import FIGURES, create_figures


@pytest.fixture(scope="module")
def example(tmp_path_factory: pytest.TempPathFactory) -> tuple[AnalysisResult, Path]:
    folder = tmp_path_factory.mktemp("report")
    result = analyze(
        read_vcf(COHORT), load_config(EXAMPLE_CONFIG), AnalysisInputs(FASTA, GFF3, SAMPLES, annotator="gff3")
    )
    result.summary["figures"] = [f.to_dict() for f in create_figures(result, folder / "figures", dpi=50)]
    write_reports(result.summary, folder, {"html", "markdown", "json"})
    return result, folder


class Checker(HTMLParser):
    """Collects headings and images and verifies tag nesting."""

    VOID = frozenset({"meta", "img", "br", "link", "hr"})

    def __init__(self) -> None:
        super().__init__()
        self.stack: list[str] = []
        self.ids: list[str] = []
        self.images: list[dict[str, str | None]] = []
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        values = dict(attrs)
        if tag not in self.VOID:
            self.stack.append(tag)
        if values.get("id"):
            self.ids.append(str(values["id"]))
        if tag == "img":
            self.images.append(values)
        if tag == "a":
            self.links.append(str(values["href"]))

    def handle_endtag(self, tag: str) -> None:
        assert self.stack.pop() == tag


def test_all_figures_are_written(example: tuple[AnalysisResult, Path]) -> None:
    result, folder = example
    assert len(result.summary["figures"]) == len(FIGURES) == 11
    for figure in result.summary["figures"]:
        assert figure["reason"] is None
        assert (folder / figure["png"]).read_bytes().startswith(b"\x89PNG")
        assert "<svg" in (folder / figure["svg"]).read_text(encoding="utf-8")


def test_html(example: tuple[AnalysisResult, Path]) -> None:
    text = (example[1] / "report.html").read_text(encoding="utf-8")
    checker = Checker()
    checker.feed(text)
    assert checker.stack == []
    assert {link.removeprefix("#") for link in checker.links} <= set(checker.ids)
    assert len(checker.images) == 11
    assert all(str(i["src"]).startswith("data:image/png;base64,") and i["alt"] for i in checker.images)
    assert "http://" not in text
    for expected in (DISCLAIMER, "synthetic_cohort.vcf.gz", "VariantScope-synthetic-1", "GFF3 overlap", "POP_A"):
        assert expected in text


def test_markdown(example: tuple[AnalysisResult, Path]) -> None:
    text = (example[1] / "report.md").read_text(encoding="utf-8")
    for heading in ("Executive summary", "Methods", "Results", "Interpretation", "Limitations", "References"):
        assert f"\n## {heading}\n" in text
    lines = text.splitlines()
    for i, line in enumerate(lines):  # every table separator matches its header width
        if line.startswith("|") and set(line) <= set("|- "):
            assert line.count("---") == lines[i - 1].strip().strip("|").count("|") + 1
    assert text.count("![") == 11


def test_json(example: tuple[AnalysisResult, Path]) -> None:
    def refuse(token: str) -> None:
        raise AssertionError(token)

    text = (example[1] / "results.json").read_text(encoding="utf-8")
    data = json.loads(text, parse_constant=refuse)
    required = {"analysis", "dataset", "sample_metadata", "validation", "classification", "allele_frequency", "genotypes",
                "filtering", "annotation", "genes", "population", "variants", "samples"}  # fmt: skip
    assert required <= set(data)
    assert data["analysis"]["version"]
    assert data["analysis"]["configuration"]["filtering"]["min_qual"] == 30
    assert len(data["variants"]) == data["filtering"]["n_passed"]
    assert len(data["annotation"]["records"]) == data["annotation"]["n_annotations"]
    assert len(data["analysis"]["companion_files"]["reference"]["sha256"]) == 64


def test_reports_are_reproducible(example: tuple[AnalysisResult, Path], tmp_path: Path) -> None:
    folder = example[1]
    summary = load_summary(folder / "results.json")
    write_reports(summary, tmp_path, {"markdown", "json"})
    for name in ("report.md", "results.json"):
        assert (tmp_path / name).read_bytes() == (folder / name).read_bytes()
    # The images are not in the new folder: the report says so instead of failing.
    write_reports(summary, tmp_path, {"html"})
    assert "image file is missing" in (tmp_path / "report.html").read_text(encoding="utf-8")


def test_minimal_input_skips_figures_with_reasons(make_vcf: MakeVCF, tmp_path: Path) -> None:
    result = analyze(read_vcf(make_vcf(["1 1 . A <DEL> . . ."])), Config())
    figures = {f.id: f for f in create_figures(result, tmp_path / "figures", dpi=40)}
    drawn = {k for k, f in figures.items() if f.png}
    assert drawn == {"01_variant_types", "10_multiallelic_summary"}
    assert all(f.reason for k, f in figures.items() if k not in drawn)
    result.summary["figures"] = [f.to_dict() for f in figures.values()]
    write_reports(result.summary, tmp_path, {"html", "markdown"})
    assert "Figure not drawn" in (tmp_path / "report.md").read_text(encoding="utf-8")


def test_empty_result_still_reports(truth: Path, tmp_path: Path) -> None:
    config = Config().with_overrides("filtering", min_qual=1e6, missing_qual="fail")
    result = analyze(read_vcf(truth), config)
    result.summary["figures"] = [f.to_dict() for f in create_figures(result, tmp_path / "figures", dpi=40)]
    write_reports(result.summary, tmp_path, {"html", "markdown", "json"})
    assert "No variant passed" in (tmp_path / "report.html").read_text(encoding="utf-8")


def test_untrusted_text_is_escaped(make_vcf: MakeVCF, tmp_path: Path) -> None:
    result = analyze(read_vcf(make_vcf(["1 1 . A G . . . GT 0/1"], ["<script>x</script>"])), Config())
    write_reports(result.summary, tmp_path, {"html", "markdown"})
    assert "<script>" not in (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "| <script>" not in (tmp_path / "report.md").read_text(encoding="utf-8")


def test_interpretation_makes_no_clinical_claim(example: tuple[AnalysisResult, Path]) -> None:
    summary = to_jsonable(example[0].summary)
    text = " ".join(interpretation(summary)).lower()
    assert not any(word in text for word in ("pathogenic", "disease", "causes", "deleterious", "damaging"))
    assert "prediction" in text
    summary["validation"]["counts"].append({"severity": "error", "code": "REF_MISMATCH", "count": 1})
    summary["validation"]["n_malformed"] = 2
    text = " ".join(interpretation(summary))
    assert "another assembly" in text
    assert "2 data line(s)" in text


def test_load_errors(tmp_path: Path) -> None:
    path = tmp_path / "r.json"
    with pytest.raises(InputFileError, match="not found"):
        load_summary(path)
    for text, message in (
        ("{", "not valid JSON"),
        ("[]", "not a VariantScope"),
        ('{"schema_version": "9"}', "not a VariantScope"),
    ):
        path.write_text(text)
        with pytest.raises(InputFileError, match=message):
            load_summary(path)


def test_formatting() -> None:
    assert [number(v) for v in (None, True, 1234, 0.0, 0.12345, 1e-7, 5.0, "x", ["a", 1])] == [
        "NA", "yes", "1,234", "0.000", "0.123", "1.0e-07", "5", "x", "a, 1",
    ]  # fmt: skip
    assert (percent(None), percent(0.123)) == ("NA", "12.3%")


def test_json_conversion() -> None:
    data = {
        1: np.int64(3), "f": np.float64("nan"), "i": float("inf"), "b": np.bool_(True), "a": np.array([1.5]), "s": {"b", "a"},
        "na": pd.NA, "p": Path("x"), "d": pd.DataFrame({"c": [1, None]}), "t": (1, None),
    }  # fmt: skip
    assert to_jsonable(data) == {
        "1": 3, "f": None, "i": None, "b": True, "a": [1.5], "s": ["a", "b"], "na": None, "p": "x",
        "d": [{"c": 1.0}, {"c": None}], "t": [1, None],
    }  # fmt: skip
    with pytest.raises(TypeError):
        to_jsonable(object())


def test_tables(tmp_path: Path) -> None:
    written = write_tables({"a": pd.DataFrame({"x": [0.123456789, None]}), "b": pd.DataFrame()}, tmp_path)
    assert [p.name for p in written] == ["a.tsv"]
    assert written[0].read_text() == "x\n0.123457\nNA\n"
