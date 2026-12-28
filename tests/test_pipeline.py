from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import COHORT, EXAMPLE_CONFIG, FASTA, GFF3, SAMPLES, MakeVCF
from variantscope.config import Config, load_config
from variantscope.exceptions import AnnotationError
from variantscope.parser import read_vcf
from variantscope.pipeline import AnalysisInputs, AnalysisResult, analyze


@pytest.fixture(scope="module")
def cohort() -> AnalysisResult:
    inputs = AnalysisInputs(FASTA, GFF3, SAMPLES, annotator="gff3")
    return analyze(read_vcf(COHORT), load_config(EXAMPLE_CONFIG), inputs)


def test_truth_values(truth: Path, fasta: Path) -> None:
    result = analyze(read_vcf(truth), Config(), AnalysisInputs(reference=fasta))
    summary = result.summary
    assert summary["classification"]["site_types"] == {
        "MNP": 1, "SNP": 4, "deletion": 1, "insertion": 1, "symbolic_SV": 1,
    }  # fmt: skip
    # A>G, G>A are transitions; A>T, G>T, G>C are transversions
    assert (summary["classification"]["transitions"], summary["classification"]["transversions"]) == (2, 3)
    sites = result.tables["variants"]
    assert sites.loc[0, ["an", "maf"]].tolist() == [8, 3 / 8]
    assert sites.loc[4, "alt_af"] == "0.25,0.25"
    assert sites.isna().loc[4, "maf"]
    assert sites.loc[7, "missing_rate"] == 1
    assert sites.loc[5, "ploidies"] == "1,2"
    assert summary["annotation"]["available"] is False
    assert "No functional annotation" in summary["notes"][0]
    assert summary["genotypes"]["n_genotypes"] == 32
    assert summary["genotypes"]["called_genotypes_by_ploidy"] == {"1": 1, "2": 25}


def test_counts_are_consistent(cohort: AnalysisResult) -> None:
    summary = cohort.summary
    n = summary["filtering"]["n_passed"]
    assert n == len(cohort.tables["variants"]) == summary["classification"]["n_sites"]
    assert summary["input"]["n_sites"] == 624
    assert sum(summary["classification"]["site_types"].values()) == n
    assert sum(summary["annotation"]["alleles_by_category"].values()) == len(cohort.tables["alleles"])
    genotypes = summary["genotypes"]["counts"]
    assert sum(genotypes.values()) == n * 24
    samples = cohort.tables["samples"]
    assert samples["n_het"].sum() == genotypes["het"] == cohort.tables["variants"]["n_het"].sum()
    assert len(cohort.tables["sample_pairs"]) == 24 * 23 / 2
    assert cohort.tables["missingness"].shape == (24, 201)


def test_statistics_describe_masked_genotypes(cohort: AnalysisResult) -> None:
    unfiltered = analyze(read_vcf(COHORT), Config(), AnalysisInputs(annotator="none"))
    assert cohort.summary["filtering"]["masked_genotypes"]["total"] > 0
    assert unfiltered.summary["filtering"]["masked_genotypes"]["total"] == 0
    assert unfiltered.summary["filtering"]["n_rejected"] == 0


def test_original_line_numbers_survive(cohort: AnalysisResult) -> None:
    source = {r.line_number: r.key for r in read_vcf(COHORT).records}
    table = cohort.tables["variants"]
    keys = table["chrom"] + ":" + table["pos"].astype(str) + ":" + table["ref"] + ":" + table["alt"]
    assert [source[n] for n in table["line"]] == keys.tolist()


def test_sites_only_file(make_vcf: MakeVCF) -> None:
    config = Config().with_overrides("filtering", min_depth=5.0)
    result = analyze(read_vcf(make_vcf(["1 1 . A G 5 . AC=1;AN=4", "1 3 . A C 5 . ."])), config)
    assert result.tables["variants"].loc[0, "maf"] == 0.25
    assert result.tables["samples"].empty
    assert any("no samples" in n for n in result.summary["notes"])


def test_nothing_passes(truth: Path) -> None:
    result = analyze(
        read_vcf(truth),
        Config().with_overrides("filtering", min_qual=1e6, missing_qual="fail"),
        AnalysisInputs(metadata=None),
    )
    assert result.summary["filtering"]["n_passed"] == 0
    assert any("No variant passed" in n for n in result.summary["notes"])


def test_reference_disagreement_is_flagged(make_vcf: MakeVCF, fasta: Path) -> None:
    result = analyze(read_vcf(make_vcf(["1 2 . C G . . ."])), Config(), AnalysisInputs(reference=fasta))
    assert "disagrees" in result.summary["notes"][0]


def test_annotator_selection(truth: Path) -> None:
    data = read_vcf(truth)
    with pytest.raises(AnnotationError, match="needs a GFF3"):
        analyze(data, Config(), AnalysisInputs(annotator="gff3"))
    with pytest.raises(AnnotationError, match="Unknown annotator"):
        analyze(data, Config(), AnalysisInputs(annotator="best"))


def test_embedded_annotation_is_preferred(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 5 . A G . . BCSQ=missense|N|T1|protein_coding|+|1K>1N|5A>G GT 0/1"], ["S"])
    result = analyze(read_vcf(path), Config(), AnalysisInputs(gff3=GFF3))
    assert "BCSQ" in result.summary["annotation"]["source"]
    assert result.tables["genes"].loc[0, "gene_name"] == "N"


def test_clinvar_block(truth: Path, tmp_path: Path) -> None:
    clinvar = tmp_path / "c.vcf"
    clinvar.write_text("1\t2\t9\tA\tG\t.\t.\tCLNSIG=Benign\n")
    result = analyze(read_vcf(truth), Config(), AnalysisInputs(clinvar=clinvar))
    assert result.summary["annotation"]["clinvar"]["n_matched_alleles"] == 1
