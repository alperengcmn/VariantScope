from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import MakeVCF
from variantscope.classification import classify_record
from variantscope.config import FilterConfig
from variantscope.filtering import (
    FilterResult,
    apply_filters,
    decisions_table,
    format_genotype,
    passed_lines,
    rejected_lines,
)
from variantscope.models import VCFDataset
from variantscope.parser import read_vcf


def run(path: Path, **options: object) -> tuple[VCFDataset, FilterResult]:
    data = read_vcf(path)
    return data, apply_filters(data, [classify_record(r) for r in data.records], FilterConfig(**options))  # type: ignore[arg-type]


def test_defaults_reject_nothing(truth: Path) -> None:
    data, result = run(truth)
    assert len(result.passed) == len(data.records)
    body = [line for line in passed_lines(data, result, "x") if not line.startswith("#")]
    assert body == [r.to_line() for r in data.records]


@pytest.mark.parametrize(
    ("options", "rejected"),
    [
        ({"min_qual": 40}, {3: "LOW_QUAL"}),
        ({"min_qual": 40, "missing_qual": "fail"}, {2: "MISSING_QUAL", 3: "LOW_QUAL"}),
        ({"require_pass": True}, {3: "FILTER_NOT_PASS"}),
        ({"require_pass": True, "unfiltered_is_pass": False}, {2: "FILTER_NOT_PASS", 3: "FILTER_NOT_PASS"}),
        ({"exclude_filters": ["q10"]}, {3: "EXCLUDED_FILTER_VALUE"}),
        ({"max_missing": 0.25}, {7: "HIGH_MISSINGNESS"}),
        ({"max_missing": 0.2}, {1: "HIGH_MISSINGNESS", 2: "HIGH_MISSINGNESS", 7: "HIGH_MISSINGNESS"}),
        ({"exclude_types": ["symbolic_SV", "MNP"]}, {5: "TYPE_EXCLUDED", 6: "TYPE_EXCLUDED"}),
        ({"include_types": ["SNP"]}, dict.fromkeys((2, 3, 5, 6), "TYPE_NOT_INCLUDED")),
        # MAF: 3/8, 3/6, 3/7, 1/8, nonmajor 4/8, 2/7, 1/8, undefined
        ({"min_maf": 0.2}, {3: "LOW_MAF", 6: "LOW_MAF", 7: "AF_UNDEFINED"}),
        (
            {"min_af": 0.45},
            {0: "LOW_AF", 2: "LOW_AF", 3: "LOW_AF", 4: "LOW_AF", 5: "LOW_AF", 6: "LOW_AF", 7: "AF_UNDEFINED"},
        ),
        ({"max_af": 0.4}, {1: "HIGH_AF", 2: "HIGH_AF", 7: "AF_UNDEFINED"}),
    ],
)
def test_site_filters(truth: Path, options: dict[str, object], rejected: dict[int, str]) -> None:
    _, result = run(truth, **options)
    assert {i: r[0] for i, r in enumerate(result.reasons) if r} == rejected


def test_multiallelic_maf_policy(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 1 . A G,T . . . GT 0/1 0/2 0/0 0/0 0/0"], list("abcde"))
    assert run(path, min_maf=0.3)[1].reasons == [["LOW_MAF"]]
    assert run(path, min_maf=0.3, multiallelic_maf="skip")[1].reasons == [[]]


def test_every_reason_is_recorded(truth: Path) -> None:
    data, result = run(truth, min_qual=20, require_pass=True, min_maf=0.2)
    assert result.reasons[3] == ["LOW_QUAL", "FILTER_NOT_PASS", "LOW_MAF"]
    summary = result.summary()
    assert summary["rejections_per_filter"] == {
        "AF_UNDEFINED": {"total": 1, "unique": 1}, "FILTER_NOT_PASS": {"total": 1, "unique": 0},
        "LOW_MAF": {"total": 2, "unique": 1}, "LOW_QUAL": {"total": 1, "unique": 0},
    }  # fmt: skip
    assert summary["n_passed"] + summary["n_rejected"] == summary["n_input"] == 8  # type: ignore[operator]
    assert summary["parameters"]["min_qual"] == 20  # type: ignore[index]
    table = decisions_table(data, result)
    assert (table["decision"] == "REJECTED").sum() == 3
    assert table.loc[3, "reasons"] == "LOW_QUAL;FILTER_NOT_PASS;LOW_MAF"


def test_genotype_masking(truth: Path) -> None:
    data, result = run(truth, min_depth=10, min_gq=20)
    # S3 at record 1 (DP 9, GQ 15) and S4 at record 2 (DP 3, GQ 5) fail both filters.
    assert result.masked == {"GT_LOW_DEPTH": 2, "GT_LOW_GQ": 2}
    assert result.masked_total == 2
    assert format_genotype(result.genotypes[1][2]) == "./."
    lines = [line.split("\t") for line in passed_lines(data, result, "x") if not line.startswith("#")]
    assert lines[1][11] == "./.:9,0:9:15"
    assert lines[0] == data.records[0].fields
    assert data.records[1].fields[11] == "0/0:9,0:9:15"  # the input object is untouched


def test_masking_refreshes_info(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 1 . A G . . AC=2;AN=4;AF=0.5;DB GT:DP 0/1:30 0|1:2"], ["a", "b"])
    data, result = run(path, min_depth=10)
    line = passed_lines(data, result, "x")[-1].split("\t")
    assert line[7] == "AC=1;AN=2;AF=0.5;DB"
    assert line[10] == ".|.:2"


def test_allele_balance_and_missing_values(truth: Path) -> None:
    _, low = run(truth, min_allele_balance=0.2)
    assert low.masked == {"GT_ALLELE_BALANCE": 1}  # 18,2
    _, high = run(truth, max_allele_balance=0.55)
    assert high.masked == {"GT_ALLELE_BALANCE": 1}  # 1/2 with 8,12
    _, strict = run(truth, min_depth=1, missing_format_value="mask")
    assert strict.reasons[6] == ["ALL_GENOTYPES_MASKED"]  # the SV record has no DP
    assert run(truth, min_depth=1)[1].masked_total == 0


def test_sample_filter(truth: Path) -> None:
    # Missing rates: S1 1/8, S2 2/8, S3 1/8, S4 2/8 (one partial call)
    data, result = run(truth, max_sample_missing=0.2)
    assert result.dropped_samples == ["S2", "S4"]
    assert result.sample_missing["S4"] == 0.25
    lines = passed_lines(data, result, "x")
    head = next(line for line in lines if line.startswith("#CHROM"))
    assert head.split("\t")[9:] == ["S1", "S3"]
    assert lines[-8].split("\t")[7] == "AC=2;AN=4"
    rejected = rejected_lines(data, result, "x")
    assert rejected[-1].startswith("#CHROM")
    assert rejected[-1].endswith("S4")


def test_rejected_records_are_verbatim(truth: Path) -> None:
    data, result = run(truth, min_qual=20)
    assert rejected_lines(data, result, "x")[-1] == data.records[3].to_line()


def test_sites_only(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 1 . A G 50 . AF=0.01", "1 2 . A G 50 . AF=0.4", "1 3 . A G 50 . ."])
    data, result = run(path, min_maf=0.05, min_depth=10, max_missing=0.1)
    assert result.reasons == [["LOW_MAF"], [], ["AF_UNDEFINED"]]
    assert passed_lines(data, result, "x")[-1] == data.records[1].to_line()
