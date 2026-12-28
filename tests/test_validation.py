from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from tests.conftest import COHORT, FASTA, MALFORMED, MakeVCF
from variantscope.exceptions import InputFileError
from variantscope.parser import read_vcf
from variantscope.reference import ReferenceGenome
from variantscope.validation import MAX_EXAMPLES, require_usable, validate_dataset, validate_file


def codes(path: Path, reference: Path | None = None) -> dict[str, int]:
    report = validate_file(path, ReferenceGenome(reference) if reference else None)
    return {code: n for (_, code), n in report.counts.items()}


def test_example_is_valid() -> None:
    report = validate_file(COHORT, ReferenceGenome(FASTA))
    assert report.is_valid
    assert report.total("warning") == 0
    assert report.container == "BGZF"
    assert codes(COHORT)["MIXED_PLOIDY"] == 1


def test_malformed_example() -> None:
    report = validate_file(MALFORMED)
    assert not report.is_valid
    assert report.total("error") == report.n_malformed == 4
    assert report.to_dict()["n_errors"] == 4


def test_truth_file_against_reference(truth: Path, fasta: Path) -> None:
    found = codes(truth, fasta)
    assert "REF_MISMATCH" not in found
    assert found["MISSING_QUAL"] == 1
    assert found["ALL_MISSING"] == 1
    assert found["NO_ANNOTATION"] == 1


def test_wrong_reference_allele_and_contig(make_vcf: MakeVCF, fasta: Path) -> None:
    path = make_vcf(["1 2 . C G . . .", "9 1 . A G . . .", "1 59 . ATTT A . . ."])
    found = codes(path, fasta)
    assert found["REF_MISMATCH"] == 2  # wrong base; REF running past the contig end
    assert found["REFERENCE_CONTIG"] == 1
    assert found["UNDECLARED_CONTIG"] == 1


def test_contig_length_disagreement(make_vcf: MakeVCF, tmp_path: Path) -> None:
    short = tmp_path / "short.fa"
    short.write_text(">1\nGATC\n")
    assert codes(make_vcf(["1 2 . A G . . ."]), short)["REFERENCE_CONTIG"] == 1


def test_record_warnings(make_vcf: MakeVCF) -> None:
    path = make_vcf(
        [
            "1 9 . A G 5 weird AC=1,2;ZZ=1 GT:AD:XX 0/1:3:1",
            "1 5 . A G 5 PASS AN=9 GT 0/1",
            "1 5 . A G 5 PASS AC=2 GT 0/1",
            "1 6 . A A 5 PASS . GT 0/1",
            "1 7 . R A 5 PASS . GT 0/1",
            "1 8 . A . 5 PASS . GT 0/0",
            "2 1 . A G 5 PASS . DP:GT 3:0/1",
            "1 9 . A T 5 PASS . DP 3",
        ],
        ["S"],
    )
    found = codes(path)
    expected = {
        "UNSORTED": 1, "DUPLICATE_RECORD": 1, "INFO_CARDINALITY": 1, "FORMAT_CARDINALITY": 1, "UNDECLARED_FILTER": 1,
        "UNDECLARED_INFO": 1, "UNDECLARED_FORMAT": 1, "UNDECLARED_CONTIG": 1, "INFO_AN_MISMATCH": 1,
        "INFO_AC_MISMATCH": 2, "ALT_EQUALS_REF": 1, "IUPAC_REF": 1, "NO_ALT": 1, "GT_NOT_FIRST": 1, "NO_GT": 1,
        "CONTIG_NOT_CONTIGUOUS": 1,
    }  # fmt: skip
    assert {k: found.get(k) for k in expected} == expected


def test_header_warnings(make_vcf: MakeVCF, tmp_path: Path) -> None:
    found = codes(make_vcf(["1 2 . A G . . ."], header=["##source=x"]))
    assert {"NO_FILEFORMAT", "NO_CONTIGS", "NO_REFERENCE_DECLARED"} <= set(found)
    found = codes(make_vcf([], header=["##fileformat=VCFv3.3"]))
    assert {"UNSUPPORTED_VERSION", "NO_RECORDS"} <= set(found)
    disguised = tmp_path / "plain.vcf"
    disguised.write_bytes(gzip.compress(MALFORMED.read_bytes()))
    assert {"NOT_BGZF", "EXTENSION_MISMATCH"} <= set(codes(disguised))


def test_partial_annotation(make_vcf: MakeVCF) -> None:
    header = ["##fileformat=VCFv4.2", '##INFO=<ID=ANN,Number=.,Type=String,Description="x">']
    found = codes(make_vcf(["1 2 . A G . . ANN=x", "1 3 . A G . . ."], header=header))
    assert found["PARTIAL_ANNOTATION"] == 1


def test_examples_are_capped_but_counts_are_not(make_vcf: MakeVCF) -> None:
    report = validate_dataset(read_vcf(make_vcf([f"1 {i} . A G . . ." for i in range(1, 51)])))
    assert report.counts["info", "MISSING_QUAL"] == 50
    assert sum(i.code == "MISSING_QUAL" for i in report.issues) == MAX_EXAMPLES


def test_unusable_file(make_vcf: MakeVCF) -> None:
    with pytest.raises(InputFileError, match="None of the 1 data lines"):
        require_usable(read_vcf(make_vcf(["1 x . A G . . ."])))
