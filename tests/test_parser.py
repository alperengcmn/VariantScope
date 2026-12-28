from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pytest

from tests.conftest import COHORT, HEADER, MALFORMED, TRUTH_ROWS, MakeVCF, record, vcf_text
from variantscope.exceptions import HeaderError, InputFileError, RecordError, ToolUnavailableError
from variantscope.models import Genotype, GenotypeClass, parse_genotype
from variantscope.parser import is_bcf, is_valid_alt, read_vcf
from variantscope.utils import is_bgzf, sha256, write_vcf_text


def test_plain_vcf(truth: Path) -> None:
    before = sha256(truth)
    data = read_vcf(truth)
    assert data.samples == ["S1", "S2", "S3", "S4"]
    assert len(data.records) == 8
    assert not data.malformed
    first = data.records[0]
    assert (first.chrom, first.pos, first.ref, first.alts, first.qual) == ("1", 2, "A", ("G",), 50.0)
    assert first.line_number == len(HEADER) + 2
    assert first.filters == ("PASS",)
    assert data.records[2].filters is None
    assert data.records[2].qual is None
    assert first.info == {"AC": "3", "AN": "8"}
    assert first.format_floats("DP") == [20, 20, 20, 20]
    assert data.records[1].format_values("AD")[1] is None
    assert sha256(truth) == before


def test_header_fields(truth: Path) -> None:
    header = read_vcf(truth).header
    assert header.fileformat == "VCFv4.2"
    assert header.reference == "test.fa"
    assert header.contig_length("1") == 60
    assert header.contig_length("2") is None
    assert header.formats["AD"].number == "R"
    assert header.info["SVTYPE"].description == "SV, type"  # comma inside quotes


@pytest.mark.parametrize("bgzf", [True, False])
def test_compressed_matches_plain(truth: Path, tmp_path: Path, bgzf: bool) -> None:
    target = tmp_path / "copy.vcf.gz"
    if bgzf:
        pytest.importorskip("pysam")
        write_vcf_text(target, truth.read_text().splitlines())
        assert is_bgzf(target)
    else:
        target.write_bytes(gzip.compress(truth.read_bytes()))
        assert not is_bgzf(target)
    assert [r.fields for r in read_vcf(target).records] == [r.fields for r in read_vcf(truth).records]


def test_records_are_preserved_verbatim() -> None:
    with gzip.open(COHORT, "rt") as handle:
        lines = [line.rstrip("\n") for line in handle if not line.startswith("#")]
    assert [r.to_line() for r in read_vcf(COHORT).records] == lines


def test_crlf_and_flags(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 2 . A G . . DB;DP=5"])
    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    data = read_vcf(path)
    assert data.records[0].info == {"DB": True, "DP": "5"}
    assert data.records[0].info_str("DB") is None
    assert data.records[0].genotypes == []


@pytest.mark.parametrize(
    ("row", "code"),
    [
        ("1 x . A G . . .", "BAD_POS"),
        ("1 -4 . A G . . .", "BAD_POS"),
        ("1 1 . Z G . . .", "BAD_REF"),
        ("1 1 . . G . . .", "BAD_REF"),
        ("1 1 . A Q . . .", "BAD_ALT"),
        ("1 1 . A G, . . .", "BAD_ALT"),
        ("1 1 . A G,G . . .", "DUPLICATE_ALT"),
        ("1 1 . A G high . .", "BAD_QUAL"),
        ("1 1 . A G -1 . .", "BAD_QUAL"),
        ("1 1 . A G nan . .", "BAD_QUAL"),
        ("1 1 . A G . .", "COLUMN_COUNT"),
        ("1 1 . A G . . . GT 0/2", "ALLELE_INDEX"),
        ("1 1 . A G . . . GT a/b", "BAD_GENOTYPE"),
        ("1 1 . A G . . . GT 0/1:9", "SAMPLE_FIELDS"),
    ],
)
def test_malformed_records_raise(row: str, code: str) -> None:
    with pytest.raises(RecordError) as caught:
        record(row)
    assert caught.value.code == code


def test_malformed_lines_are_kept_and_reported() -> None:
    data = read_vcf(MALFORMED)
    assert len(data.records) == 2
    assert [m.code for m in data.malformed] == ["BAD_POS", "BAD_ALT", "COLUMN_COUNT", "ALLELE_INDEX"]
    lines = MALFORMED.read_text().splitlines()
    assert all(lines[m.line_number - 1] == m.raw for m in data.malformed)


def test_blank_line_is_reported(make_vcf: MakeVCF) -> None:
    path = make_vcf(["1 2 . A G . . ."])
    path.write_text(path.read_text() + "\n")
    assert [m.code for m in read_vcf(path).malformed] == ["BLANK_LINE"]


@pytest.mark.parametrize(
    "alt", ["A", "acgtn", "*", "<DEL>", "<DUP:TANDEM>", "G]17:198982]", "]13:123456]T", ".A", "T."]
)
def test_valid_alts(alt: str) -> None:
    assert is_valid_alt(alt)


@pytest.mark.parametrize("alt", ["", ".", "<DEL", "A*", "G]17:1", "1"])
def test_invalid_alts(alt: str) -> None:
    assert not is_valid_alt(alt)


@pytest.mark.parametrize(
    ("text", "alleles", "phased", "kind"),
    [
        ("0/0", (0, 0), False, GenotypeClass.HOM_REF),
        ("0/1", (0, 1), False, GenotypeClass.HET),
        ("1|0", (1, 0), True, GenotypeClass.HET),
        ("1/2", (1, 2), False, GenotypeClass.HET),
        ("2|2", (2, 2), True, GenotypeClass.HOM_ALT),
        ("0", (0,), False, GenotypeClass.HAPLOID_REF),
        ("1", (1,), False, GenotypeClass.HAPLOID_ALT),
        (".", (None,), False, GenotypeClass.MISSING),
        ("./.", (None, None), False, GenotypeClass.MISSING),
        ("./1", (None, 1), False, GenotypeClass.PARTIAL),
        ("0/0/1", (0, 0, 1), False, GenotypeClass.HET),
        ("1/1/1/1", (1, 1, 1, 1), False, GenotypeClass.HOM_ALT),
        ("0|1/1", (0, 1, 1), False, GenotypeClass.HET),
        ("|0|1", (0, 1), True, GenotypeClass.HET),  # VCF 4.4 leading separator
        ("10/11", (10, 11), False, GenotypeClass.HET),
    ],
)
def test_genotype_parsing(text: str, alleles: tuple[int | None, ...], phased: bool, kind: GenotypeClass) -> None:
    genotype = parse_genotype(text)
    assert genotype == Genotype(alleles, phased)
    assert genotype.genotype_class is kind
    assert genotype.ploidy == len(alleles)


@pytest.mark.parametrize("text", ["", "/", "0/", "0//1", "x", "-1/0", "²"])
def test_bad_genotypes(text: str) -> None:
    with pytest.raises(RecordError):
        parse_genotype(text)


def test_gt_not_first_is_still_read() -> None:
    assert record("1 1 . A G . . . DP:GT 5:0/1 7").genotypes == [Genotype((0, 1), False), Genotype((None,), False)]


def test_header_errors(tmp_path: Path) -> None:
    path = tmp_path / "bad.vcf"
    cases = {
        "": InputFileError,
        "##fileformat=VCFv4.2\n": HeaderError,
        "1\t2\t.\tA\tG\t.\t.\t.\n": HeaderError,
        "#CHROM\tPOS\n": HeaderError,
        vcf_text([], ["A", "A"]): HeaderError,
        vcf_text([], ["A"]).replace("\tFORMAT\t", "\tFMT\t"): HeaderError,
    }
    for text, error in cases.items():
        path.write_text(text)
        with pytest.raises(error):
            read_vcf(path)
    with pytest.raises(InputFileError, match="not found"):
        read_vcf(tmp_path / "absent.vcf")


def test_truncated_and_binary_files(tmp_path: Path) -> None:
    cut = tmp_path / "cut.vcf.gz"
    cut.write_bytes(COHORT.read_bytes()[:20000])
    with pytest.raises(InputFileError, match="truncated"):
        read_vcf(cut)
    binary = tmp_path / "x.vcf"
    binary.write_bytes(b"##a\xff\xfe\x00")
    with pytest.raises(InputFileError, match="UTF-8"):
        read_vcf(binary)


def test_bcf_and_region(tmp_path: Path) -> None:
    pytest.importorskip("cyvcf2")
    import pysam
    import pysam.bcftools

    bcf = tmp_path / "cohort.bcf"
    pysam.bcftools.view("-O", "b", "--no-version", "-o", str(bcf), str(COHORT), catch_stdout=False)
    assert is_bcf(bcf)
    text, binary = read_vcf(COHORT), read_vcf(bcf)
    assert binary.backend == "cyvcf2"
    assert [r.key for r in binary.records] == [r.key for r in text.records]
    assert [r.genotypes for r in binary.records] == [r.genotypes for r in text.records]

    copy = tmp_path / "cohort.vcf.gz"
    copy.write_bytes(COHORT.read_bytes())
    with pytest.raises(InputFileError, match="index"):
        read_vcf(copy, region="synth2:1-10000")
    pysam.tabix_index(str(copy), preset="vcf")
    part = read_vcf(copy, region="synth2:1-10000")
    expected = [r.key for r in text.records if r.chrom == "synth2" and r.pos <= 10000]
    assert expected
    assert [r.key for r in part.records] == expected


def test_missing_cyvcf2_is_explained(truth: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "cyvcf2", None)
    with pytest.raises(ToolUnavailableError, match="cyvcf2"):
        read_vcf(truth, region="1:1-5")
    assert len(read_vcf(truth).records) == len(TRUTH_ROWS)  # core parsing is unaffected
