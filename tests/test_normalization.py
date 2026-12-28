from __future__ import annotations

import random
from pathlib import Path

import pytest

from tests.conftest import COHORT, FASTA, REFERENCE, MakeVCF, record
from variantscope.config import NormalizationConfig
from variantscope.exceptions import ReferenceMismatchError
from variantscope.normalization import decompose_record, normalize_alleles, normalize_dataset
from variantscope.parser import read_vcf
from variantscope.reference import ReferenceGenome


@pytest.mark.parametrize(
    ("pos", "alleles", "expected"),
    [
        # REFERENCE starts GATCACACACAGTTTTTTCG
        (10, ["CAG", "G"], (3, ["TCA", "T"])),  # CA deletion shifts to the start of the repeat
        (17, ["TT", "T"], (12, ["GT", "G"])),  # homopolymer deletion
        (18, ["T", "TT"], (12, ["G", "GT"])),  # homopolymer insertion
        (2, ["ATC", "GTC"], (2, ["A", "G"])),  # trailing context
        (2, ["ATC", "ATG"], (4, ["C", "G"])),  # leading context
        (20, ["G", "A"], (20, ["G", "A"])),
        (1, ["GA", "A"], (1, ["GA", "A"])),  # cannot shift past the first base
        (2, ["A", "A"], (2, ["A", "A"])),
    ],
)
def test_left_alignment(fasta: Path, pos: int, alleles: list[str], expected: tuple[int, list[str]]) -> None:
    reference = ReferenceGenome(fasta)
    assert reference.fetch("1", pos, pos + len(alleles[0]) - 1) == alleles[0]
    assert normalize_alleles("1", pos, alleles, reference) == expected


def test_parsimony_only(fasta: Path) -> None:
    assert normalize_alleles("1", 17, ["TT", "T"], ReferenceGenome(fasta), left_align=False) == (17, ["TT", "T"])


def test_equivalent_representations_converge(fasta: Path) -> None:
    """Every spelling of the same haplotype must normalise to one record."""
    reference = ReferenceGenome(fasta)
    haplotypes: dict[str, set[tuple[int, str, str]]] = {}
    for start in range(1, 40):
        for ref_length in range(1, 5):
            ref = REFERENCE[start - 1 : start - 1 + ref_length]
            for alt in {ref[0], ref + ref[-1], ref[0] + ref, ref[:1] + "CA" + ref[1:]} - {ref}:
                pos, (r, a) = normalize_alleles("1", start, [ref, alt], reference)
                before = REFERENCE[: start - 1] + alt + REFERENCE[start - 1 + ref_length :]
                after = REFERENCE[: pos - 1] + a + REFERENCE[pos - 1 + len(r) :]
                assert before == after  # the haplotype is unchanged
                haplotypes.setdefault(before, set()).add((pos, r, a))
    assert all(len(forms) == 1 for forms in haplotypes.values())
    assert len(haplotypes) > 50


def test_random_variants_match_bcftools(tmp_path: Path) -> None:
    """Independent check: 400 random variants in low-complexity sequence against bcftools norm."""
    pytest.importorskip("pysam")
    rng = random.Random(7)
    genome = "".join(rng.choice(["A", "C", "AC", "AAAA", "GT", "GTGT", "T", "CAG"]) for _ in range(900))
    fasta = tmp_path / "g.fa"
    fasta.write_text(f">1\n{genome}\n")
    rows = []
    for pos in sorted(rng.sample(range(5, len(genome) - 20), 400)):
        ref = genome[pos - 1 : pos - 1 + rng.randint(1, 6)]
        alts = set()
        while len(alts) < rng.choice([1, 1, 2]):
            cut = rng.randint(1, len(ref))
            alt = rng.choice([ref[:cut], ref + ref[-1], ref + "GT", ref[0] + "A" + ref[1:], ref[:-1] + "C"])
            if alt != ref:
                alts.add(alt)
        rows.append(f"1\t{pos}\t.\t{ref}\t{','.join(sorted(alts))}\t.\t.\t.\tGT\t0/1")
    path = tmp_path / "r.vcf"
    head = f"##fileformat=VCFv4.2\n##contig=<ID=1,length={len(genome)}>\n"
    head += '##FORMAT=<ID=GT,Number=1,Type=String,Description="G">\n'
    path.write_text(head + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + "\n".join(rows) + "\n")
    data, reference = read_vcf(path), ReferenceGenome(fasta)
    ours = normalize_dataset(data, reference, NormalizationConfig())
    theirs = normalize_dataset(data, reference, NormalizationConfig(backend="bcftools"))

    def content(lines: list[list[str]]) -> list[tuple[str, ...]]:
        return sorted((f[1], f[3], f[4], f[9]) for f in lines)

    assert content(ours.records) == content(theirs.records)
    assert ours.summary["actions"]["left_aligned"] > 50  # type: ignore[index]


def test_example_matches_bcftools() -> None:
    pytest.importorskip("pysam")
    data, reference = read_vcf(COHORT), ReferenceGenome(FASTA)
    ours = normalize_dataset(data, reference, NormalizationConfig())
    theirs = normalize_dataset(data, reference, NormalizationConfig(backend="bcftools"))

    def content(lines: list[list[str]]) -> list[tuple[str, ...]]:
        # bcftools also shifts symbolic <DEL> records; VariantScope documents that it does not.
        return sorted((f[0], f[1], f[3], f[4], *(c.split(":")[0] for c in f[9:])) for f in lines if f[4].isalpha())

    assert content(ours.records) == content(theirs.records)
    assert theirs.summary["n_input_records"] == 624


def test_decomposition(truth: Path) -> None:
    data = read_vcf(truth)
    first, second = decompose_record(data.records[4], data.header)
    assert (first[4], second[4]) == ("A", "T")
    assert first[9:] == ["0/1:9,9:18:50", "1/0:0,8:20:60", "0/0:9,0:18:50", "0/0:20,0:20:60"]
    assert second[9:] == ["0/0:9,0:18:50", "0/1:0,12:20:60", "0/1:9,9:18:50", "0/0:20,0:20:60"]
    strict = decompose_record(data.records[4], data.header, other_allele=".")
    assert strict[0][10].startswith("1/.")
    assert decompose_record(data.records[0], data.header) == [data.records[0].fields]


def test_decomposition_of_all_number_types(truth: Path) -> None:
    header = read_vcf(truth).header
    row = record("1 1 . A C,G . . AC=1,2;DP=9;DB;AF=0.1 GT:PL:GP 1|2:0,1,2,3,4,5:. 2:7,8,9:. 0/1/2:1,2,3:1,2")
    one, two = decompose_record(row, header)
    assert one[7] == "AC=1;DP=9;DB;AF=."  # AF has the wrong length, so it becomes missing
    assert two[7] == "AC=2;DP=9;DB;AF=."
    assert one[9:] == ["1|0:0,1,2:.", "0:7,8:.", "0/1/0:.:."]
    assert two[9:] == ["0|1:0,3,5:.", "1:7,9:.", "0/0/1:.:."]


def test_log_and_provenance(make_vcf: MakeVCF, fasta: Path) -> None:
    path = make_vcf(
        [
            "1 17 . TT T 5 . . GT 0/1",
            "1 20 . G A,T 5 . DP=3 GT 1/2",
            "1 30 . T <DEL> 5 . END=40 GT 0/1",
            "1 33 . C * 5 . . GT 0/1",
        ],
        ["S"],
    )
    data = read_vcf(path)
    before = path.read_bytes()
    result = normalize_dataset(data, ReferenceGenome(fasta), NormalizationConfig(assembly="test1"))
    assert [r[1:5:2] for r in result.records] == [["12", "GT"], ["20", "G"], ["20", "G"], ["30", "T"], ["33", "C"]]
    assert result.records[0][7] == "VS_OLD=1|17|TT|T"
    assert result.records[2][7] == "DP=3;VS_OLD=1|20|G|A,T|2"
    assert list(result.log["actions"]) == [
        "left_aligned",
        "decomposed",
        "decomposed",
        "not_applicable",
        "not_applicable",
    ]
    assert result.summary["assembly"] == "test1"
    assert any('Assembly="test1"' in line for line in result.header_lines)
    assert path.read_bytes() == before


def test_output_is_sorted_after_shifting(make_vcf: MakeVCF, fasta: Path) -> None:
    path = make_vcf(["1 14 . T A . . .", "1 17 . TT T . . ."])
    result = normalize_dataset(read_vcf(path), ReferenceGenome(fasta), NormalizationConfig())
    assert [r[1] for r in result.records] == ["12", "14"]


def test_without_decomposition(make_vcf: MakeVCF, fasta: Path) -> None:
    path = make_vcf(["1 17 . TT T,TTT . . ."])
    result = normalize_dataset(read_vcf(path), ReferenceGenome(fasta), NormalizationConfig(decompose=False))
    assert result.records[0][1:5] == ["12", ".", "GT", "G,GTT"]


def test_mismatched_reference_is_refused(make_vcf: MakeVCF, fasta: Path) -> None:
    reference = ReferenceGenome(fasta)
    bad = read_vcf(make_vcf(["1 2 . C G . . .", "1 17 . TT T . . ."]))
    with pytest.raises(ReferenceMismatchError, match="1 of 2 REF alleles"):
        normalize_dataset(bad, reference, NormalizationConfig())
    result = normalize_dataset(bad, reference, NormalizationConfig(on_ref_mismatch="skip"))
    assert result.records[0][1:5] == ["2", ".", "C", "G"]
    assert result.log.loc[0, "actions"] == "ref_mismatch_skipped"
    assert result.summary["n_ref_mismatch"] == 1
    with pytest.raises(ReferenceMismatchError, match="does not belong"):
        normalize_dataset(
            read_vcf(make_vcf(["7 2 . C G . . ."])), reference, NormalizationConfig(on_ref_mismatch="skip")
        )
