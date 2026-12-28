from __future__ import annotations

import itertools

import pytest

from tests.conftest import record
from variantscope.classification import (
    classify_allele,
    classify_record,
    substitution_class,
    summarize_classes,
    trim_alleles,
)
from variantscope.config import ClassificationConfig
from variantscope.models import MIXED, VariantType


@pytest.mark.parametrize(
    ("ref", "alt", "kind", "change"),
    [
        ("A", "G", VariantType.SNP, 0),
        ("a", "g", VariantType.SNP, 0),
        ("ACG", "ATG", VariantType.SNP, 0),  # SNP written with context
        ("AT", "GC", VariantType.MNP, 0),
        ("ACG", "TCT", VariantType.MNP, 0),
        ("A", "AT", VariantType.INSERTION, 1),
        ("A", "TA", VariantType.INSERTION, 1),
        ("ATT", "ATTT", VariantType.INSERTION, 1),
        ("AT", "A", VariantType.DELETION, -1),
        ("CTTT", "CT", VariantType.DELETION, -2),
        ("AC", "G", VariantType.COMPLEX, -1),
        ("ACG", "TT", VariantType.COMPLEX, -1),
        ("A", "GT", VariantType.COMPLEX, 1),
        ("A", "A", VariantType.IDENTICAL, 0),
        ("A", "<DEL>", VariantType.SYMBOLIC, None),
        ("A", "<INS:ME:ALU>", VariantType.SYMBOLIC, None),
        ("A", "<*>", VariantType.REFERENCE_PLACEHOLDER, None),
        ("A", "<NON_REF>", VariantType.REFERENCE_PLACEHOLDER, None),
        ("A", "*", VariantType.SPANNING_DELETION, None),
        ("G", "G]17:198982]", VariantType.BREAKEND, None),
        ("T", ".T", VariantType.BREAKEND, None),
        ("A", ".", VariantType.NO_ALT, None),
    ],
)
def test_allele_classes(ref: str, alt: str, kind: VariantType, change: int | None) -> None:
    result = classify_allele(ref, alt)
    assert result.type is kind
    assert result.length_change == change


def test_all_twelve_substitutions() -> None:
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for ref, alt in itertools.permutations("ACGT", 2):
        expected = "transition" if (ref, alt) in transitions else "transversion"
        assert substitution_class(ref, alt) == classify_allele(ref, alt).substitution == expected
    assert substitution_class("A", "N") is None
    assert substitution_class("A", "A") is None


def test_symbolic_variants_are_never_snps_or_indels() -> None:
    for alt in ("<DEL>", "<INS>", "<DUP>", "<INV>", "<CNV>", "N[1:5[", "<*>", "*"):
        kind = classify_allele("N", alt).type
        assert not kind.is_indel
        assert kind is not VariantType.SNP


def test_trim() -> None:
    assert trim_alleles("CTTT", "CT") == (1, "TT", "")
    assert trim_alleles("ACG", "ATG") == (1, "C", "T")
    assert trim_alleles("A", "A") == (0, "", "")


def test_configurable_rules() -> None:
    assert classify_allele("AT", "GC", ClassificationConfig(mnp_policy="complex")).type is VariantType.COMPLEX
    raw = ClassificationConfig(trim_alleles=False)
    assert classify_allele("ACG", "ATG", raw).type is VariantType.MNP
    assert classify_allele("A", "AT", raw).type is VariantType.INSERTION
    assert classify_allele("AT", "A", raw).type is VariantType.DELETION
    assert classify_allele("A", "A" + "T" * 50).sv_sized
    assert not classify_allele("A", "A" + "T" * 49).sv_sized
    assert classify_allele("A", "AT", ClassificationConfig(sv_length_threshold=1)).sv_sized


def test_site_labels() -> None:
    same = classify_record(record("1 1 . A G,T . . ."))
    assert (same.site_type, same.multiallelic, same.transitions, same.transversions) == ("SNP", True, 1, 1)
    assert classify_record(record("1 1 . A G,AT . . .")).site_type == MIXED
    star = classify_record(record("1 1 . A G,* . . ."))
    assert (star.site_type, star.multiallelic) == ("SNP", True)
    gvcf = classify_record(record("1 1 . A G,<NON_REF> . . ."))
    assert (gvcf.site_type, gvcf.multiallelic) == ("SNP", False)
    assert classify_record(record("1 1 . A . . . .")).site_type == "no_alt"
    assert classify_record(record("1 1 . A * . . .")).site_type == "spanning_deletion"


def test_summary() -> None:
    rows = [
        "1 1 . A G,T . . .",
        "1 2 . A AT . . .",
        "1 3 . AT A . . .",
        "1 4 . C T . . .",
        "1 5 . C . . . .",
        "1 6 . A N . . .",
    ]
    summary = summarize_classes(classify_record(record(r)) for r in rows)
    assert summary["n_sites"] == 6
    assert summary["site_types"] == {"SNP": 3, "deletion": 1, "insertion": 1, "no_alt": 1}
    assert summary["allele_types"] == {"SNP": 4, "deletion": 1, "insertion": 1}
    assert summary["ts_tv_ratio"] == 2.0
    assert summary["ambiguous_snp_alleles"] == 1
    assert (summary["n_biallelic_sites"], summary["n_multiallelic_sites"]) == (4, 1)
    assert summary["indel_length_counts"] == {"-1": 1, "1": 1}
    assert summarize_classes([classify_record(record("1 4 . C T . . ."))])["ts_tv_ratio"] is None
