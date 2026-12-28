from __future__ import annotations

import pytest

from tests.conftest import record
from variantscope.allele_frequency import allele_frequencies, frequencies_from_info, record_frequencies
from variantscope.models import parse_genotype


def freqs(calls: str, n_alt: int = 1):  # type: ignore[no-untyped-def]
    return allele_frequencies([parse_genotype(t) for t in calls.split()], n_alt)


def test_diploid() -> None:
    result = freqs("0/0 0/1 1/1 0/0")
    assert (result.counts, result.an) == ((5, 3), 8)
    assert result.alt_frequencies == (3 / 8,)
    assert result.ref_frequency == 5 / 8
    assert result.maf == 3 / 8


def test_af_is_not_maf() -> None:
    result = freqs("1/1 1/1 1/1 0/1")
    assert result.alt_frequencies == (7 / 8,)
    assert result.maf == pytest.approx(1 / 8)


def test_missing_alleles_leave_the_denominator() -> None:
    assert freqs("0/1 ./. ./1").an == 3
    assert freqs("0/1 ./. ./1").alt_frequencies == (2 / 3,)


def test_mixed_ploidy() -> None:
    result = freqs("0/1 1 0 0/0/1/1")
    assert (result.counts, result.an) == ((4, 4), 8)


def test_multiallelic() -> None:
    result = freqs("0/1 1/2 0/2 0/0", n_alt=2)
    assert result.counts == (4, 2, 2)
    assert result.alt_frequencies == (0.25, 0.25)
    assert result.maf is None  # no biallelic interpretation is forced
    assert result.nonmajor_frequency == 0.5
    assert sum(result.all_frequencies) == 1


def test_undefined_and_monomorphic() -> None:
    empty = freqs("./. ./.")
    assert (empty.an, empty.alt_frequencies, empty.maf, empty.ref_frequency) == (0, (None,), None, None)
    absent = freqs("0/0 0/0")
    assert (absent.alt_frequencies, absent.maf) == ((0.0,), 0.0)
    assert freqs("0/0", n_alt=0).alt_frequencies == ()


@pytest.mark.parametrize(
    ("row", "source", "alt"),
    [
        ("1 1 . A G . . AC=3;AN=12;AF=0.9", "INFO_AC_AN", (0.25,)),
        ("1 1 . A G,T . . AC=3,3;AN=12", "INFO_AC_AN", (0.25, 0.25)),
        ("1 1 . A G,T . . AF=0.1,0.2", "INFO_AF", (0.1, 0.2)),
        ("1 1 . A G . . AF=.", "unavailable", (None,)),
        ("1 1 . A G . . AF=7", "INFO_AF", (None,)),
        ("1 1 . A G . . AF=x", "INFO_AF", (None,)),
        ("1 1 . A G,T . . AF=0.1", "unavailable", (None, None)),
        ("1 1 . A G . . AC=9;AN=2", "unavailable", (None,)),
        ("1 1 . A . . . AC=9;AN=2", "unavailable", ()),
    ],
)
def test_info_fallback(row: str, source: str, alt: tuple[float | None, ...]) -> None:
    result = frequencies_from_info(record(row))
    assert (result.source, result.alt_frequencies) == (source, alt)


def test_info_af_reference_share() -> None:
    result = frequencies_from_info(record("1 1 . A G,T . . AF=0.1,0.2"))
    assert result.ref_frequency == pytest.approx(0.7)
    assert result.maf is None


def test_genotypes_take_precedence_over_info() -> None:
    row = record("1 1 . A G . . AC=9;AN=10 GT 0/1 0/0")
    assert record_frequencies(row, row.genotypes).alt_frequencies == (0.25,)
    assert record_frequencies(row, row.genotypes).source == "genotypes"
