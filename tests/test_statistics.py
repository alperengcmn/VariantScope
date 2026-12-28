from __future__ import annotations

from fractions import Fraction
from math import comb, factorial

import numpy as np
import pytest

from variantscope.statistics import (
    allele_balance_test,
    benjamini_hochberg,
    describe,
    expected_heterozygosity,
    fisher_allele_test,
    hudson_fst_components,
    hwe_exact,
    ratio_of_averages,
)


def exact_hwe_reference(aa: int, ab: int, bb: int) -> float:
    """Independent implementation in exact rational arithmetic."""
    n, a = aa + ab + bb, 2 * aa + ab
    total = comb(2 * n, a)

    def probability(het: int) -> Fraction:
        x, y = (a - het) // 2, (2 * n - a - het) // 2
        ways = Fraction(factorial(n), factorial(x) * factorial(het) * factorial(y))
        return ways * 2**het / total

    values = [probability(h) for h in range(a % 2, min(a, 2 * n - a) + 1, 2)]
    assert sum(values) == 1
    observed = probability(ab)
    return float(sum(v for v in values if v <= observed))


def test_hwe_against_exact_arithmetic() -> None:
    for n in range(1, 16):
        for aa in range(n + 1):
            for ab in range(n - aa + 1):
                counts = (aa, ab, n - aa - ab)
                assert hwe_exact(*counts) == pytest.approx(exact_hwe_reference(*counts), rel=1e-9), counts


def test_hwe_properties() -> None:
    assert hwe_exact(20, 0, 0) == 1
    assert hwe_exact(50, 0, 50) < 1e-20
    assert hwe_exact(3, 5, 9) == hwe_exact(9, 5, 3)
    assert 0 <= hwe_exact(20000, 5000, 400) <= 1
    with pytest.raises(ValueError, match="non-negative"):
        hwe_exact(-1, 2, 3)
    with pytest.raises(ValueError, match="at least one"):
        hwe_exact(0, 0, 0)


def test_expected_heterozygosity() -> None:
    assert expected_heterozygosity([5, 3], unbiased=False) == pytest.approx(2 * 5 / 8 * 3 / 8)
    assert expected_heterozygosity([5, 3]) == pytest.approx(30 / 64 * 8 / 7)
    assert expected_heterozygosity([4, 2, 2], unbiased=False) == pytest.approx(1 - (16 + 4 + 4) / 64)
    assert expected_heterozygosity([1]) is None
    assert expected_heterozygosity([]) is None


def test_unbiased_estimators_by_simulation() -> None:
    """Both corrections must recover the true value on average, also for tiny samples."""
    rng = np.random.default_rng(1)
    p1, p2, n = 0.3, 0.6, 6
    draws = [(int(a), int(b)) for a, b in zip(rng.binomial(n, p1, 20000), rng.binomial(n, p2, 20000), strict=True)]
    he = [expected_heterozygosity([a, n - a]) or 0.0 for a, _ in draws]
    assert np.mean(he) == pytest.approx(2 * p1 * (1 - p1), abs=0.005)
    parts = [hudson_fst_components(a, n, b, n) or (0.0, 0.0) for a, b in draws]
    truth = (p1 - p2) ** 2 / (p1 * (1 - p2) + p2 * (1 - p1))
    assert ratio_of_averages(parts) == pytest.approx(truth, abs=0.01)


def test_fst_by_hand() -> None:
    fixed = hudson_fst_components(10, 10, 0, 10)
    assert fixed == (1.0, 1.0)
    num, den = hudson_fst_components(4, 10, 6, 10) or (0, 0)
    assert num == pytest.approx(0.04 - 0.24 / 9 - 0.24 / 9)
    assert den == pytest.approx(0.4 * 0.4 + 0.6 * 0.6)
    assert hudson_fst_components(1, 1, 0, 10) is None
    assert ratio_of_averages([]) is None


def test_benjamini_hochberg() -> None:
    assert benjamini_hochberg([0.01, 0.04, 0.03, 0.005]) == pytest.approx([0.02, 0.04, 0.04, 0.02])
    assert benjamini_hochberg([]) == []
    from scipy.stats import false_discovery_control

    p = np.random.default_rng(3).uniform(size=200)
    assert benjamini_hochberg(p.tolist()) == pytest.approx(false_discovery_control(p))


def test_small_tests() -> None:
    assert fisher_allele_test(5, 10, 0, 10) == pytest.approx(0.0325, abs=1e-4)
    assert fisher_allele_test(0, 0, 1, 2) is None
    assert allele_balance_test(0, 0) is None
    assert allele_balance_test(5, 10) == 1
    assert describe([1, 2, 3, 4])["median"] == 2.5
    assert describe([])["mean"] is None
