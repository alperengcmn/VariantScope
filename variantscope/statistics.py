"""Statistical primitives, independent of VCF data structures."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray
from scipy import stats


def hwe_exact(n_hom_ref: int, n_het: int, n_hom_alt: int) -> float:
    """Exact Hardy-Weinberg test (Wigginton et al. 2005).

    Two-sided p-value: the summed probability of all heterozygote counts that are no
    more likely than the observed one, conditional on the allele counts. Returns 1.0
    for a monomorphic site.
    """
    if min(n_hom_ref, n_het, n_hom_alt) < 0:
        raise ValueError("genotype counts must be non-negative")
    n = n_hom_ref + n_het + n_hom_alt
    if n == 0:
        raise ValueError("at least one genotype is required")
    rare = 2 * min(n_hom_ref, n_hom_alt) + n_het
    hets = np.arange(rare % 2, rare + 1, 2)
    hom_rare = (rare - hets) // 2
    hom_common = n - hets - hom_rare
    log_p = hets * math.log(2) - (_log_factorial(hets) + _log_factorial(hom_rare) + _log_factorial(hom_common))
    p = np.exp(log_p - log_p.max())
    p /= p.sum()
    observed = p[np.searchsorted(hets, n_het)]
    return float(min(1.0, p[p <= observed * (1 + 1e-9)].sum()))


def _log_factorial(values: NDArray[np.int64]) -> NDArray[np.float64]:
    from scipy.special import gammaln

    return np.asarray(gammaln(values + 1.0), dtype=np.float64)


def expected_heterozygosity(allele_counts: Sequence[int], unbiased: bool = True) -> float | None:
    """Gene diversity ``1 - sum(p_i^2)`` over all alleles.

    ``unbiased`` applies Nei's (1978) small-sample factor ``AN / (AN - 1)``.
    ``None`` when undefined.
    """
    total = sum(allele_counts)
    if total == 0 or (unbiased and total < 2):
        return None
    diversity = 1.0 - sum((c / total) ** 2 for c in allele_counts)
    return diversity * total / (total - 1) if unbiased else diversity


def hudson_fst_components(ac1: int, an1: int, ac2: int, an2: int) -> tuple[float, float] | None:
    """Numerator and denominator of Hudson's FST for one biallelic site.

    Form given by Bhatia et al. (2013), eq. 10. ``None`` if a population has fewer
    than two called alleles.
    """
    if an1 < 2 or an2 < 2:
        return None
    p1, p2 = ac1 / an1, ac2 / an2
    numerator = (p1 - p2) ** 2 - p1 * (1 - p1) / (an1 - 1) - p2 * (1 - p2) / (an2 - 1)
    denominator = p1 * (1 - p2) + p2 * (1 - p1)
    return numerator, denominator


def ratio_of_averages(components: Sequence[tuple[float, float]]) -> float | None:
    """Combine per-site FST components as ``sum(numerators) / sum(denominators)``."""
    denominator = math.fsum(d for _, d in components)
    return math.fsum(n for n, _ in components) / denominator if denominator > 0 else None


def benjamini_hochberg(p_values: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values in input order."""
    p = np.asarray(p_values, dtype=float)
    if p.size == 0:
        return []
    order = np.argsort(p)
    scaled = p[order] * p.size / np.arange(1, p.size + 1)
    adjusted = np.minimum.accumulate(scaled[::-1])[::-1].clip(max=1.0)
    out = np.empty_like(adjusted)
    out[order] = adjusted
    return [float(v) for v in out]


def fisher_allele_test(ac1: int, an1: int, ac2: int, an2: int) -> float | None:
    """Two-sided Fisher exact test on a 2x2 table of allele counts."""
    if an1 == 0 or an2 == 0:
        return None
    return float(stats.fisher_exact([[ac1, an1 - ac1], [ac2, an2 - ac2]]).pvalue)


def allele_balance_test(alt_reads: int, total_reads: int) -> float | None:
    """Two-sided exact binomial test of ``p = 0.5`` for reads pooled over heterozygotes."""
    if total_reads == 0:
        return None
    return float(stats.binomtest(alt_reads, total_reads, 0.5).pvalue)


def describe(values: Sequence[float]) -> dict[str, float | int | None]:
    """Count, mean, median, quartiles and range."""
    if not values:
        return dict.fromkeys(("mean", "median", "q1", "q3", "min", "max"), None) | {"n": 0}
    array = np.asarray(values, dtype=float)
    q1, median, q3 = np.percentile(array, [25, 50, 75])
    return {
        "n": int(array.size),
        "mean": float(array.mean()),
        "median": float(median),
        "q1": float(q1),
        "q3": float(q3),
        "min": float(array.min()),
        "max": float(array.max()),
    }
