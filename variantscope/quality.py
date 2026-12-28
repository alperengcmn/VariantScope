"""Descriptive quality assessment. Nothing here removes a variant.

Hard filtering lives in :mod:`variantscope.filtering`; this module only measures.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from variantscope.models import Genotype, GenotypeClass, VariantRecord
from variantscope.statistics import allele_balance_test, describe


def allele_balance(genotype: Genotype, ad_text: str | None, n_alleles: int) -> tuple[int, int] | None:
    """Reads supporting the higher-numbered called allele, and both alleles together.

    Defined for fully called diploid heterozygotes with a complete ``AD`` field. For
    ``0/1`` the ratio is ALT/(REF+ALT); for ``1/2`` it is allele 2/(1+2).
    """
    if ad_text is None or genotype.ploidy != 2 or genotype.genotype_class is not GenotypeClass.HET:
        return None
    parts = ad_text.split(",")
    if len(parts) != n_alleles or not all(p.isdigit() for p in parts):
        return None
    low, high = sorted(genotype.called)
    total = int(parts[low]) + int(parts[high])
    return (int(parts[high]), total) if total else None


@dataclass(frozen=True, slots=True)
class SiteQuality:
    """Descriptive quality metrics of one site."""

    site_depth: float | None
    mean_depth: float | None
    mean_gq: float | None
    het_allele_balance: float | None
    allele_balance_p: float | None


def site_quality(record: VariantRecord, genotypes: Sequence[Genotype]) -> SiteQuality:
    """Depth, genotype quality and pooled heterozygote allele balance.

    Depth and GQ are averaged over samples with at least one called allele.
    """
    called = [bool(g.called) for g in genotypes]

    def mean(key: str) -> float | None:
        values = [v for v, c in zip(record.format_floats(key), called, strict=True) if c and v is not None]
        return sum(values) / len(values) if values else None

    depth_text = record.info_str("DP")
    try:
        depth = float(depth_text) if depth_text else None
    except ValueError:
        depth = None
    if not genotypes:
        return SiteQuality(depth, None, None, None, None)
    alt = total = 0
    for genotype, ad in zip(genotypes, record.format_values("AD"), strict=True):
        if balance := allele_balance(genotype, ad, len(record.alts) + 1):
            alt += balance[0]
            total += balance[1]
    return SiteQuality(depth, mean("DP"), mean("GQ"), alt / total if total else None, allele_balance_test(alt, total))


def robust_outliers(values: Sequence[float | None], threshold: float = 3.5) -> list[bool]:
    """Flag values whose modified z-score (median/MAD) exceeds ``threshold``."""
    known = np.asarray([v for v in values if v is not None], dtype=float)
    if known.size < 5:
        return [False] * len(values)
    median = float(np.median(known))
    mad = float(np.median(np.abs(known - median)))
    if mad == 0:
        return [False] * len(values)
    return [v is not None and abs(0.6745 * (v - median) / mad) > threshold for v in values]


def summarize_quality(records: Sequence[VariantRecord], sites: pd.DataFrame) -> dict[str, object]:
    """Dataset-level quality description, including FILTER column usage."""
    filters: dict[str, int] = {}
    for record in records:
        for name in record.filters or (". (no filter applied)",):
            filters[name] = filters.get(name, 0) + 1

    def column(name: str) -> list[float]:
        return [float(v) for v in sites[name].dropna()] if name in sites else []

    return {
        "qual": describe(column("qual")),
        "n_missing_qual": sum(r.qual is None for r in records),
        "site_depth": describe(column("site_depth")),
        "mean_genotype_depth": describe(column("mean_depth")),
        "mean_genotype_quality": describe(column("mean_gq")),
        "het_allele_balance": describe(column("het_allele_balance")),
        "filter_column": dict(sorted(filters.items())),
    }
