"""Allele counts and frequencies.

``AN`` is the number of called alleles summed over samples. A diploid call
contributes two alleles, a haploid call one, ``./1`` one, ``./.`` none. Every
frequency in this module is divided by ``AN`` and undefined (``None``) if ``AN = 0``.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass

from variantscope.models import Genotype, VariantRecord


@dataclass(frozen=True, slots=True)
class AlleleFrequencies:
    """Allele counts of one site. ``counts[0]`` is REF, ``counts[i]`` the i-th ALT."""

    counts: tuple[int, ...] | None
    an: int | None
    alt_frequencies: tuple[float | None, ...]
    source: str

    @property
    def ref_frequency(self) -> float | None:
        """REF allele count divided by AN."""
        if self.source == "INFO_AF":
            known = [f for f in self.alt_frequencies if f is not None]
            return max(0.0, 1 - sum(known)) if known and len(known) == len(self.alt_frequencies) else None
        return self.counts[0] / self.an if self.counts and self.an else None

    @property
    def all_frequencies(self) -> tuple[float, ...] | None:
        """REF followed by ALT frequencies, or ``None`` if any is undefined."""
        values = (self.ref_frequency, *self.alt_frequencies)
        defined = tuple(v for v in values if v is not None)
        return defined if len(defined) == len(values) else None

    @property
    def maf(self) -> float | None:
        """Minor allele frequency ``min(p, 1 - p)``; defined for one ALT allele only."""
        freqs = self.all_frequencies
        return min(freqs) if freqs and len(freqs) == 2 else None

    @property
    def nonmajor_frequency(self) -> float | None:
        """``1 - max(p_i)``. Equals the MAF at a biallelic site."""
        freqs = self.all_frequencies
        return 1 - max(freqs) if freqs else None


def allele_frequencies(genotypes: Sequence[Genotype], n_alt: int) -> AlleleFrequencies:
    """Compute allele-specific counts and frequencies from genotypes."""
    counts = [0] * (n_alt + 1)
    for genotype, n in Counter(genotypes).items():
        for allele in genotype.called:
            counts[allele] += n
    an = sum(counts)
    alt = tuple(c / an if an else None for c in counts[1:])
    return AlleleFrequencies(tuple(counts), an, alt, "genotypes")


def frequencies_from_info(record: VariantRecord) -> AlleleFrequencies:
    """Fallback for sites-only records: INFO ``AC``/``AN``, else ``AF``.

    The ``source`` attribute states where the numbers came from; they are never mixed
    with genotype-derived values within a record.
    """
    n_alt = len(record.alts)
    undefined = AlleleFrequencies(None, None, (None,) * n_alt, "unavailable")
    if not n_alt:
        return undefined
    ac_text, an_text = record.info_str("AC"), record.info_str("AN")
    if ac_text and an_text and an_text.isdigit():
        parts = ac_text.split(",")
        an = int(an_text)
        if len(parts) == n_alt and all(p.isdigit() for p in parts) and sum(map(int, parts)) <= an:
            alt_counts = [int(p) for p in parts]
            freqs = tuple(c / an if an else None for c in alt_counts)
            return AlleleFrequencies((an - sum(alt_counts), *alt_counts), an, freqs, "INFO_AC_AN")
    if af_text := record.info_str("AF"):
        values: list[float | None] = []
        for part in af_text.split(","):
            try:
                value = float(part)
            except ValueError:
                value = -1.0
            values.append(value if 0 <= value <= 1 else None)
        if len(values) == n_alt:
            return AlleleFrequencies(None, None, tuple(values), "INFO_AF")
    return undefined


def record_frequencies(record: VariantRecord, genotypes: Sequence[Genotype]) -> AlleleFrequencies:
    """Genotype-derived frequencies when genotypes exist, INFO values otherwise."""
    if genotypes:
        return allele_frequencies(genotypes, len(record.alts))
    return frequencies_from_info(record)
