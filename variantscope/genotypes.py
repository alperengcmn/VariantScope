"""Genotype analysis at site and sample level.

Denominators
------------
* genotype frequencies: fully called genotypes at the site
* missing rate: all samples; a call with any missing allele is not fully called
* observed heterozygosity: fully called genotypes with ploidy >= 2
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field

import pandas as pd

from variantscope.classification import SiteClass
from variantscope.models import NON_VARIANT_TYPES, Genotype, GenotypeClass, VariantRecord, VariantType
from variantscope.utils import ratio

CALLED_CLASSES = (
    GenotypeClass.HOM_REF,
    GenotypeClass.HET,
    GenotypeClass.HOM_ALT,
    GenotypeClass.HAPLOID_REF,
    GenotypeClass.HAPLOID_ALT,
)


@dataclass(frozen=True)
class GenotypeSummary:
    """Genotype counts of one site."""

    counts: dict[GenotypeClass, int]
    n_samples: int
    phased: int
    het_alt_alt: int
    ploidies: dict[int, int]
    polyploid_or_diploid_called: int

    @property
    def called(self) -> int:
        """Fully called genotypes."""
        return sum(self.counts[c] for c in CALLED_CLASSES)

    @property
    def missing_rate(self) -> float | None:
        """Share of samples that are not fully called."""
        return ratio(self.n_samples - self.called, self.n_samples)

    @property
    def observed_heterozygosity(self) -> float | None:
        """Heterozygotes over fully called genotypes with ploidy >= 2."""
        return ratio(self.counts[GenotypeClass.HET], self.polyploid_or_diploid_called)

    def frequencies(self) -> dict[GenotypeClass, float | None]:
        """Genotype frequencies among fully called genotypes."""
        return {c: ratio(self.counts[c], self.called) for c in CALLED_CLASSES}


def summarize_genotypes(genotypes: Sequence[Genotype]) -> GenotypeSummary:
    """Count genotype classes at one site."""
    counts = dict.fromkeys(GenotypeClass, 0)
    ploidies: Counter[int] = Counter()
    phased = het_alt = multi = 0
    for genotype, n in Counter(genotypes).items():
        kind = genotype.genotype_class
        counts[kind] += n
        phased += n if genotype.phased else 0
        if genotype.is_fully_called:
            ploidies[genotype.ploidy] += n
            multi += n if genotype.ploidy > 1 else 0
        if kind is GenotypeClass.HET and 0 not in genotype.alleles:
            het_alt += n
    return GenotypeSummary(counts, len(genotypes), phased, het_alt, dict(sorted(ploidies.items())), multi)


@dataclass
class _Tally:
    classes: Counter[GenotypeClass] = field(default_factory=Counter)
    carried: Counter[VariantType] = field(default_factory=Counter)
    ploidies: Counter[int] = field(default_factory=Counter)
    phased: int = 0
    called_multi: int = 0
    variant_sites: int = 0
    multiallelic_sites: int = 0
    singletons: int = 0
    transitions: int = 0
    transversions: int = 0
    called_alleles: int = 0
    alt_alleles: int = 0
    dp: list[float] = field(default_factory=list)
    gq: list[float] = field(default_factory=list)


def sample_statistics(
    records: Sequence[VariantRecord],
    classes: Sequence[SiteClass],
    genotypes: Sequence[Sequence[Genotype]],
    samples: Sequence[str],
) -> pd.DataFrame:
    """Per-sample genotype summary and variant burden.

    A *variant site* is one where the sample carries at least one ALT allele that
    represents sequence change (``*`` and gVCF placeholders excluded). Per-type counts
    count distinct ALT alleles carried, once per site regardless of dosage. A
    singleton is an ALT allele seen exactly once among all called alleles.
    """
    tallies = [_Tally() for _ in samples]
    for record, site, calls in zip(records, classes, genotypes, strict=True):
        if not calls:
            continue
        allele_counts: Counter[int] = Counter()
        for genotype, n in Counter(calls).items():
            for number in genotype.called:
                allele_counts[number] += n
        depths, qualities = record.format_floats("DP"), record.format_floats("GQ")
        for i, genotype in enumerate(calls):
            tally = tallies[i]
            tally.classes[genotype.genotype_class] += 1
            tally.phased += genotype.phased
            called = genotype.called
            if not called:
                continue
            if (depth := depths[i]) is not None:
                tally.dp.append(depth)
            if (quality := qualities[i]) is not None:
                tally.gq.append(quality)
            tally.called_alleles += len(called)
            if genotype.is_fully_called:
                tally.ploidies[genotype.ploidy] += 1
                tally.called_multi += genotype.ploidy > 1
            carried = {a for a in called if a}
            if not carried:
                continue
            tally.alt_alleles += sum(1 for a in called if a)
            real = [site.alleles[a - 1] for a in carried if site.alleles[a - 1].type not in NON_VARIANT_TYPES]
            tally.variant_sites += bool(real)
            tally.multiallelic_sites += bool(real) and site.multiallelic
            tally.singletons += sum(
                allele_counts[a] == 1 and site.alleles[a - 1].type not in NON_VARIANT_TYPES for a in carried
            )
            for allele in real:
                tally.carried[allele.type] += 1
                tally.transitions += allele.substitution == "transition"
                tally.transversions += allele.substitution == "transversion"
    return pd.DataFrame([_row(name, tally) for name, tally in zip(samples, tallies, strict=True)])


def _mean(values: list[float]) -> float | None:
    return sum(values) / len(values) if values else None


def _row(name: str, tally: _Tally) -> dict[str, object]:
    total = sum(tally.classes.values())
    called = sum(tally.classes[c] for c in CALLED_CLASSES)
    row: dict[str, object] = {"sample": name, "n_genotypes": total, "n_called": called}
    row |= {f"n_{c.value}": tally.classes[c] for c in GenotypeClass}
    row |= {
        "missing_rate": ratio(total - called, total),
        "heterozygosity": ratio(tally.classes[GenotypeClass.HET], tally.called_multi),
        "n_phased": tally.phased,
        "ploidies": ",".join(str(p) for p in sorted(tally.ploidies)) or None,
        "n_variant_sites": tally.variant_sites,
        "n_multiallelic_variant_sites": tally.multiallelic_sites,
        "n_alt_alleles": tally.alt_alleles,
        "n_called_alleles": tally.called_alleles,
        "alt_allele_fraction": ratio(tally.alt_alleles, tally.called_alleles),
        "n_snp": tally.carried[VariantType.SNP],
        "n_insertion": tally.carried[VariantType.INSERTION],
        "n_deletion": tally.carried[VariantType.DELETION],
        "n_mnp": tally.carried[VariantType.MNP],
        "n_complex": tally.carried[VariantType.COMPLEX],
        "n_structural": tally.carried[VariantType.SYMBOLIC] + tally.carried[VariantType.BREAKEND],
        "transitions": tally.transitions,
        "transversions": tally.transversions,
        "ts_tv_ratio": ratio(tally.transitions, tally.transversions),
        "n_singletons": tally.singletons,
        "mean_depth": _mean(tally.dp),
        "mean_gq": _mean(tally.gq),
    }
    return row
