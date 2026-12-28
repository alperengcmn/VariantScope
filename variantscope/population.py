"""Sample- and population-level comparison.

Populations are only ever those the user defines in a metadata file. Nothing here
infers ancestry or structure from genotypes. Statistics whose requirements are not met
are omitted, and the reason is recorded.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from variantscope.allele_frequency import allele_frequencies
from variantscope.config import PopulationConfig
from variantscope.exceptions import InputFileError
from variantscope.genotypes import summarize_genotypes
from variantscope.models import Genotype, GenotypeClass, VariantRecord
from variantscope.statistics import (
    benjamini_hochberg,
    expected_heterozygosity,
    fisher_allele_test,
    hudson_fst_components,
    hwe_exact,
    ratio_of_averages,
)


@dataclass
class PopulationResult:
    """Outputs of the population comparison."""

    summary: pd.DataFrame
    site_comparisons: pd.DataFrame
    fst: pd.DataFrame
    notes: list[str] = field(default_factory=list)


def read_metadata(path: Path, samples: Sequence[str], config: PopulationConfig) -> tuple[pd.DataFrame, list[str]]:
    """Read CSV/TSV sample metadata and align it with the VCF samples.

    Returns the rows matching VCF samples and notes about any disagreement.
    """
    if not path.is_file():
        raise InputFileError(f"Metadata file not found: {path}")
    separator = "," if path.suffix.lower() == ".csv" else "\t"
    try:
        frame = pd.read_csv(path, sep=separator, dtype=str, keep_default_na=False)
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError) as error:
        raise InputFileError(f"Cannot read metadata {path.name}: {error}") from error
    key = config.sample_column
    if key not in frame.columns:
        raise InputFileError(f"{path.name} has no {key!r} column; columns are: {', '.join(frame.columns)}")
    repeated = sorted(frame.loc[frame[key].duplicated(), key].unique())
    if repeated:
        raise InputFileError(f"{path.name} lists sample(s) more than once: {', '.join(repeated)}")
    notes = []
    absent = [s for s in samples if s not in set(frame[key])]
    extra = [s for s in frame[key] if s not in set(samples)]
    if len(absent) == len(samples):
        raise InputFileError(f"No sample in {path.name} matches the VCF sample identifiers")
    if absent:
        notes.append(f"{len(absent)} VCF sample(s) have no metadata: {', '.join(absent[:5])}")
    if extra:
        notes.append(f"{len(extra)} metadata sample(s) are not in the VCF: {', '.join(extra[:5])}")
    order = {s: i for i, s in enumerate(samples)}
    matched = frame[frame[key].isin(order)].sort_values(key, key=lambda c: c.map(order)).reset_index(drop=True)
    return matched, notes


def population_groups(metadata: pd.DataFrame, samples: Sequence[str], config: PopulationConfig) -> dict[str, list[int]]:
    """Map each population to the column indices of its samples."""
    if config.population_column not in metadata.columns:
        return {}
    index = {s: i for i, s in enumerate(samples)}
    groups: dict[str, list[int]] = {}
    for sample, name in metadata[[config.sample_column, config.population_column]].itertuples(index=False):
        if name:
            groups.setdefault(name, []).append(index[sample])
    return dict(sorted(groups.items()))


@dataclass(frozen=True, slots=True)
class HeterozygosityStats:
    """Diploid heterozygosity and HWE at one site. Undefined values are ``None``."""

    n_diploid: int
    observed: float | None
    expected: float | None
    hwe_p: float | None


def diploid_heterozygosity(
    record: VariantRecord, genotypes: Sequence[Genotype], config: PopulationConfig
) -> HeterozygosityStats:
    """Observed and expected heterozygosity from fully called diploid genotypes.

    The HWE test is restricted to polymorphic biallelic sites outside the configured
    non-autosomal contigs, where every called genotype is diploid and at least
    ``hwe_min_samples`` are available.
    """
    diploid = [g for g in genotypes if g.ploidy == 2 and g.is_fully_called]
    if not diploid:
        return HeterozygosityStats(0, None, None, None)
    summary = summarize_genotypes(diploid)
    counts = allele_frequencies(diploid, len(record.alts)).counts or ()
    p_value = None
    others = any(g.called and g.ploidy != 2 for g in genotypes)
    suitable = (
        len(record.alts) == 1
        and record.alts[0] != "*"
        and not others
        and record.chrom not in config.non_autosomal_contigs
        and len(diploid) >= config.hwe_min_samples
        and min(counts) > 0
    )
    if suitable:
        c = summary.counts
        p_value = hwe_exact(c[GenotypeClass.HOM_REF], c[GenotypeClass.HET], c[GenotypeClass.HOM_ALT])
    return HeterozygosityStats(len(diploid), summary.observed_heterozygosity, expected_heterozygosity(counts), p_value)


def compare_populations(
    records: Sequence[VariantRecord],
    genotypes: Sequence[Sequence[Genotype]],
    groups: dict[str, list[int]],
    config: PopulationConfig,
) -> PopulationResult:
    """Compare user-defined populations.

    Allele frequency differences and FST use biallelic sites outside the configured
    non-autosomal contigs. FST is Hudson's estimator, combined across sites as a ratio
    of averages (Bhatia et al. 2013).
    """
    notes = []
    small = [name for name, members in groups.items() if len(members) < config.min_samples_per_population]
    if small:
        notes.append(
            f"Excluded from tests and FST (fewer than {config.min_samples_per_population} samples): {', '.join(small)}"
        )
    eligible = {n: m for n, m in groups.items() if n not in small}
    summary = pd.DataFrame([_population_row(n, m, records, genotypes, config) for n, m in groups.items()])
    comparisons, fst_rows = [], []
    if len(eligible) < 2:
        notes.append("Fewer than two populations are large enough: no pairwise comparison was made.")
    usable = [
        (r, g)
        for r, g in zip(records, genotypes, strict=True)
        if g and len(r.alts) == 1 and r.alts[0] != "*" and r.chrom not in config.non_autosomal_contigs
    ]
    skipped = sum(bool(g) for g in genotypes) - len(usable)
    if skipped and len(eligible) > 1:
        notes.append(f"{skipped} multiallelic or non-autosomal site(s) are not used for pairwise tests and FST.")
    counts = {
        name: [allele_frequencies([g[i] for i in members], 1).counts or (0, 0) for _, g in usable]
        for name, members in eligible.items()
    }
    for a, b in combinations(eligible, 2):
        rows, components = [], []
        for (record, _), ca, cb in zip(usable, counts[a], counts[b], strict=True):
            an_a, an_b = sum(ca), sum(cb)
            if not an_a or not an_b or not 0 < ca[1] + cb[1] < an_a + an_b:
                continue
            if site := hudson_fst_components(ca[1], an_a, cb[1], an_b):
                components.append(site)
            rows.append(
                {
                    "population_1": a, "population_2": b, "record_index": record.index,
                    "chrom": record.chrom, "pos": record.pos, "ref": record.ref, "alt": record.alt_text,
                    "ac_1": ca[1], "an_1": an_a, "af_1": ca[1] / an_a,
                    "ac_2": cb[1], "an_2": an_b, "af_2": cb[1] / an_b,
                    "delta_af": ca[1] / an_a - cb[1] / an_b,
                    "fisher_p": fisher_allele_test(ca[1], an_a, cb[1], an_b),
                }
            )  # fmt: skip
        for row, q in zip(rows, benjamini_hochberg([float(str(r["fisher_p"])) for r in rows]), strict=True):
            row["fisher_q"] = q
        comparisons.extend(rows)
        enough = len(components) >= config.min_fst_sites
        fst_rows.append(
            {
                "population_1": a, "population_2": b, "n_samples_1": len(eligible[a]), "n_samples_2": len(eligible[b]),
                "n_sites": len(components), "fst_hudson": ratio_of_averages(components) if enough else None,
                "mean_abs_delta_af": float(np.mean([abs(float(str(r["delta_af"]))) for r in rows])) if rows else None,
            }
        )  # fmt: skip
        if not enough:
            notes.append(
                f"FST {a} vs {b} not reported: {len(components)} usable sites, {config.min_fst_sites} required."
            )
    return PopulationResult(summary, pd.DataFrame(comparisons), pd.DataFrame(fst_rows), notes)


def _population_row(
    name: str,
    members: list[int],
    records: Sequence[VariantRecord],
    genotypes: Sequence[Sequence[Genotype]],
    config: PopulationConfig,
) -> dict[str, object]:
    totals = dict.fromkeys(GenotypeClass, 0)
    observed, expected = [], []
    segregating = private = calls_total = 0
    inside = set(members)
    for record, calls in zip(records, genotypes, strict=True):
        if not calls:
            continue
        own = [calls[i] for i in members]
        summary = summarize_genotypes(own)
        calls_total += len(own)
        for kind, n in summary.counts.items():
            totals[kind] += n
        counts = allele_frequencies(own, len(record.alts)).counts or ()
        segregating += sum(c > 0 for c in counts) > 1
        outside = {a for i, g in enumerate(calls) if i not in inside for a in g.called}
        private += sum(c > 0 and a not in outside for a, c in enumerate(counts) if a > 0)
        stats = diploid_heterozygosity(record, own, config)
        if (
            stats.observed is not None
            and stats.expected is not None
            and record.chrom not in config.non_autosomal_contigs
        ):
            observed.append(stats.observed)
            expected.append(stats.expected)
    row: dict[str, object] = {"population": name, "n_samples": len(members)}
    row |= {f"n_{k.value}": v for k, v in totals.items()}
    not_called = totals[GenotypeClass.MISSING] + totals[GenotypeClass.PARTIAL]
    ho = float(np.mean(observed)) if observed else None
    he = float(np.mean(expected)) if expected else None
    row |= {
        "missing_rate": not_called / calls_total if calls_total else None,
        "segregating_sites": segregating,
        "private_alt_alleles": private,
        "n_heterozygosity_sites": len(observed),
        "mean_observed_heterozygosity": ho,
        "mean_expected_heterozygosity": he,
        "inbreeding_coefficient": 1 - ho / he if ho is not None and he else None,
    }
    return row


def pairwise_samples(
    genotypes: Sequence[Sequence[Genotype]], samples: Sequence[str], config: PopulationConfig
) -> tuple[pd.DataFrame, list[str]]:
    """Genotype concordance and identity-by-state for every pair of samples.

    Only sites where both samples have a fully called diploid genotype count; phase is
    ignored. ``ibs`` is the mean fraction of alleles shared (0, 0.5 or 1 per site).
    Multiallelic sites are included.
    """
    n = len(samples)
    if n < 2:
        return pd.DataFrame(), ["Pairwise comparison needs at least two samples."]
    if n > config.max_pairwise_samples:
        return pd.DataFrame(), [
            f"Pairwise comparison skipped: {n} samples exceed the limit of {config.max_pairwise_samples}."
        ]
    sites = [calls for calls in genotypes if calls]
    low = np.full((n, len(sites)), -1, dtype=np.int16)
    high = np.full((n, len(sites)), -1, dtype=np.int16)
    for j, calls in enumerate(sites):
        for i, genotype in enumerate(calls):
            if genotype.ploidy == 2 and genotype.is_fully_called:
                low[i, j], high[i, j] = sorted(genotype.called)
    rows = []
    for a, b in combinations(range(n), 2):
        both = (low[a] >= 0) & (low[b] >= 0)
        la, ha, lb, hb = low[a][both], high[a][both], low[b][both], high[b][both]
        same = (la == lb) & (ha == hb)
        partial = ~same & ((la == lb) | (la == hb) | (ha == lb) | (ha == hb))
        total = int(both.sum())
        rows.append(
            {
                "sample_1": samples[a],
                "sample_2": samples[b],
                "n_sites": total,
                "n_identical": int(same.sum()),
                "concordance": float(same.mean()) if total else None,
                "ibs": float((same + 0.5 * partial).mean()) if total else None,
            }
        )
    return pd.DataFrame(rows), []
