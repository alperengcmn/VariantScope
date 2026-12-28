"""Configurable hard filtering.

Order of operations
-------------------
1. Genotype filters (GQ, DP, allele balance) set failing calls to missing.
2. The sample filter drops samples whose missing rate, over all input sites and after
   step 1, exceeds the limit.
3. Site filters are evaluated on the remaining samples. *Every* filter is evaluated for
   every site, so a rejected variant lists all of its reasons.

Nothing is deleted: rejected records are returned with their reasons, and the input
records are never modified.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import asdict, dataclass

import pandas as pd

from variantscope.allele_frequency import record_frequencies
from variantscope.classification import SiteClass
from variantscope.config import FilterConfig
from variantscope.genotypes import summarize_genotypes
from variantscope.models import MISSING, Genotype, VariantRecord, VCFDataset
from variantscope.quality import allele_balance
from variantscope.utils import ratio


@dataclass
class FilterResult:
    """Outcome of hard filtering. Lists indexed by input record order."""

    genotypes: list[list[Genotype]]
    reasons: list[list[str]]
    kept_samples: list[int]
    sample_missing: dict[str, float | None]
    masked: dict[str, int]
    masked_total: int
    parameters: FilterConfig
    samples: list[str]

    @property
    def passed(self) -> list[int]:
        """Indices of records without a rejection reason."""
        return [i for i, r in enumerate(self.reasons) if not r]

    @property
    def dropped_samples(self) -> list[str]:
        """Samples removed by the sample missingness filter."""
        kept = set(self.kept_samples)
        return [s for i, s in enumerate(self.samples) if i not in kept]

    def summary(self) -> dict[str, object]:
        """Counts per filter. ``unique`` rejections failed that filter alone."""
        hits = Counter(reason for reasons in self.reasons for reason in reasons)
        unique = Counter(r[0] for r in self.reasons if len(r) == 1)
        return {
            "n_input": len(self.reasons),
            "n_passed": len(self.passed),
            "n_rejected": len(self.reasons) - len(self.passed),
            "rejections_per_filter": {k: {"total": hits[k], "unique": unique[k]} for k in sorted(hits)},
            "masked_genotypes": {"total": self.masked_total, "by_reason": dict(sorted(self.masked.items()))},
            "dropped_samples": self.dropped_samples,
            "parameters": asdict(self.parameters),
        }


def mask_genotypes(record: VariantRecord, config: FilterConfig) -> tuple[list[Genotype], Counter[str]]:
    """Apply genotype-level filters, returning new calls and the count per reason.

    A failing call keeps its ploidy: ``0/1`` becomes ``./.``, haploid ``1`` becomes ``.``.
    """
    genotypes = list(record.genotypes)
    reasons: Counter[str] = Counter()
    use_balance = config.min_allele_balance is not None or config.max_allele_balance is not None
    if not genotypes or (config.min_gq is None and config.min_depth is None and not use_balance):
        return genotypes, reasons
    gq, dp, ad = record.format_floats("GQ"), record.format_floats("DP"), record.format_values("AD")
    mask_absent = config.missing_format_value == "mask"
    n_alleles = len(record.alts) + 1

    def low(value: float | None, limit: float | None) -> bool:
        if limit is None:
            return False
        return mask_absent if value is None else value < limit

    for i, genotype in enumerate(genotypes):
        if not genotype.called:
            continue
        failed = []
        if low(gq[i], config.min_gq):
            failed.append("GT_LOW_GQ")
        if low(dp[i], config.min_depth):
            failed.append("GT_LOW_DEPTH")
        if use_balance and (balance := allele_balance(genotype, ad[i], n_alleles)):
            value = balance[0] / balance[1]
            lower, upper = config.min_allele_balance, config.max_allele_balance
            if (lower is not None and value < lower) or (upper is not None and value > upper):
                failed.append("GT_ALLELE_BALANCE")
        if failed:
            reasons.update(failed)
            reasons["_total"] += 1
            genotypes[i] = Genotype((None,) * genotype.ploidy, genotype.phased)
    return genotypes, reasons


def site_reasons(
    record: VariantRecord, site: SiteClass, genotypes: Sequence[Genotype], config: FilterConfig, masked: bool
) -> list[str]:
    """Evaluate every site-level filter and return the names of those that fail."""
    reasons = []
    if config.min_qual is not None and (
        config.missing_qual == "fail" if record.qual is None else record.qual < config.min_qual
    ):
        reasons.append("MISSING_QUAL" if record.qual is None else "LOW_QUAL")
    filters = record.filters
    if config.require_pass and not (config.unfiltered_is_pass if filters is None else filters == ("PASS",)):
        reasons.append("FILTER_NOT_PASS")
    if set(filters or ()) & set(config.exclude_filters):
        reasons.append("EXCLUDED_FILTER_VALUE")
    if config.include_types and site.site_type not in config.include_types:
        reasons.append("TYPE_NOT_INCLUDED")
    if site.site_type in config.exclude_types:
        reasons.append("TYPE_EXCLUDED")
    if genotypes:
        if masked and not any(g.called for g in genotypes):
            reasons.append("ALL_GENOTYPES_MASKED")
        missing = summarize_genotypes(genotypes).missing_rate
        if config.max_missing is not None and missing is not None and missing > config.max_missing:
            reasons.append("HIGH_MISSINGNESS")
    reasons.extend(_frequency_reasons(record, genotypes, config))
    return reasons


def _frequency_reasons(record: VariantRecord, genotypes: Sequence[Genotype], config: FilterConfig) -> list[str]:
    if config.min_maf is None and config.min_af is None and config.max_af is None:
        return []
    freqs = record_frequencies(record, genotypes)
    alt = [f for f in freqs.alt_frequencies if f is not None]
    if not alt:
        return ["AF_UNDEFINED"]
    reasons = []
    if config.min_maf is not None:
        minor = freqs.maf
        if len(record.alts) > 1:
            minor = freqs.nonmajor_frequency if config.multiallelic_maf == "nonmajor" else None
        if minor is not None and minor < config.min_maf:
            reasons.append("LOW_MAF")
    if config.min_af is not None and max(alt) < config.min_af:
        reasons.append("LOW_AF")
    if config.max_af is not None and min(alt) > config.max_af:
        reasons.append("HIGH_AF")
    return reasons


def apply_filters(dataset: VCFDataset, classes: Sequence[SiteClass], config: FilterConfig) -> FilterResult:
    """Run all three filtering stages on a dataset."""
    masked_calls: list[list[Genotype]] = []
    masked: Counter[str] = Counter()
    touched: list[bool] = []
    for record in dataset.records:
        calls, reasons = mask_genotypes(record, config)
        masked_calls.append(calls)
        masked.update(reasons)
        touched.append(bool(reasons))
    total = masked.pop("_total", 0)
    with_calls = [calls for calls in masked_calls if calls]
    sample_missing: dict[str, float | None] = {}
    kept = []
    for i, name in enumerate(dataset.samples):
        rate = ratio(sum(not calls[i].is_fully_called for calls in with_calls), len(with_calls))
        sample_missing[name] = rate
        if config.max_sample_missing is None or rate is None or rate <= config.max_sample_missing:
            kept.append(i)
    if len(kept) < len(dataset.samples):
        masked_calls = [[calls[i] for i in kept] if calls else [] for calls in masked_calls]
    reasons_list = [
        site_reasons(record, site, calls, config, mask)
        for record, site, calls, mask in zip(dataset.records, classes, masked_calls, touched, strict=True)
    ]
    return FilterResult(
        masked_calls, reasons_list, kept, sample_missing, dict(masked), total, config, list(dataset.samples)
    )


def decisions_table(dataset: VCFDataset, result: FilterResult) -> pd.DataFrame:
    """One row per input variant with its decision and every rejection reason."""
    return pd.DataFrame(
        {
            "line": [r.line_number for r in dataset.records],
            "chrom": [r.chrom for r in dataset.records],
            "pos": [r.pos for r in dataset.records],
            "ref": [r.ref for r in dataset.records],
            "alt": [r.alt_text for r in dataset.records],
            "qual": [r.qual for r in dataset.records],
            "decision": ["REJECTED" if r else "PASSED" for r in result.reasons],
            "reasons": [";".join(r) or "." for r in result.reasons],
        }
    )


def format_genotype(genotype: Genotype) -> str:
    """Render a genotype as GT text."""
    separator = "|" if genotype.phased else "/"
    return separator.join(MISSING if a is None else str(a) for a in genotype.alleles)


def passed_lines(dataset: VCFDataset, result: FilterResult, version: str) -> list[str]:
    """VCF lines of the passing records, with masked calls and dropped samples applied.

    Records untouched by genotype masking or sample removal are emitted verbatim. In
    the others only GT changes, and INFO AC/AN/AF are recomputed where present.
    """
    kept = result.kept_samples
    all_kept = len(kept) == len(dataset.samples)
    lines = _header(dataset, version, "passed", None if all_kept else [dataset.samples[i] for i in kept])
    for index in result.passed:
        record, calls = dataset.records[index], result.genotypes[index]
        if not calls or (all_kept and calls == record.genotypes):
            fields = record.fields if all_kept else record.fields[:9] + [record.fields[9 + i] for i in kept]
            lines.append("\t".join(fields))
            continue
        gt_index = record.format_keys.index("GT")
        columns = []
        for call, i in zip(calls, kept, strict=True):
            parts = record.sample_fields[i].split(":")
            if call != record.genotypes[i]:
                parts[gt_index] = format_genotype(call)
            columns.append(":".join(parts))
        fixed = record.fields[:9]
        fixed[7] = _refresh_info(record, calls)
        lines.append("\t".join(fixed + columns))
    return lines


def rejected_lines(dataset: VCFDataset, result: FilterResult, version: str) -> list[str]:
    """VCF lines of the rejected records, verbatim, for all original samples."""
    lines = _header(dataset, version, "rejected", None)
    lines.extend(r.to_line() for r, why in zip(dataset.records, result.reasons, strict=True) if why)
    return lines


def _header(dataset: VCFDataset, version: str, kind: str, samples: list[str] | None) -> list[str]:
    head = list(dataset.header.lines[:-1])
    head.append(f"##variantscope_filter=<Version={version},Content={kind}>")
    columns = dataset.header.lines[-1]
    if samples is not None:
        columns = "\t".join(columns.split("\t")[:9] + samples)
    return [*head, columns]


def _refresh_info(record: VariantRecord, calls: Sequence[Genotype]) -> str:
    freqs = record_frequencies(record, calls)
    counts = freqs.counts or ()
    values = {
        "AC": ",".join(str(c) for c in counts[1:]),
        "AN": str(freqs.an),
        "AF": ",".join(MISSING if f is None else f"{f:.6g}" for f in freqs.alt_frequencies),
    }
    items = []
    for item in record.fields[7].split(";"):
        key = item.partition("=")[0]
        items.append(f"{key}={values[key]}" if "=" in item and key in values and values[key] else item)
    return ";".join(items)
