"""Variant classification.

Each ALT allele is classified on its own; the site label is derived from the
alleles. Classification compares allele strings and needs no reference sequence.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass

from variantscope.config import ClassificationConfig
from variantscope.models import MIXED, NON_VARIANT_TYPES, VariantRecord, VariantType

_PURINES = frozenset("AG")
_PYRIMIDINES = frozenset("CT")
_PLACEHOLDERS = frozenset({"<*>", "<NON_REF>", "<X>"})
_DEFAULT = ClassificationConfig()


@dataclass(frozen=True, slots=True)
class AlleleClass:
    """Classification of one ALT allele.

    ``length_change`` is ``len(ALT) - len(REF)`` for sequence alleles, else ``None``.
    """

    alt: str
    type: VariantType
    substitution: str | None = None
    length_change: int | None = None
    sv_sized: bool = False


@dataclass(frozen=True, slots=True)
class SiteClass:
    """Classification of one VCF record."""

    alleles: tuple[AlleleClass, ...]
    site_type: str
    multiallelic: bool

    @property
    def transitions(self) -> int:
        """Number of ALT alleles that are transitions."""
        return sum(a.substitution == "transition" for a in self.alleles)

    @property
    def transversions(self) -> int:
        """Number of ALT alleles that are transversions."""
        return sum(a.substitution == "transversion" for a in self.alleles)


def trim_alleles(ref: str, alt: str) -> tuple[int, str, str]:
    """Remove the shared suffix, then the shared prefix.

    Returns ``(offset, ref, alt)``; ``offset`` bases were removed on the left. Either
    allele may become empty. This is a string operation, not left-alignment.
    """
    ref, alt = ref.upper(), alt.upper()
    end = 0
    while end < min(len(ref), len(alt)) and ref[-1 - end] == alt[-1 - end]:
        end += 1
    ref, alt = ref[: len(ref) - end], alt[: len(alt) - end]
    start = 0
    while start < min(len(ref), len(alt)) and ref[start] == alt[start]:
        start += 1
    return start, ref[start:], alt[start:]


def substitution_class(ref: str, alt: str) -> str | None:
    """``transition`` (A<->G, C<->T), ``transversion``, or ``None`` if ambiguous."""
    pair = {ref.upper(), alt.upper()}
    if len(pair) != 2 or not pair <= (_PURINES | _PYRIMIDINES):
        return None
    return "transition" if pair in (_PURINES, _PYRIMIDINES) else "transversion"


def classify_allele(ref: str, alt: str, config: ClassificationConfig = _DEFAULT) -> AlleleClass:
    """Classify one ALT allele against REF."""
    if alt == ".":
        return AlleleClass(alt, VariantType.NO_ALT)
    if alt == "*":
        return AlleleClass(alt, VariantType.SPANNING_DELETION)
    if alt in _PLACEHOLDERS:
        return AlleleClass(alt, VariantType.REFERENCE_PLACEHOLDER)
    if "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith("."):
        return AlleleClass(alt, VariantType.BREAKEND)
    if alt.startswith("<"):
        return AlleleClass(alt, VariantType.SYMBOLIC)
    if ref.upper() == alt.upper():
        return AlleleClass(alt, VariantType.IDENTICAL, length_change=0)
    r, a = (trim_alleles(ref, alt)[1:]) if config.trim_alleles else (ref.upper(), alt.upper())
    if not config.trim_alleles and min(len(r), len(a)) == 1 and len(r) != len(a) and r[0] == a[0]:
        # The VCF anchor base is part of the notation, not of the event.
        r, a = r[1:], a[1:]
    change = len(alt) - len(ref)
    sized = abs(change) >= config.sv_length_threshold
    if len(r) == len(a) == 1:
        return AlleleClass(alt, VariantType.SNP, substitution_class(r, a), 0)
    if len(r) == len(a):
        kind = VariantType.MNP if config.mnp_policy == "mnp" else VariantType.COMPLEX
        return AlleleClass(alt, kind, length_change=0)
    if not r:
        return AlleleClass(alt, VariantType.INSERTION, length_change=change, sv_sized=sized)
    if not a:
        return AlleleClass(alt, VariantType.DELETION, length_change=change, sv_sized=sized)
    return AlleleClass(alt, VariantType.COMPLEX, length_change=change, sv_sized=sized)


def classify_record(record: VariantRecord, config: ClassificationConfig = _DEFAULT) -> SiteClass:
    """Classify every ALT allele of a record and derive the site label.

    Spanning deletions (``*``) and gVCF placeholders do not influence the label when a
    real variant allele is present. A record is multiallelic when it lists more than
    one ALT allele, gVCF placeholders excluded.
    """
    alleles = tuple(classify_allele(record.ref, alt, config) for alt in record.alts or (".",))
    kinds = {a.type for a in alleles if a.type not in NON_VARIANT_TYPES} or {a.type for a in alleles}
    site_type = next(iter(kinds)).value if len(kinds) == 1 else MIXED
    listed = sum(a.type not in (VariantType.REFERENCE_PLACEHOLDER, VariantType.NO_ALT) for a in alleles)
    return SiteClass(alleles, site_type, listed > 1)


def summarize_classes(classes: Iterable[SiteClass]) -> dict[str, object]:
    """Aggregate counts. Sites and alleles are counted separately."""
    sites: Counter[str] = Counter()
    alleles: Counter[str] = Counter()
    alt_counts: Counter[int] = Counter()
    lengths: Counter[int] = Counter()
    ts = tv = ambiguous = multi = sv_sized = total = 0
    for site in classes:
        total += 1
        sites[site.site_type] += 1
        multi += site.multiallelic
        alt_counts[
            sum(a.type not in (VariantType.NO_ALT, VariantType.REFERENCE_PLACEHOLDER) for a in site.alleles)
        ] += 1
        for allele in site.alleles:
            if allele.type is not VariantType.NO_ALT:
                alleles[allele.type.value] += 1
            ts += allele.substitution == "transition"
            tv += allele.substitution == "transversion"
            ambiguous += allele.type is VariantType.SNP and allele.substitution is None
            sv_sized += allele.sv_sized
            if allele.type.is_indel and allele.length_change is not None:
                lengths[allele.length_change] += 1
    return {
        "n_sites": total,
        "site_types": dict(sorted(sites.items())),
        "allele_types": dict(sorted(alleles.items())),
        "n_multiallelic_sites": multi,
        "n_biallelic_sites": alt_counts[1],
        "alt_alleles_per_site": {str(k): v for k, v in sorted(alt_counts.items())},
        "transitions": ts,
        "transversions": tv,
        "ts_tv_ratio": ts / tv if tv else None,
        "ambiguous_snp_alleles": ambiguous,
        "sv_sized_indels": sv_sized,
        "indel_length_counts": {str(k): v for k, v in sorted(lengths.items())},
    }
