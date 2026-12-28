"""Core data structures shared by the analytical modules.

Coordinates follow the VCF convention everywhere: 1-based, fully closed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import StrEnum
from functools import cached_property, lru_cache

from variantscope.exceptions import RecordError

MISSING = "."


class VariantType(StrEnum):
    """Class of a single ALT allele relative to REF."""

    SNP = "SNP"
    MNP = "MNP"
    INSERTION = "insertion"
    DELETION = "deletion"
    COMPLEX = "complex"
    SYMBOLIC = "symbolic_SV"
    BREAKEND = "breakend"
    SPANNING_DELETION = "spanning_deletion"
    REFERENCE_PLACEHOLDER = "reference_placeholder"
    NO_ALT = "no_alt"
    IDENTICAL = "identical_to_ref"

    @property
    def is_indel(self) -> bool:
        """True for sequence-resolved insertions and deletions only."""
        return self in (VariantType.INSERTION, VariantType.DELETION)


#: Classes that do not describe a sequence change of their own at this site.
NON_VARIANT_TYPES = frozenset(
    {
        VariantType.SPANNING_DELETION,
        VariantType.REFERENCE_PLACEHOLDER,
        VariantType.NO_ALT,
        VariantType.IDENTICAL,
    }
)

#: Site label used when the ALT alleles of one record fall in different classes.
MIXED = "mixed"


class GenotypeClass(StrEnum):
    """Interpretation of one genotype call."""

    HOM_REF = "hom_ref"
    HET = "het"
    HOM_ALT = "hom_alt"
    HAPLOID_REF = "haploid_ref"
    HAPLOID_ALT = "haploid_alt"
    PARTIAL = "partial_missing"
    MISSING = "missing"


@dataclass(frozen=True, slots=True)
class Genotype:
    """A parsed GT value. ``None`` marks a missing allele."""

    alleles: tuple[int | None, ...]
    phased: bool

    @property
    def ploidy(self) -> int:
        """Number of allele slots written in GT."""
        return len(self.alleles)

    @property
    def called(self) -> tuple[int, ...]:
        """Alleles that are not missing."""
        return tuple(a for a in self.alleles if a is not None)

    @property
    def genotype_class(self) -> GenotypeClass:
        """Classify the call. ``1/2`` is heterozygous: its two alleles differ."""
        called = self.called
        if not called:
            return GenotypeClass.MISSING
        if len(called) < len(self.alleles):
            return GenotypeClass.PARTIAL
        if len(called) == 1:
            return GenotypeClass.HAPLOID_REF if called[0] == 0 else GenotypeClass.HAPLOID_ALT
        if len(set(called)) > 1:
            return GenotypeClass.HET
        return GenotypeClass.HOM_REF if called[0] == 0 else GenotypeClass.HOM_ALT

    @property
    def is_fully_called(self) -> bool:
        """True when no allele is missing."""
        return None not in self.alleles

    @property
    def carries_alt(self) -> bool:
        """True when at least one called allele is not REF."""
        return any(a for a in self.alleles if a)


MISSING_GENOTYPE = Genotype((None,), False)


@lru_cache(maxsize=65536)
def parse_genotype(text: str) -> Genotype:
    """Parse a GT string such as ``0/1``, ``1|0``, ``1``, ``./.`` or ``0/1/1``.

    A call counts as phased only when every separator is ``|``. The optional
    leading separator introduced in VCF 4.4 is accepted. Haploid calls are
    reported as unphased because phase is undefined for a single allele.
    """
    body = text[1:] if text[:1] in "/|" and len(text) > 1 else text
    parts = body.replace("|", "/").split("/")
    alleles: list[int | None] = []
    for part in parts:
        if part == MISSING:
            alleles.append(None)
        elif part.isascii() and part.isdigit():
            alleles.append(int(part))
        else:
            raise RecordError("BAD_GENOTYPE", f"genotype {text!r} is not a valid GT value")
    return Genotype(tuple(alleles), phased="|" in body and "/" not in body)


@dataclass(slots=True)
class HeaderField:
    """One structured INFO/FORMAT/FILTER/contig/ALT header definition."""

    id: str
    attributes: dict[str, str]

    @property
    def number(self) -> str:
        """The declared Number, or ``.`` when absent."""
        return self.attributes.get("Number", MISSING)

    @property
    def description(self) -> str:
        """The declared Description, or an empty string."""
        return self.attributes.get("Description", "")


@dataclass
class VCFHeader:
    """Parsed VCF header. ``lines`` preserves the original text."""

    lines: list[str]
    samples: list[str]
    fileformat: str | None = None
    reference: str | None = None
    info: dict[str, HeaderField] = field(default_factory=dict)
    formats: dict[str, HeaderField] = field(default_factory=dict)
    filters: dict[str, HeaderField] = field(default_factory=dict)
    alts: dict[str, HeaderField] = field(default_factory=dict)
    contigs: dict[str, HeaderField] = field(default_factory=dict)

    def contig_length(self, name: str) -> int | None:
        """Declared contig length, if any."""
        entry = self.contigs.get(name)
        value = entry.attributes.get("length", "") if entry else ""
        return int(value) if value.isdigit() else None

    @property
    def assemblies(self) -> list[str]:
        """Distinct assembly names declared on contig lines."""
        names = {c.attributes["assembly"] for c in self.contigs.values() if "assembly" in c.attributes}
        return sorted(names)


@dataclass
class VariantRecord:
    """One VCF data line. ``fields`` keeps the original columns verbatim."""

    fields: list[str]
    line_number: int
    pos: int
    alts: tuple[str, ...]
    qual: float | None
    index: int = -1

    @property
    def chrom(self) -> str:
        """Contig name."""
        return self.fields[0]

    @property
    def id(self) -> str:
        """ID column."""
        return self.fields[2]

    @property
    def ref(self) -> str:
        """REF allele as written."""
        return self.fields[3]

    @property
    def filters(self) -> tuple[str, ...] | None:
        """FILTER entries; ``None`` when no filter was applied (``.``)."""
        text = self.fields[6]
        return None if text == MISSING else tuple(text.split(";"))

    @cached_property
    def info(self) -> dict[str, str | bool]:
        """INFO as raw strings; flags map to ``True``."""
        text = self.fields[7]
        if text == MISSING:
            return {}
        parsed: dict[str, str | bool] = {}
        for item in text.split(";"):
            if item:
                key, sep, value = item.partition("=")
                parsed[key] = value if sep else True
        return parsed

    def info_str(self, key: str) -> str | None:
        """An INFO value as text, or ``None`` when absent, missing or a flag."""
        value = self.info.get(key)
        return value if isinstance(value, str) and value not in ("", MISSING) else None

    @cached_property
    def format_keys(self) -> list[str]:
        """FORMAT keys, or an empty list for sites-only records."""
        return self.fields[8].split(":") if len(self.fields) > 9 else []

    @property
    def sample_fields(self) -> list[str]:
        """Raw per-sample columns."""
        return self.fields[9:]

    def format_values(self, key: str) -> list[str | None]:
        """One raw value per sample; ``None`` when absent or ``.``."""
        if key not in self.format_keys:
            return [None] * len(self.sample_fields)
        i = self.format_keys.index(key)
        out: list[str | None] = []
        for text in self.sample_fields:
            parts = text.split(":")
            value = parts[i] if i < len(parts) else MISSING
            out.append(None if value in (MISSING, "") else value)
        return out

    def format_floats(self, key: str) -> list[float | None]:
        """Numeric per-sample values; unparseable entries become ``None``."""
        return [_to_float(v) for v in self.format_values(key)]

    @cached_property
    def genotypes(self) -> list[Genotype]:
        """Parsed genotypes in sample order. Empty if the record has no GT."""
        if "GT" not in self.format_keys:
            return []
        i = self.format_keys.index("GT")
        if i == 0:
            return [parse_genotype(text.split(":", 1)[0]) for text in self.sample_fields]
        return [parse_genotype(v or MISSING) for v in self.format_values("GT")]

    @property
    def alt_text(self) -> str:
        """ALT column."""
        return self.fields[4]

    @property
    def key(self) -> str:
        """``chrom:pos:ref:alt`` label."""
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt_text}"

    def to_line(self) -> str:
        """Reconstruct the original tab-separated line."""
        return "\t".join(self.fields)


@dataclass(frozen=True, slots=True)
class MalformedRecord:
    """A data line that could not be interpreted; excluded but always reported."""

    line_number: int
    code: str
    message: str
    raw: str


@dataclass
class VCFDataset:
    """All interpretable records of one file plus every rejected line."""

    path: str
    header: VCFHeader
    records: list[VariantRecord]
    malformed: list[MalformedRecord]
    backend: str = "python"

    @property
    def samples(self) -> list[str]:
        """Sample identifiers in file order."""
        return self.header.samples


def _to_float(text: str | None) -> float | None:
    if text is None:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None
