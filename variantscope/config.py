"""Typed, validated configuration.

Every threshold lives here. Defaults apply no filtering, so an unconfigured run
describes the input as it is. Unknown keys and wrong types raise ``ConfigError``.
"""

from __future__ import annotations

import types
from dataclasses import asdict, dataclass, field, fields, replace
from importlib import resources
from pathlib import Path
from typing import Any, Union, get_args, get_origin, get_type_hints

import yaml

from variantscope.exceptions import ConfigError
from variantscope.models import MIXED, VariantType


@dataclass(frozen=True)
class ClassificationConfig:
    """Rules of the variant classification engine."""

    trim_alleles: bool = True
    mnp_policy: str = "mnp"
    sv_length_threshold: int = 50


@dataclass(frozen=True)
class FilterConfig:
    """Hard filters. ``None`` disables a filter."""

    min_qual: float | None = None
    missing_qual: str = "keep"
    require_pass: bool = False
    unfiltered_is_pass: bool = True
    exclude_filters: list[str] = field(default_factory=list)
    max_missing: float | None = None
    min_maf: float | None = None
    multiallelic_maf: str = "nonmajor"
    min_af: float | None = None
    max_af: float | None = None
    include_types: list[str] = field(default_factory=list)
    exclude_types: list[str] = field(default_factory=list)
    min_gq: float | None = None
    min_depth: float | None = None
    min_allele_balance: float | None = None
    max_allele_balance: float | None = None
    missing_format_value: str = "keep"
    max_sample_missing: float | None = None


@dataclass(frozen=True)
class NormalizationConfig:
    """Normalisation behaviour."""

    backend: str = "python"
    left_align: bool = True
    decompose: bool = True
    other_allele: str = "0"
    on_ref_mismatch: str = "abort"
    assembly: str | None = None


@dataclass(frozen=True)
class AnnotationConfig:
    """Annotation sources and external tool settings."""

    upstream_window: int = 5000
    downstream_window: int = 5000
    flanking_counts_as_gene: bool = False
    snpeff_executable: str = "snpEff"
    snpeff_database: str | None = None
    vep_executable: str = "vep"
    vep_args: list[str] = field(default_factory=lambda: ["--cache", "--offline"])
    timeout_seconds: int = 3600


@dataclass(frozen=True)
class PopulationConfig:
    """Requirements for population-level statistics."""

    sample_column: str = "sample"
    population_column: str = "population"
    min_samples_per_population: int = 5
    min_fst_sites: int = 20
    hwe_min_samples: int = 10
    non_autosomal_contigs: list[str] = field(
        default_factory=lambda: [
            "X", "Y", "MT", "M", "chrX", "chrY", "chrM", "chrMT",
        ]
    )  # fmt: skip
    max_pairwise_samples: int = 200


@dataclass(frozen=True)
class ReportConfig:
    """Output sizes."""

    title: str = "Genomic variant analysis"
    figure_dpi: int = 300
    max_json_variants: int = 10000
    max_table_rows: int = 25
    max_heatmap_sites: int = 200


@dataclass(frozen=True)
class Config:
    """Complete run configuration."""

    classification: ClassificationConfig = field(default_factory=ClassificationConfig)
    filtering: FilterConfig = field(default_factory=FilterConfig)
    normalization: NormalizationConfig = field(default_factory=NormalizationConfig)
    annotation: AnnotationConfig = field(default_factory=AnnotationConfig)
    population: PopulationConfig = field(default_factory=PopulationConfig)
    report: ReportConfig = field(default_factory=ReportConfig)
    threads: int = 1

    def to_dict(self) -> dict[str, Any]:
        """Nested plain-dict form, as recorded in every output."""
        return asdict(self)

    def with_overrides(self, section: str, **values: Any) -> Config:
        """Copy with the non-``None`` values applied to one section, re-validated."""
        given = {k: v for k, v in values.items() if v is not None}
        if not given:
            return self
        updated = replace(self, **{section: replace(getattr(self, section), **given)})
        return _validate(updated)


_CHOICES: dict[tuple[str, str], tuple[str, ...]] = {
    ("classification", "mnp_policy"): ("mnp", "complex"),
    ("filtering", "missing_qual"): ("keep", "fail"),
    ("filtering", "multiallelic_maf"): ("nonmajor", "skip"),
    ("filtering", "missing_format_value"): ("keep", "mask"),
    ("normalization", "backend"): ("python", "bcftools"),
    ("normalization", "other_allele"): ("0", "."),
    ("normalization", "on_ref_mismatch"): ("abort", "skip"),
}
_FRACTIONS = ("max_missing", "min_maf", "min_af", "max_af", "min_allele_balance",
              "max_allele_balance", "max_sample_missing")  # fmt: skip


def _matches(value: Any, expected: Any) -> bool:
    origin = get_origin(expected)
    if origin in (Union, types.UnionType):
        return any(_matches(value, arg) for arg in get_args(expected))
    if origin is list:
        return isinstance(value, list) and all(_matches(v, get_args(expected)[0]) for v in value)
    if expected is float:
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if expected is int:
        return isinstance(value, int) and not isinstance(value, bool)
    return isinstance(value, expected)


def _validate(config: Config) -> Config:
    if not _matches(config.threads, int) or config.threads < 1:
        raise ConfigError("threads must be an integer >= 1")
    for section_field in fields(config):
        section = getattr(config, section_field.name)
        if section_field.name == "threads":
            continue
        for name, expected in get_type_hints(type(section)).items():
            value = getattr(section, name)
            label = f"{section_field.name}.{name}"
            if not _matches(value, expected):
                raise ConfigError(f"{label}: invalid value {value!r}")
            choices = _CHOICES.get((section_field.name, name))
            if choices and value not in choices:
                raise ConfigError(f"{label}: {value!r} is not one of {', '.join(choices)}")
            if _matches(value, float) and value < 0:
                raise ConfigError(f"{label}: must not be negative")
    filters = config.filtering
    for name in _FRACTIONS:
        value = getattr(filters, name)
        if value is not None and value > 1:
            raise ConfigError(f"filtering.{name}: {value} is not a fraction between 0 and 1")
    if filters.min_maf is not None and filters.min_maf > 0.5 and filters.multiallelic_maf == "skip":
        raise ConfigError("filtering.min_maf: a minor allele frequency cannot exceed 0.5")
    known = {t.value for t in VariantType} | {MIXED}
    unknown = set(filters.include_types + filters.exclude_types) - known
    if unknown:
        raise ConfigError(f"Unknown variant type(s): {', '.join(sorted(unknown))}. Known: {', '.join(sorted(known))}")
    return config


def config_from_dict(data: dict[str, Any]) -> Config:
    """Build a :class:`Config`, rejecting unknown sections and keys."""
    sections = {f.name: f for f in fields(Config)}
    unknown = set(data) - set(sections)
    if unknown:
        raise ConfigError(f"Unknown configuration section(s): {', '.join(sorted(unknown))}")
    base = Config()
    values: dict[str, Any] = {}
    for name, content in data.items():
        if name == "threads":
            values[name] = content
            continue
        if content is None:
            continue
        if not isinstance(content, dict):
            raise ConfigError(f"Section {name!r} must be a mapping")
        section = getattr(base, name)
        bad = set(content) - {f.name for f in fields(section)}
        if bad:
            raise ConfigError(f"Unknown key(s) in {name}: {', '.join(sorted(bad))}")
        values[name] = replace(section, **content)
    return _validate(replace(base, **values))


def load_config(path: Path | None = None) -> Config:
    """Load a YAML file, or the packaged defaults when ``path`` is ``None``."""
    if path is None:
        text = resources.files("variantscope").joinpath("default.yaml").read_text(encoding="utf-8")
    elif path.is_file():
        text = path.read_text(encoding="utf-8")
    else:
        raise ConfigError(f"Configuration file not found: {path}")
    try:
        data = yaml.safe_load(text) or {}
    except yaml.YAMLError as error:
        raise ConfigError(f"Invalid YAML in {path}: {error}") from error
    if not isinstance(data, dict):
        raise ConfigError("The configuration root must be a mapping")
    return config_from_dict(data)
