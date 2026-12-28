"""Orchestration of a complete analysis. Contains no CLI, plotting or report code."""

from __future__ import annotations

import platform
import sys
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from variantscope import __version__
from variantscope.allele_frequency import record_frequencies
from variantscope.annotation import (
    AnnotationSet,
    annotate_gff3,
    annotate_with_tool,
    lookup_clinvar,
    parse_embedded,
    read_gff3,
)
from variantscope.classification import SiteClass, classify_record, summarize_classes
from variantscope.config import Config
from variantscope.exceptions import AnnotationError
from variantscope.external import tool_status
from variantscope.filtering import FilterResult, apply_filters, decisions_table
from variantscope.gene_analysis import consequence_distribution, gene_table, sample_gene_counts
from variantscope.genotypes import CALLED_CLASSES, sample_statistics, summarize_genotypes
from variantscope.models import Genotype, GenotypeClass, VariantRecord, VCFDataset
from variantscope.population import (
    compare_populations,
    diploid_heterozygosity,
    pairwise_samples,
    population_groups,
    read_metadata,
)
from variantscope.quality import robust_outliers, site_quality, summarize_quality
from variantscope.reference import ReferenceGenome
from variantscope.statistics import benjamini_hochberg, describe
from variantscope.utils import ratio, sha256, timestamp
from variantscope.validation import ValidationReport, require_usable, validate_dataset

ANNOTATORS = ("auto", "none", "gff3", "csq", "snpeff", "vep")
Progress = Callable[[str], None]


@dataclass
class AnalysisInputs:
    """Optional companions of the VCF."""

    reference: Path | None = None
    gff3: Path | None = None
    metadata: Path | None = None
    clinvar: Path | None = None
    annotator: str = "auto"


@dataclass
class AnalysisResult:
    """Everything an analysis produced. ``summary`` is the JSON document."""

    dataset: VCFDataset
    validation: ValidationReport
    filtering: FilterResult
    annotations: AnnotationSet | None
    summary: dict[str, Any]
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)


def subset(dataset: VCFDataset, indices: Sequence[int], samples: Sequence[int]) -> VCFDataset:
    """Records at ``indices``, re-indexed. Original line numbers and text are kept."""
    records = []
    for new, old in enumerate(indices):
        source = dataset.records[old]
        records.append(VariantRecord(source.fields, source.line_number, source.pos, source.alts, source.qual, new))
    header = dataset.header
    if len(samples) != len(header.samples):
        for record in records:
            if len(record.fields) > 9:
                record.fields = record.fields[:9] + [record.fields[9 + i] for i in samples]
        header = type(header)(**{**header.__dict__, "samples": [header.samples[i] for i in samples]})
    return VCFDataset(dataset.path, header, records, [], dataset.backend)


def site_tables(
    records: Sequence[VariantRecord],
    classes: Sequence[SiteClass],
    genotypes: Sequence[Sequence[Genotype]],
    config: Config,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-site and per-ALT-allele result tables."""
    sites, alleles = [], []
    for record, site, calls in zip(records, classes, genotypes, strict=True):
        freqs = record_frequencies(record, calls)
        counts = summarize_genotypes(calls)
        het = diploid_heterozygosity(record, calls, config.population)
        quality = site_quality(record, calls)
        row: dict[str, object] = {
            "record_index": record.index,
            "line": record.line_number,
            "chrom": record.chrom,
            "pos": record.pos,
            "id": record.id,
            "ref": record.ref,
            "alt": record.alt_text,
            "qual": record.qual,
            "filter": record.fields[6],
            "site_type": site.site_type,
            "multiallelic": site.multiallelic,
            "n_alt": len(record.alts),
            "an": freqs.an,
            "ref_af": freqs.ref_frequency,
            "alt_af": ",".join("NA" if f is None else f"{f:.6g}" for f in freqs.alt_frequencies) or None,
            "maf": freqs.maf,
            "nonmajor_af": freqs.nonmajor_frequency,
            "af_source": freqs.source,
        }
        row |= {f"n_{k.value}": n for k, n in counts.counts.items()}
        row |= {
            "n_het_alt_alt": counts.het_alt_alt,
            "n_phased": counts.phased,
            "ploidies": ",".join(map(str, counts.ploidies)) or None,
            "missing_rate": counts.missing_rate,
            "observed_heterozygosity": counts.observed_heterozygosity,
            "expected_heterozygosity": het.expected,
            "hwe_p": het.hwe_p,
            "site_depth": quality.site_depth,
            "mean_depth": quality.mean_depth,
            "mean_gq": quality.mean_gq,
            "het_allele_balance": quality.het_allele_balance,
            "allele_balance_p": quality.allele_balance_p,
        }
        sites.append(row)
        for number, (alt, info) in enumerate(zip(record.alts, site.alleles, strict=False), start=1):
            alleles.append(
                {
                    "record_index": record.index,
                    "allele_index": number,
                    "chrom": record.chrom,
                    "pos": record.pos,
                    "ref": record.ref,
                    "alt": alt,
                    "type": info.type.value,
                    "substitution": info.substitution,
                    "length_change": info.length_change,
                    "ac": freqs.counts[number] if freqs.counts else None,
                    "an": freqs.an,
                    "af": freqs.alt_frequencies[number - 1],
                }
            )
    site_frame = pd.DataFrame(sites)
    allele_frame = pd.DataFrame(
        alleles,
        columns=["record_index", "allele_index", "chrom", "pos", "ref", "alt", "type", "substitution",
                 "length_change", "ac", "an", "af"],
    )  # fmt: skip
    if len(site_frame):
        depth = [None if pd.isna(v) else float(v) for v in site_frame["mean_depth"]]
        site_frame["depth_outlier"] = robust_outliers(depth)
        site_frame["hwe_q"] = pd.Series(dtype="float64")
        tested = site_frame["hwe_p"].notna()
        site_frame.loc[tested, "hwe_q"] = benjamini_hochberg([float(p) for p in site_frame.loc[tested, "hwe_p"]])
    return site_frame, allele_frame


def resolve_annotations(
    dataset: VCFDataset, inputs: AnalysisInputs, config: Config, notes: list[str]
) -> AnnotationSet | None:
    """Select and run the annotation source.

    ``auto`` prefers annotation already in the VCF, then GFF3 overlap. An explicitly
    requested tool that is missing raises instead of falling back.
    """
    choice = inputs.annotator
    if choice not in ANNOTATORS:
        raise AnnotationError(f"Unknown annotator {choice!r}; choose from {', '.join(ANNOTATORS)}")
    if choice == "none":
        return None
    if choice == "auto":
        embedded = parse_embedded(dataset)
        if embedded:
            return embedded
        if inputs.gff3 is None:
            notes.append("No functional annotation: the VCF has no ANN/CSQ/BCSQ field and no GFF3 file was given.")
            return None
        choice = "gff3"
    if choice == "gff3":
        if inputs.gff3 is None:
            raise AnnotationError("The gff3 annotator needs a GFF3 file (--annotation)")
        return annotate_gff3(dataset, read_gff3(inputs.gff3), config.annotation)
    return annotate_with_tool(dataset, choice, config.annotation, inputs.reference, inputs.gff3, config.threads)


def missingness_matrix(
    genotypes: Sequence[Sequence[Genotype]], samples: Sequence[str], max_columns: int
) -> pd.DataFrame:
    """Fraction of calls not fully called, per sample and block of consecutive sites.

    Each block holds one site unless there are more than ``max_columns`` sites.
    """
    calls = [c for c in genotypes if c]
    if not calls:
        return pd.DataFrame()
    absent = np.array([[not g.is_fully_called for g in site] for site in calls], dtype=float)
    blocks = np.array_split(np.arange(len(calls)), min(max_columns, len(calls)))
    data = {f"{b[0] + 1}-{b[-1] + 1}": absent[b].mean(axis=0) for b in blocks}
    return pd.DataFrame({"sample": list(samples), **data})


def genotype_overview(genotypes: Sequence[Sequence[Genotype]]) -> dict[str, object]:
    """Dataset-wide genotype counts, with the denominator of each frequency stated."""
    pooled: Counter[Genotype] = Counter()
    for calls in genotypes:
        pooled.update(calls)
    counts = dict.fromkeys(GenotypeClass, 0)
    ploidies: Counter[int] = Counter()
    phased = multi = 0
    for genotype, n in pooled.items():
        counts[genotype.genotype_class] += n
        phased += n if genotype.phased else 0
        if genotype.is_fully_called:
            ploidies[genotype.ploidy] += n
            multi += n if genotype.ploidy > 1 else 0
    total = sum(counts.values())
    called = sum(counts[c] for c in CALLED_CLASSES)
    return {
        "n_genotypes": total,
        "n_fully_called": called,
        "counts": {k.value: v for k, v in counts.items()},
        "frequencies_among_called": {c.value: ratio(counts[c], called) for c in CALLED_CLASSES},
        "missing_rate": ratio(total - called, total),
        "heterozygosity": ratio(counts[GenotypeClass.HET], multi),
        "n_phased": phased,
        "called_genotypes_by_ploidy": {str(k): v for k, v in sorted(ploidies.items())},
    }


def frequency_overview(sites: pd.DataFrame, alleles: pd.DataFrame) -> dict[str, object]:
    """Distribution of allele frequencies."""
    if sites.empty:
        return {"n_alleles_with_af": 0}
    af = [float(v) for v in alleles["af"].dropna()]
    maf = [float(v) for v in sites["maf"].dropna()]
    counts = pd.to_numeric(alleles["ac"], errors="coerce")
    return {
        "n_alleles_with_af": len(af),
        "alt_allele_frequency": describe(af),
        "minor_allele_frequency_biallelic": describe(maf),
        "n_singleton_alleles": int((counts == 1).sum()),
        "n_alleles_absent_from_genotypes": int((counts == 0).sum()),
        "n_monomorphic_or_undefined_sites": int((pd.to_numeric(sites["nonmajor_af"]).fillna(0) == 0).sum()),
        "sources": {str(k): int(v) for k, v in sites["af_source"].value_counts().sort_index().items()},
    }


def run_metadata(config: Config, inputs: AnalysisInputs) -> dict[str, object]:
    """Versions, checksums and settings needed to repeat the analysis."""
    versions = {}
    for package in ("numpy", "pandas", "scipy", "matplotlib", "seaborn", "jinja2", "pysam", "cyvcf2", "biopython"):
        try:
            versions[package] = importlib_metadata.version(package)
        except importlib_metadata.PackageNotFoundError:
            versions[package] = "not installed"
    files = {
        name: {"file": path.name, "sha256": sha256(path)}
        for name, path in (
            ("reference", inputs.reference),
            ("annotation", inputs.gff3),
            ("metadata", inputs.metadata),
            ("clinvar", inputs.clinvar),
        )
        if path is not None and path.is_file()
    }
    return {
        "software": "VariantScope",
        "version": __version__,
        "timestamp_utc": timestamp(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": versions,
        "external_tools": tool_status(),
        "companion_files": files,
        "annotator": inputs.annotator,
        "configuration": config.to_dict(),
    }


def analyze(
    dataset: VCFDataset, config: Config, inputs: AnalysisInputs | None = None, progress: Progress = lambda _: None
) -> AnalysisResult:
    """Validate, filter and analyse a dataset.

    All statistics after the ``input`` block describe the variants and samples that
    passed the configured filters, with failing genotypes treated as missing.
    """
    inputs = inputs or AnalysisInputs()
    require_usable(dataset)
    notes: list[str] = []
    progress("Validating input")
    reference = ReferenceGenome(inputs.reference) if inputs.reference else None
    validation = validate_dataset(dataset, reference)
    if any(code in ("REF_MISMATCH", "REFERENCE_CONTIG") for _, code in validation.counts):
        notes.append("The reference FASTA disagrees with the VCF; results that depend on it are unreliable.")

    progress("Classifying and filtering variants")
    all_classes = [classify_record(r, config.classification) for r in dataset.records]
    filtering = apply_filters(dataset, all_classes, config.filtering)
    kept = subset(dataset, filtering.passed, filtering.kept_samples)
    genotypes = [filtering.genotypes[i] for i in filtering.passed]
    classes = [all_classes[i] for i in filtering.passed]
    if config.filtering.min_depth is not None and not dataset.samples:
        notes.append("min_depth applies to genotypes; this VCF has no samples, so it had no effect.")
    if not kept.records:
        notes.append("No variant passed the filters; all downstream statistics are empty.")

    progress("Computing genotype and allele frequency statistics")
    sites, alleles = site_tables(kept.records, classes, genotypes, config)
    samples = sample_statistics(kept.records, classes, genotypes, kept.samples)
    tables = {
        "variants": sites,
        "alleles": alleles,
        "samples": samples,
        "filter_decisions": decisions_table(dataset, filtering),
        "malformed_records": pd.DataFrame(
            [(m.line_number, m.code, m.message, m.raw) for m in dataset.malformed],
            columns=["line", "code", "message", "raw"],
        ),
    }

    progress("Annotating variants")
    annotations = resolve_annotations(kept, inputs, config, notes)
    annotation_block: dict[str, Any] = {"available": annotations is not None}
    gene_block: dict[str, Any] = {"available": False}
    if annotations is not None:
        tables["annotations"] = annotations.table(kept)
        annotation_block |= {
            "source": annotations.source,
            "kind": annotations.kind,
            "evidence": "computational prediction; not experimentally validated",
            "n_annotations": len(annotations.records),
            "notes": annotations.notes,
        } | consequence_distribution(annotations.records, classes)
        annotation_block["records_truncated"] = len(annotations.records) > config.report.max_json_variants
        annotation_block["records"] = tables["annotations"].head(config.report.max_json_variants)
        if not sites.empty:
            flanking = config.annotation.flanking_counts_as_gene
            genes, gene_summary = gene_table(annotations.records, classes, sites, alleles, flanking)
            tables["genes"] = genes
            gene_block = {"available": not genes.empty} | gene_summary
            if kept.samples:
                tables["gene_sample_counts"] = sample_gene_counts(
                    annotations.records, classes, genotypes, kept.samples, flanking
                )
    if inputs.clinvar is not None:
        found = lookup_clinvar(kept, inputs.clinvar)
        tables["clinvar"] = found
        annotation_block["clinvar"] = {
            "file": inputs.clinvar.name,
            "n_matched_alleles": len(found),
            "note": "Assertions copied verbatim from ClinVar; not interpreted by VariantScope.",
        }

    progress("Comparing samples and populations")
    population_block: dict[str, Any] = {"available": False, "notes": []}
    metadata_rows: list[dict[str, Any]] = []
    if kept.samples and kept.records:
        pairs, pair_notes = pairwise_samples(genotypes, kept.samples, config.population)
        tables["sample_pairs"] = pairs
        tables["missingness"] = missingness_matrix(genotypes, kept.samples, config.report.max_heatmap_sites)
        population_block["notes"].extend(pair_notes)
    if inputs.metadata is not None:
        frame, meta_notes = read_metadata(inputs.metadata, kept.samples, config.population)
        metadata_rows = [{str(k): v for k, v in row.items()} for row in frame.to_dict(orient="records")]
        population_block["notes"].extend(meta_notes)
        groups = population_groups(frame, kept.samples, config.population)
        if groups and kept.records:
            compared = compare_populations(kept.records, genotypes, groups, config.population)
            tables |= {
                "populations": compared.summary,
                "population_sites": compared.site_comparisons,
                "population_fst": compared.fst,
            }
            population_block |= {"available": True, "populations": compared.summary, "fst": compared.fst}
            population_block["notes"].extend(compared.notes)
    else:
        population_block["notes"].append("No population metadata was provided, so populations were not compared.")

    hwe = sites["hwe_p"].dropna() if "hwe_p" in sites else pd.Series(dtype=float)
    limit = config.report.max_json_variants
    summary: dict[str, Any] = {
        "schema_version": "1.0",
        "analysis": run_metadata(config, inputs),
        "dataset": {
            "input_file": Path(dataset.path).name,
            "reader": dataset.backend,
            "fileformat": dataset.header.fileformat,
            "reference_declared_in_header": dataset.header.reference,
            "assemblies_declared_on_contigs": dataset.header.assemblies,
            "reference_fasta": inputs.reference.name if inputs.reference else None,
            "contigs_with_variants": list(dict.fromkeys(r.chrom for r in dataset.records)),
            "n_samples": len(dataset.samples),
            "samples": dataset.samples,
        },
        "sample_metadata": metadata_rows,
        "validation": validation.to_dict(),
        "input": summarize_classes(all_classes),
        "filtering": filtering.summary(),
        "classification": summarize_classes(classes),
        "allele_frequency": frequency_overview(sites, alleles),
        "genotypes": genotype_overview(genotypes),
        "quality": summarize_quality(kept.records, sites),
        "hardy_weinberg": {
            "n_tested": len(hwe),
            "n_p_below_0.05": int((hwe < 0.05).sum()),
            "n_q_below_0.05": int((sites["hwe_q"] < 0.05).sum()) if len(hwe) else 0,
            "note": "Exact test over all samples pooled; mixing populations alone can cause a deficit of heterozygotes.",
        },
        "samples": samples,
        "annotation": annotation_block,
        "genes": gene_block | {"table": tables.get("genes", pd.DataFrame())},
        "population": population_block,
        "notes": notes,
        "variants_truncated": len(sites) > limit,
        "variants": sites.head(limit),
    }
    return AnalysisResult(kept, validation, filtering, annotations, summary, tables)
