"""Functional annotation: embedded fields, GFF3 overlap and optional external tools.

Everything produced here is a computational prediction or a positional overlap. No
value states an experimentally confirmed effect, and variants without an annotation
are reported as such rather than given a default consequence.
"""

from __future__ import annotations

import re
import tempfile
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from variantscope.classification import classify_allele, trim_alleles
from variantscope.config import AnnotationConfig
from variantscope.exceptions import AnnotationError, InputFileError
from variantscope.external import run_bcftools, run_command
from variantscope.models import NON_VARIANT_TYPES, VariantRecord, VariantType, VCFDataset, VCFHeader
from variantscope.parser import read_vcf
from variantscope.utils import open_text

#: Sequence Ontology terms from most to least severe, with the Ensembl impact class.
SEVERITY: list[tuple[str, str]] = [
    ("transcript_ablation", "HIGH"),
    ("splice_acceptor_variant", "HIGH"),
    ("splice_donor_variant", "HIGH"),
    ("stop_gained", "HIGH"),
    ("frameshift_variant", "HIGH"),
    ("stop_lost", "HIGH"),
    ("start_lost", "HIGH"),
    ("transcript_amplification", "HIGH"),
    ("feature_elongation", "HIGH"),
    ("feature_truncation", "HIGH"),
    ("inframe_insertion", "MODERATE"),
    ("inframe_deletion", "MODERATE"),
    ("missense_variant", "MODERATE"),
    ("protein_altering_variant", "MODERATE"),
    ("splice_donor_5th_base_variant", "LOW"),
    ("splice_region_variant", "LOW"),
    ("splice_donor_region_variant", "LOW"),
    ("splice_polypyrimidine_tract_variant", "LOW"),
    ("incomplete_terminal_codon_variant", "LOW"),
    ("start_retained_variant", "LOW"),
    ("stop_retained_variant", "LOW"),
    ("synonymous_variant", "LOW"),
    ("coding_sequence_variant", "MODIFIER"),
    ("mature_miRNA_variant", "MODIFIER"),
    ("5_prime_UTR_variant", "MODIFIER"),
    ("3_prime_UTR_variant", "MODIFIER"),
    ("non_coding_transcript_exon_variant", "MODIFIER"),
    ("intron_variant", "MODIFIER"),
    ("NMD_transcript_variant", "MODIFIER"),
    ("non_coding_transcript_variant", "MODIFIER"),
    ("coding_transcript_variant", "MODIFIER"),
    ("gene_variant", "MODIFIER"),
    ("upstream_gene_variant", "MODIFIER"),
    ("downstream_gene_variant", "MODIFIER"),
    ("TFBS_ablation", "MODERATE"),
    ("regulatory_region_variant", "MODIFIER"),
    ("intergenic_variant", "MODIFIER"),
    ("sequence_variant", "MODIFIER"),
]
_RANK = {term: i for i, (term, _) in enumerate(SEVERITY)}
_IMPACT = dict(SEVERITY)

#: Tool-specific spellings mapped to Sequence Ontology terms.
_ALIASES = {
    "missense": "missense_variant",
    "synonymous": "synonymous_variant",
    "frameshift": "frameshift_variant",
    "splice_donor": "splice_donor_variant",
    "splice_acceptor": "splice_acceptor_variant",
    "splice_region": "splice_region_variant",
    "intron": "intron_variant",
    "5_prime_utr": "5_prime_UTR_variant",
    "3_prime_utr": "3_prime_UTR_variant",
    "non_coding": "non_coding_transcript_variant",
    "coding_sequence": "coding_sequence_variant",
    "inframe_altering": "protein_altering_variant",
    "stop_retained": "stop_retained_variant",
    "start_retained": "start_retained_variant",
    "intergenic": "intergenic_variant",
    "intergenic_region": "intergenic_variant",
    "conservative_inframe_insertion": "inframe_insertion",
    "disruptive_inframe_insertion": "inframe_insertion",
    "conservative_inframe_deletion": "inframe_deletion",
    "disruptive_inframe_deletion": "inframe_deletion",
    "initiator_codon_variant": "start_retained_variant",
    "5_prime_UTR_premature_start_codon_gain_variant": "5_prime_UTR_variant",
    "upstream": "upstream_gene_variant",
    "downstream": "downstream_gene_variant",
}

_CATEGORIES = {
    "synonymous_variant": "Synonymous",
    "stop_retained_variant": "Synonymous",
    "missense_variant": "Missense",
    "stop_gained": "Stop gained",
    "stop_lost": "Stop lost",
    "start_lost": "Start lost",
    "frameshift_variant": "Frameshift",
    "inframe_insertion": "In-frame insertion",
    "inframe_deletion": "In-frame deletion",
    "protein_altering_variant": "Other coding",
    "coding_sequence_variant": "Coding (effect not predicted)",
    "splice_donor_variant": "Splice donor",
    "splice_acceptor_variant": "Splice acceptor",
    "splice_region_variant": "Splice region",
    "splice_donor_5th_base_variant": "Splice region",
    "splice_donor_region_variant": "Splice region",
    "splice_polypyrimidine_tract_variant": "Splice region",
    "5_prime_UTR_variant": "5' UTR",
    "3_prime_UTR_variant": "3' UTR",
    "intron_variant": "Intronic",
    "intergenic_variant": "Intergenic",
    "upstream_gene_variant": "Upstream",
    "downstream_gene_variant": "Downstream",
    "non_coding_transcript_exon_variant": "Non-coding transcript",
    "non_coding_transcript_variant": "Non-coding transcript",
}
NOT_ANNOTATED = "Not annotated"
FLANKING_TERMS = frozenset({"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant"})


@dataclass(frozen=True, slots=True)
class Annotation:
    """One predicted consequence of one ALT allele on one transcript or gene.

    ``allele_index`` is 1-based; ``None`` means the source does not state the allele.
    """

    record_index: int
    allele_index: int | None
    terms: tuple[str, ...]
    impact: str
    impact_source: str
    gene_id: str | None
    gene_name: str | None
    transcript_id: str | None
    biotype: str | None
    hgvs_c: str | None
    hgvs_p: str | None
    source: str

    @property
    def category(self) -> str:
        """Category of the most severe term."""
        return consequence_category(self.terms)

    @property
    def is_flanking(self) -> bool:
        """True when every term places the variant outside the gene."""
        return set(self.terms) <= FLANKING_TERMS


@dataclass
class AnnotationSet:
    """All annotations of a dataset plus the provenance needed to interpret them."""

    records: list[Annotation]
    source: str
    kind: str
    notes: list[str] = field(default_factory=list)

    def table(self, dataset: VCFDataset) -> pd.DataFrame:
        """Long-format table, one row per annotation."""
        rows = []
        for item in self.records:
            record = dataset.records[item.record_index]
            row = {"chrom": record.chrom, "pos": record.pos, "ref": record.ref, "alt": record.alt_text}
            row |= asdict(item) | {"terms": "&".join(item.terms), "category": item.category}
            rows.append(row)
        columns = ["chrom", "pos", "ref", "alt", *Annotation.__dataclass_fields__, "category"]
        return pd.DataFrame(rows, columns=columns)


def canonical_term(term: str) -> str:
    """Map a tool-specific term to its Sequence Ontology name."""
    term = term.strip()
    return _ALIASES.get(term, term)


def severity_rank(term: str) -> int:
    """Position in the severity order; unknown terms rank last."""
    return _RANK.get(term, len(SEVERITY))


def most_severe(terms: Iterable[str]) -> str | None:
    """Most severe term of a collection."""
    return min(terms, key=severity_rank, default=None)


def consequence_category(terms: Iterable[str]) -> str:
    """Readable category of the most severe term."""
    top = most_severe(terms)
    return NOT_ANNOTATED if top is None else _CATEGORIES.get(top, "Other")


def predicted_impact(terms: Iterable[str]) -> str:
    """Ensembl impact class of the most severe term, ``UNKNOWN`` if unrecognised."""
    top = most_severe(terms)
    return _IMPACT.get(top, "UNKNOWN") if top else "UNKNOWN"


def _none(text: str) -> str | None:
    return text if text not in ("", ".") else None


# --------------------------------------------------------------------------- embedded fields


def _parse_ann(record: VariantRecord, value: str) -> Iterator[Annotation]:
    """SnpEff ``ANN`` (standard VCF annotation format 1.0, 16 fields)."""
    by_alt = {alt: i for i, alt in enumerate(record.alts, start=1)}
    for entry in value.split(","):
        parts = entry.split("|")
        if len(parts) < 11:
            raise AnnotationError(f"line {record.line_number}: ANN entry has {len(parts)} fields, expected 16")
        terms = tuple(canonical_term(t) for t in parts[1].split("&") if t)
        yield Annotation(
            record.index, by_alt.get(parts[0]), terms, parts[2] or predicted_impact(terms), "SnpEff",
            _none(parts[4]), _none(parts[3]), _none(parts[6]), _none(parts[7]), _none(parts[9]), _none(parts[10]),
            "ANN (SnpEff format)",
        )  # fmt: skip


def vep_allele(ref: str, alts: tuple[str, ...]) -> list[str]:
    """VEP's allele spelling: drop the first base if REF and all ALTs share it and lengths differ."""
    plain = [a for a in alts if a.isalpha()]
    strip = any(len(a) != len(ref) for a in plain) and all(a[:1] == ref[:1] for a in plain)
    return [(a[1:] or "-") if strip and a.isalpha() else a for a in alts]


def _csq_columns(header: VCFHeader) -> list[str]:
    match = re.search(r"Format:\s*([^\"]+)", header.info["CSQ"].description) if "CSQ" in header.info else None
    if not match:
        raise AnnotationError("INFO/CSQ is present, but the header does not describe its columns ('Format: ...')")
    return match.group(1).strip().split("|")


def _parse_csq(record: VariantRecord, value: str, columns: list[str]) -> Iterator[Annotation]:
    """Ensembl VEP ``CSQ``, whose columns are declared in the header."""
    alleles = {a: i for i, a in enumerate(vep_allele(record.ref, record.alts), start=1)}
    for entry in value.split(","):
        parts = entry.split("|")
        if len(parts) != len(columns):
            raise AnnotationError(
                f"line {record.line_number}: CSQ entry has {len(parts)} fields, the header declares {len(columns)}"
            )
        row = dict(zip(columns, parts, strict=True))
        number = row.get("ALLELE_NUM", "")
        index = int(number) if number.isdigit() else alleles.get(row.get("Allele", ""))
        terms = tuple(canonical_term(t) for t in row.get("Consequence", "").split("&") if t)
        impact = row.get("IMPACT", "")
        yield Annotation(
            record.index, index, terms, impact or predicted_impact(terms), "VEP" if impact else "Ensembl term ranking",
            _none(row.get("Gene", "")), _none(row.get("SYMBOL", "")), _none(row.get("Feature", "")),
            _none(row.get("BIOTYPE", "")), _none(row.get("HGVSc", "")), _none(row.get("HGVSp", "")),
            "CSQ (VEP format)",
        )  # fmt: skip


def _parse_bcsq(record: VariantRecord, value: str) -> Iterator[Annotation]:
    """bcftools csq ``BCSQ``. ``@POS`` entries point to a compound call elsewhere and are skipped."""
    index = 1 if len(record.alts) == 1 else None
    for entry in value.split(","):
        if entry.startswith("@"):
            continue
        parts = [*entry.split("|"), *[""] * 6][:7]
        terms = tuple(canonical_term(t.lstrip("*")) for t in parts[0].split("&") if t)
        yield Annotation(
            record.index, index, terms, predicted_impact(terms), "Ensembl term ranking",
            _none(parts[1]), _none(parts[1]), _none(parts[2]), _none(parts[3]), _none(parts[6]), _none(parts[5]),
            "BCSQ (bcftools csq)",
        )  # fmt: skip


def embedded_field(dataset: VCFDataset) -> str | None:
    """Which supported annotation INFO field the records carry, if any."""
    for key in ("CSQ", "ANN", "BCSQ"):
        if any(key in r.info for r in dataset.records):
            return key
    return None


def parse_embedded(dataset: VCFDataset) -> AnnotationSet | None:
    """Parse ANN, CSQ or BCSQ already present in the VCF."""
    key = embedded_field(dataset)
    if key is None:
        return None
    columns = _csq_columns(dataset.header) if key == "CSQ" else []
    out: list[Annotation] = []
    for record in dataset.records:
        value = record.info_str(key)
        if value is None:
            continue
        if key == "ANN":
            out.extend(_parse_ann(record, value))
        elif key == "CSQ":
            out.extend(_parse_csq(record, value, columns))
        else:
            out.extend(_parse_bcsq(record, value))
    notes = []
    unresolved = sum(a.allele_index is None for a in out)
    if unresolved:
        notes.append(f"{unresolved} annotation(s) could not be tied to one ALT allele and are reported per site.")
    names = {"ANN": "SnpEff-style ANN field", "CSQ": "VEP CSQ field", "BCSQ": "bcftools BCSQ field"}
    return AnnotationSet(out, f"{names[key]} already present in the input", "consequence", notes)


# --------------------------------------------------------------------------- GFF3


@dataclass
class Transcript:
    """Transcript model in 1-based closed coordinates, exons sorted by position."""

    id: str
    biotype: str | None
    start: int
    end: int
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)


@dataclass
class Gene:
    """Gene with its transcripts."""

    id: str
    name: str
    chrom: str
    start: int
    end: int
    strand: str
    biotype: str | None
    transcripts: dict[str, Transcript] = field(default_factory=dict)


_PARTS = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR", "start_codon", "stop_codon", "intron"}


def _strip_prefix(identifier: str) -> str:
    return re.sub(r"^(gene|transcript|rna)[:-]", "", identifier)


class GeneModels:
    """Genes read from GFF3, with interval queries that return *every* overlapping gene."""

    def __init__(self, genes: list[Gene], skipped_lines: list[tuple[int, str]]) -> None:
        """Index genes by contig."""
        self.genes = genes
        self.skipped_lines = skipped_lines
        self._by_chrom: dict[str, tuple[list[Gene], NDArray[np.int64], NDArray[np.int64]]] = {}
        chroms: dict[str, list[Gene]] = {}
        for gene in genes:
            chroms.setdefault(gene.chrom, []).append(gene)
        for chrom, members in chroms.items():
            members.sort(key=lambda g: (g.start, g.end, g.id))
            starts = np.array([g.start for g in members], dtype=np.int64)
            ends = np.array([g.end for g in members], dtype=np.int64)
            self._by_chrom[chrom] = (members, starts, ends)

    @property
    def contigs(self) -> set[str]:
        """Contigs with at least one gene."""
        return set(self._by_chrom)

    def overlapping(self, chrom: str, start: int, end: int) -> list[Gene]:
        """Genes sharing at least one base with ``start..end`` (1-based, closed)."""
        if chrom not in self._by_chrom:
            return []
        members, starts, ends = self._by_chrom[chrom]
        return [members[i] for i in np.flatnonzero((starts <= end) & (ends >= start))]


def read_gff3(path: Path) -> GeneModels:
    """Parse gene models. Unusable lines are collected in ``skipped_lines``, not ignored."""
    genes: dict[str, Gene] = {}
    transcripts: dict[str, tuple[Gene, Transcript]] = {}
    parts: list[tuple[str, str, int, int]] = []
    pending: list[tuple[str, str, int, int, dict[str, str]]] = []
    skipped: list[tuple[int, str]] = []
    with open_text(path) as handle:
        for number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) != 9 or not (columns[3].isdigit() and columns[4].isdigit()):
                skipped.append((number, "expected 9 columns with integer coordinates"))
                continue
            chrom, kind, start, end, strand = columns[0], columns[2], int(columns[3]), int(columns[4]), columns[6]
            if start < 1 or end < start:
                skipped.append((number, f"invalid interval {start}..{end}"))
                continue
            attributes = {
                k.strip(): unquote(v)
                for k, _, v in (item.partition("=") for item in columns[8].split(";"))
                if k.strip()
            }
            identifier, parent = attributes.get("ID", ""), attributes.get("Parent", "")
            biotype = attributes.get("biotype") or attributes.get("gene_biotype")
            if kind == "gene" or kind.endswith("_gene") or kind == "pseudogene":
                if not identifier:
                    skipped.append((number, "gene without ID"))
                elif identifier in genes:
                    skipped.append((number, f"duplicate gene ID {identifier}"))
                else:
                    name = attributes.get("Name") or attributes.get("gene") or _strip_prefix(identifier)
                    genes[identifier] = Gene(
                        _strip_prefix(identifier), name, unquote(chrom), start, end, strand, biotype
                    )
            elif kind in _PARTS:
                parts.extend((p, kind, start, end) for p in parent.split(",") if p)
            elif parent:
                pending.append((identifier, parent, start, end, attributes))
    for identifier, parent, start, end, attributes in pending:
        if parent in genes and identifier:
            model = Transcript(_strip_prefix(identifier), attributes.get("biotype"), start, end)
            genes[parent].transcripts[identifier] = model
            transcripts[identifier] = (genes[parent], model)
    for parent, kind, start, end in parts:
        if parent in genes:  # NCBI prokaryotic style: CDS attached directly to the gene
            gene = genes[parent]
            model = gene.transcripts.setdefault(parent, Transcript(gene.id, gene.biotype, gene.start, gene.end))
            transcripts[parent] = (gene, model)
        if parent in transcripts:
            model = transcripts[parent][1]
            if kind == "exon":
                model.exons.append((start, end))
            elif kind == "CDS":
                model.cds.append((start, end))
    for _, model in transcripts.values():
        model.cds.sort()
        model.exons = sorted(model.exons or model.cds or [(model.start, model.end)])
    if not genes:
        raise InputFileError(f"{path.name}: no gene features found; is this a GFF3 file?")
    return GeneModels(list(genes.values()), skipped)


@dataclass(frozen=True, slots=True)
class Span:
    """Reference bases affected by an allele.

    For an insertion, ``start`` and ``end`` are the two bases flanking the junction.
    """

    start: int
    end: int
    insertion: bool = False

    def hits(self, start: int, end: int) -> bool:
        """Overlap with a feature. An insertion must lie strictly inside it."""
        if self.insertion:
            return start <= self.start and self.end <= end
        return self.start <= end and self.end >= start


def affected_span(record: VariantRecord, allele_index: int) -> Span | None:
    """Reference interval changed by an ALT allele; ``None`` for non-variant alleles."""
    alt = record.alts[allele_index - 1]
    kind = classify_allele(record.ref, alt).type
    if kind in NON_VARIANT_TYPES:
        return None
    if kind is VariantType.BREAKEND:
        return Span(record.pos, record.pos)
    if kind is VariantType.SYMBOLIC:
        if alt.startswith("<INS"):
            return Span(record.pos, record.pos + 1, insertion=True)
        end = record.info_str("END")
        if end and end.isdigit() and int(end) > record.pos:
            return Span(record.pos + 1, int(end))
        length = (record.info_str("SVLEN") or "").split(",")
        if len(length) == len(record.alts) and length[allele_index - 1].lstrip("-").isdigit():
            return Span(record.pos + 1, record.pos + abs(int(length[allele_index - 1])))
        return Span(record.pos, record.pos)
    offset, ref, _ = trim_alleles(record.ref, alt)
    start = record.pos + offset
    return Span(start, start + len(ref) - 1) if ref else Span(start - 1, start, insertion=True)


def transcript_terms(span: Span, model: Transcript, strand: str) -> tuple[str, ...]:
    """Positional terms of a span within one transcript, strand-aware.

    Overlap with a CDS yields ``coding_sequence_variant``: the location is known, the
    protein effect is not. Splice donor/acceptor are the first/last two intronic bases.
    """
    terms = set()
    if model.cds:
        cds_start, cds_end = model.cds[0][0], model.cds[-1][1]
        if any(span.hits(s, e) for s, e in model.cds):
            terms.add("coding_sequence_variant")
        left, right = ("5_prime_UTR_variant", "3_prime_UTR_variant")
        if strand == "-":
            left, right = right, left
        for s, e in model.exons:
            if s < cds_start and span.hits(s, min(e, cds_start - 1)):
                terms.add(left)
            if e > cds_end and span.hits(max(s, cds_end + 1), e):
                terms.add(right)
    elif any(span.hits(s, e) for s, e in model.exons):
        terms.add("non_coding_transcript_exon_variant")
    for (_, left_end), (right_start, _) in zip(model.exons, model.exons[1:], strict=False):
        first, last = left_end + 1, right_start - 1
        if last < first or not span.hits(first, last):
            continue
        low, high = ("splice_donor_variant", "splice_acceptor_variant")
        if strand == "-":
            low, high = high, low
        near_low, near_high = span.hits(first, min(first + 1, last)), span.hits(max(last - 1, first), last)
        if near_low:
            terms.add(low)
        if near_high:
            terms.add(high)
        interior = last - first >= 4 and span.hits(first + 2, last - 2)
        if interior or not (near_low or near_high):
            terms.add("intron_variant")
    if not terms:
        # Only an insertion exactly on an exon boundary touches no feature interior.
        terms.add("splice_region_variant")
    return tuple(sorted(terms, key=severity_rank))


def annotate_gff3(dataset: VCFDataset, models: GeneModels, config: AnnotationConfig) -> AnnotationSet:
    """Positional annotation against gene models. All overlapping genes and transcripts are kept."""
    out: list[Annotation] = []
    source = "GFF3 overlap"

    def add(index: int, allele: int, terms: tuple[str, ...], gene: Gene | None, model: Transcript | None) -> None:
        out.append(
            Annotation(
                index, allele, terms, predicted_impact(terms), "Ensembl term ranking",
                gene.id if gene else None, gene.name if gene else None, model.id if model else None,
                (model.biotype if model and model.biotype else gene.biotype) if gene else None, None, None, source,
            )
        )  # fmt: skip

    margin = max(config.upstream_window, config.downstream_window)
    for record in dataset.records:
        for allele in range(1, len(record.alts) + 1):
            span = affected_span(record, allele)
            if span is None or (record.chrom not in models.contigs):
                continue
            found = False
            for gene in models.overlapping(record.chrom, span.start - margin, span.end + margin):
                if span.hits(gene.start, gene.end):
                    found = True
                    inside = [t for t in gene.transcripts.values() if span.hits(t.start, t.end)]
                    for model in inside:
                        add(record.index, allele, transcript_terms(span, model, gene.strand), gene, model)
                    if not inside:
                        add(record.index, allele, ("gene_variant",), gene, None)
                    continue
                before = span.end <= gene.start
                distance = gene.start - span.end if before else span.start - gene.end
                upstream = before != (gene.strand == "-")
                window = config.upstream_window if upstream else config.downstream_window
                if distance <= window:
                    found = True
                    add(
                        record.index,
                        allele,
                        ("upstream_gene_variant" if upstream else "downstream_gene_variant",),
                        gene,
                        None,
                    )
            if not found:
                add(record.index, allele, ("intergenic_variant",), None, None)
    notes = [
        "Positional overlap only: protein-level effects (missense, stop gained, ...) are not predicted by this source."
    ]
    absent = sorted({r.chrom for r in dataset.records} - models.contigs)
    if absent:
        notes.append(f"No gene models on contig(s) {', '.join(absent)}: their variants are left unannotated.")
    if models.skipped_lines:
        number, why = models.skipped_lines[0]
        notes.append(f"{len(models.skipped_lines)} GFF3 line(s) were unusable (first: line {number}, {why}).")
    return AnnotationSet(out, source, "positional", notes)


# --------------------------------------------------------------------------- external tools


def _keyed_sites(dataset: VCFDataset) -> list[str]:
    """Sites-only VCF with one row per sequence ALT allele, keyed through the ID column.

    Genotypes are not passed to external tools, and the key maps every result back to
    exactly one allele.
    """
    order = {c: i for i, c in enumerate(dict.fromkeys(r.chrom for r in dataset.records))}
    rows = [
        (order[r.chrom], r.pos, f"{r.chrom}\t{r.pos}\tVS{r.index}_{i}\t{r.ref.upper()}\t{alt.upper()}\t.\t.\t.")
        for r in dataset.records
        for i, alt in enumerate(r.alts, start=1)
        if alt.isalpha() and alt.upper() != r.ref.upper()
    ]
    rows.sort(key=lambda row: row[:2])
    contigs = [line for line in dataset.header.lines if line.startswith("##contig=")]
    declared = set(dataset.header.contigs)
    contigs += [f"##contig=<ID={c}>" for c in order if c not in declared]
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    return ["##fileformat=VCFv4.2", *contigs, columns, *(row[2] for row in rows)]


def _gene_identifiers(gff3: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Map transcripts and unambiguous gene names to gene IDs; BCSQ reports names only."""
    genes = read_gff3(gff3).genes
    names = [g.name for g in genes]
    by_transcript = {t.id: g.id for g in genes for t in g.transcripts.values()}
    return by_transcript, {g.name: g.id for g in genes if names.count(g.name) == 1}


def annotate_with_tool(
    dataset: VCFDataset,
    tool: str,
    config: AnnotationConfig,
    reference: Path | None = None,
    gff3: Path | None = None,
    threads: int = 1,
) -> AnnotationSet:
    """Run ``csq`` (bcftools), ``snpeff`` or ``vep`` and map results back to alleles."""
    by_transcript: dict[str, str] = {}
    by_name: dict[str, str] = {}
    with tempfile.TemporaryDirectory(prefix="variantscope_") as folder:
        source, target = Path(folder) / "sites.vcf", Path(folder) / "annotated.vcf"
        source.write_text("\n".join(_keyed_sites(dataset)) + "\n", encoding="utf-8")
        if tool == "csq":
            if reference is None or gff3 is None:
                raise AnnotationError("bcftools csq needs both --reference and --annotation (GFF3)")
            # Checked here because some bcftools releases crash the process on unreadable inputs.
            if not reference.is_file():
                raise InputFileError(f"Reference FASTA not found: {reference}")
            by_transcript, by_name = _gene_identifiers(gff3)
            run_bcftools(
                "csq",
                [
                    "-f",
                    str(reference),
                    "-g",
                    str(gff3),
                    "--local-csq",
                    "--force",
                    "-O",
                    "v",
                    "-o",
                    str(target),
                    str(source),
                ],
                config.timeout_seconds,
            )
            label = "bcftools csq (local, not haplotype-aware)"
        elif tool == "snpeff":
            if not config.snpeff_database:
                raise AnnotationError("SnpEff needs annotation.snpeff_database, e.g. GRCh38.105")
            command = [config.snpeff_executable, "ann", "-noStats", config.snpeff_database, str(source)]
            run_command(command, config.timeout_seconds, stdout=target)
            label = f"SnpEff ({config.snpeff_database})"
        elif tool == "vep":
            command = [
                config.vep_executable,
                "-i",
                str(source),
                "-o",
                str(target),
                "--vcf",
                "--force_overwrite",
                "--no_stats",
            ]
            command += ["--symbol", "--biotype", "--fork", str(threads), *config.vep_args]
            run_command(command, config.timeout_seconds)
            label = "Ensembl VEP"
        else:
            raise AnnotationError(f"Unknown annotation tool {tool!r}")
        annotated = read_vcf(target)
    embedded = parse_embedded(annotated)
    out = []
    for item in embedded.records if embedded else []:
        index, _, allele = annotated.records[item.record_index].id.removeprefix("VS").partition("_")
        known = by_transcript.get(item.transcript_id or "") or by_name.get(item.gene_name or "")
        out.append(
            replace(
                item,
                record_index=int(index),
                allele_index=int(allele),
                source=label,
                gene_id=known or item.gene_id,
            )
        )
    out.sort(key=lambda a: (a.record_index, a.allele_index or 0))
    skipped = sum(not a.isalpha() for r in dataset.records for a in r.alts)
    notes = [f"{skipped} symbolic, breakend or '*' allele(s) were not submitted to the tool."] if skipped else []
    return AnnotationSet(out, label, "consequence", notes)


# --------------------------------------------------------------------------- ClinVar


def lookup_clinvar(dataset: VCFDataset, clinvar: Path) -> pd.DataFrame:
    """Attach the user's local ClinVar VCF by exact allele match.

    ClinVar values are copied verbatim as third-party assertions; VariantScope does not
    interpret them. Alleles are compared after trimming shared bases, so both files
    should be left-aligned against the same assembly.
    """

    def key(chrom: str, pos: int, ref: str, alt: str) -> tuple[str, int, str, str]:
        offset, r, a = trim_alleles(ref, alt)
        return chrom.removeprefix("chr"), pos + offset, r, a

    wanted: dict[tuple[str, int, str, str], list[tuple[int, int]]] = {}
    for record in dataset.records:
        for i, alt in enumerate(record.alts, start=1):
            if alt.isalpha():
                wanted.setdefault(key(record.chrom, record.pos, record.ref, alt), []).append((record.index, i))
    rows = []
    with open_text(clinvar) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) < 8 or not columns[1].isdigit():
                continue
            for alt in columns[4].split(","):
                for index, allele in wanted.get(key(columns[0], int(columns[1]), columns[3], alt), []):
                    info = dict(item.partition("=")[::2] for item in columns[7].split(";"))
                    record = dataset.records[index]
                    rows.append(
                        {
                            "record_index": index,
                            "allele_index": allele,
                            "chrom": record.chrom,
                            "pos": record.pos,
                            "ref": record.ref,
                            "alt": record.alts[allele - 1],
                            "clinvar_id": columns[2],
                            "clinvar_significance": info.get("CLNSIG"),
                            "clinvar_review_status": info.get("CLNREVSTAT"),
                            "clinvar_condition": info.get("CLNDN"),
                        }
                    )
    columns = ["record_index", "allele_index", "chrom", "pos", "ref", "alt", "clinvar_id", "clinvar_significance",
               "clinvar_review_status", "clinvar_condition"]  # fmt: skip
    return pd.DataFrame(rows, columns=columns)


def annotated_lines(dataset: VCFDataset, annotations: AnnotationSet) -> list[str]:
    """Input records with an added INFO/VS_ANN field; all other columns are verbatim."""
    grouped: dict[int, list[str]] = {}
    for a in annotations.records:
        values = [str(a.allele_index or ""), "&".join(a.terms), a.impact, a.gene_id or "", a.gene_name or "",
                  a.transcript_id or "", a.hgvs_c or "", a.hgvs_p or ""]  # fmt: skip
        clean = [re.sub(r"[\s;,=|]", "_", v) for v in values]
        grouped.setdefault(a.record_index, []).append("|".join(clean))
    lines = list(dataset.header.lines[:-1])
    lines.append(
        '##INFO=<ID=VS_ANN,Number=.,Type=String,Description="Computational annotation, not experimental evidence. '
        f"Source: {annotations.source}. "
        'Format: ALT_INDEX|TERMS|IMPACT|GENE_ID|GENE_NAME|TRANSCRIPT|DNA_CHANGE|PROTEIN_CHANGE">'
    )
    lines.append(dataset.header.lines[-1])
    for record in dataset.records:
        fields = list(record.fields)
        if record.index in grouped:
            item = f"VS_ANN={','.join(grouped[record.index])}"
            fields[7] = item if fields[7] == "." else f"{fields[7]};{item}"
        lines.append("\t".join(fields))
    return lines
