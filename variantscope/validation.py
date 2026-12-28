"""Input validation.

*Errors* are violations that prevent interpretation (the record is excluded from
analysis and listed). *Warnings* leave the record usable but deserve attention.
*Info* entries describe properties such as mixed ploidy.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path

from variantscope.allele_frequency import allele_frequencies
from variantscope.exceptions import InputFileError
from variantscope.models import MISSING, VariantRecord, VCFDataset, VCFHeader
from variantscope.parser import is_bcf, read_vcf
from variantscope.reference import ReferenceGenome, check_contigs
from variantscope.utils import is_bgzf, is_gzipped, sha256

ANNOTATION_KEYS = ("ANN", "CSQ", "BCSQ")
#: Listed issues per code; counts are always complete.
MAX_EXAMPLES = 20


@dataclass(frozen=True, slots=True)
class Issue:
    """One validation finding."""

    severity: str
    code: str
    message: str
    line: int | None = None


@dataclass
class ValidationReport:
    """Validation outcome for one file."""

    path: str
    sha256: str
    size_bytes: int
    container: str
    indexed: bool
    fileformat: str | None
    n_samples: int
    n_records: int
    n_malformed: int
    counts: Counter[tuple[str, str]] = field(default_factory=Counter)
    issues: list[Issue] = field(default_factory=list)

    def add(self, severity: str, code: str, message: str, line: int | None = None) -> None:
        """Record a finding; only the first ``MAX_EXAMPLES`` per code are listed."""
        self.counts[severity, code] += 1
        if self.counts[severity, code] <= MAX_EXAMPLES:
            self.issues.append(Issue(severity, code, message, line))

    def total(self, severity: str) -> int:
        """Number of findings of one severity."""
        return sum(n for (level, _), n in self.counts.items() if level == severity)

    @property
    def is_valid(self) -> bool:
        """True when there are no errors."""
        return self.total("error") == 0

    def to_dict(self) -> dict[str, object]:
        """JSON-ready form."""
        return {
            "path": Path(self.path).name,
            "sha256": self.sha256,
            "size_bytes": self.size_bytes,
            "container": self.container,
            "indexed": self.indexed,
            "fileformat": self.fileformat,
            "n_samples": self.n_samples,
            "n_records": self.n_records,
            "n_malformed": self.n_malformed,
            "is_valid": self.is_valid,
            "n_errors": self.total("error"),
            "n_warnings": self.total("warning"),
            "counts": [{"severity": s, "code": c, "count": n} for (s, c), n in sorted(self.counts.items())],
            "issues": [asdict(i) for i in self.issues],
        }


def validate_dataset(dataset: VCFDataset, reference: ReferenceGenome | None = None) -> ValidationReport:
    """Validate an already parsed dataset."""
    path = Path(dataset.path)
    gz = is_gzipped(path)
    bcf = is_bcf(path)
    container = ("BCF" if bcf else "BGZF" if is_bgzf(path) else "gzip") if gz else "plain text"
    report = ValidationReport(
        path=str(path),
        sha256=sha256(path),
        size_bytes=path.stat().st_size,
        container=container,
        indexed=any(Path(f"{path}{e}").exists() for e in (".tbi", ".csi")),
        fileformat=dataset.header.fileformat,
        n_samples=len(dataset.samples),
        n_records=len(dataset.records),
        n_malformed=len(dataset.malformed),
    )
    if not bcf and gz != (path.suffix in (".gz", ".bgz")):
        report.add("warning", "EXTENSION_MISMATCH", f"{path.name}: extension does not match the content ({container})")
    if container == "gzip":
        report.add("warning", "NOT_BGZF", "plain gzip, not BGZF: readable, but tabix cannot index it")
    for bad in dataset.malformed:
        report.add("error", bad.code, bad.message, bad.line_number)
    _check_header(dataset.header, report)
    _check_records(dataset, report)
    if reference is not None:
        for problem in check_contigs(dataset.header, dataset.records, reference):
            report.add("error", "REFERENCE_CONTIG", problem)
        for record in dataset.records:
            if reference.ref_matches(record) is False:
                found = reference.fetch(record.chrom, record.pos, record.pos + len(record.ref) - 1)
                report.add(
                    "error",
                    "REF_MISMATCH",
                    f"{record.chrom}:{record.pos} REF {_short(record.ref)} but the FASTA has {_short(found) or 'no sequence'}",
                    record.line_number,
                )
    return report


def validate_file(path: Path, reference: ReferenceGenome | None = None) -> ValidationReport:
    """Read and validate a file. Unreadable files raise ``InputFileError``."""
    return validate_dataset(read_vcf(path), reference)


def _short(text: str) -> str:
    return text if len(text) <= 20 else f"{text[:17]}..."


def _check_header(header: VCFHeader, report: ValidationReport) -> None:
    if header.fileformat is None:
        report.add("warning", "NO_FILEFORMAT", "the mandatory '##fileformat' line is missing")
    elif not header.fileformat.startswith("VCFv4"):
        report.add("warning", "UNSUPPORTED_VERSION", f"{header.fileformat}: only VCF 4.x semantics are implemented")
    if header.reference is None and not header.assemblies:
        report.add("warning", "NO_REFERENCE_DECLARED", "the header does not name a reference genome or assembly")
    if not header.contigs:
        report.add("warning", "NO_CONTIGS", "the header has no ##contig lines")


def _check_records(dataset: VCFDataset, report: ValidationReport) -> None:
    header = dataset.header
    seen: set[str] = set()
    finished: set[str] = set()
    previous: VariantRecord | None = None
    undeclared: dict[tuple[str, str], int] = {}
    ploidies: set[int] = set()
    annotated = 0
    if not dataset.records:
        report.add("warning", "NO_RECORDS", "the file contains no interpretable variant records")
    for record in dataset.records:
        line = record.line_number
        if previous is not None and record.chrom != previous.chrom:
            finished.add(previous.chrom)
            if record.chrom in finished:
                report.add(
                    "warning", "CONTIG_NOT_CONTIGUOUS", f"contig {record.chrom!r} appears in separate blocks", line
                )
        elif previous is not None and record.pos < previous.pos:
            report.add("warning", "UNSORTED", f"position {record.pos} follows {previous.pos}", line)
        previous = record
        key = record.key.upper()
        if key in seen:
            report.add("warning", "DUPLICATE_RECORD", f"{record.key} occurs more than once", line)
        seen.add(key)
        if record.qual is None:
            report.add("info", "MISSING_QUAL", "QUAL is missing", line)
        if not record.alts:
            report.add("info", "NO_ALT", "no ALT allele (monomorphic reference record)", line)
        if any(a.upper() == record.ref.upper() for a in record.alts):
            report.add("warning", "ALT_EQUALS_REF", "an ALT allele is identical to REF", line)
        if set(record.ref.upper()) - set("ACGTN"):
            report.add(
                "warning", "IUPAC_REF", f"REF {_short(record.ref)} has ambiguity codes, which VCF does not allow", line
            )
        _collect_undeclared(record, header, undeclared)
        _check_numbers(record, header, report)
        annotated += any(k in record.info for k in ANNOTATION_KEYS)
        if record.genotypes:
            if record.format_keys[0] != "GT":
                report.add("warning", "GT_NOT_FIRST", "GT must be the first FORMAT key", line)
            ploidies.update(g.ploidy for g in record.genotypes if g.is_fully_called)
            if not any(g.called for g in record.genotypes):
                report.add("info", "ALL_MISSING", "every genotype is missing", line)
            _check_counts(record, report)
        elif dataset.samples:
            report.add("warning", "NO_GT", "samples are present but FORMAT has no GT", line)
    for (kind, name), first in undeclared.items():
        report.add("warning", f"UNDECLARED_{kind}", f"{kind} {name!r} is used but not declared in the header", first)
    if len(ploidies) > 1:
        report.add("info", "MIXED_PLOIDY", f"called genotypes have ploidies {sorted(ploidies)}")
    declared = [k for k in ANNOTATION_KEYS if k in header.info]
    if dataset.records and not annotated:
        report.add("info", "NO_ANNOTATION", "no functional annotation (ANN, CSQ or BCSQ) is present")
    elif declared and annotated < len(dataset.records):
        missing = len(dataset.records) - annotated
        report.add("info", "PARTIAL_ANNOTATION", f"{missing} record(s) lack the {'/'.join(declared)} annotation")


def _collect_undeclared(record: VariantRecord, header: VCFHeader, found: dict[tuple[str, str], int]) -> None:
    line = record.line_number
    if header.contigs and record.chrom not in header.contigs:
        found.setdefault(("CONTIG", record.chrom), line)
    for key in record.info:
        if key not in header.info:
            found.setdefault(("INFO", key), line)
    for key in record.format_keys:
        if key not in header.formats:
            found.setdefault(("FORMAT", key), line)
    for key in record.filters or ():
        if key not in header.filters and key != "PASS":
            found.setdefault(("FILTER", key), line)


def _check_numbers(record: VariantRecord, header: VCFHeader, report: ValidationReport) -> None:
    n_alt = len(record.alts)
    expected = {"A": n_alt, "R": n_alt + 1}
    for key, value in record.info.items():
        want = expected.get(header.info[key].number) if key in header.info else None
        if want is not None and n_alt and isinstance(value, str) and value != MISSING:
            got = value.count(",") + 1
            if got != want:
                report.add(
                    "warning", "INFO_CARDINALITY", f"INFO/{key} has {got} value(s), expected {want}", record.line_number
                )
    for key in record.format_keys:
        want = expected.get(header.formats[key].number) if key in header.formats else None
        if want is None or not n_alt:
            continue
        if any(v is not None and v.count(",") + 1 != want for v in record.format_values(key)):
            report.add(
                "warning",
                "FORMAT_CARDINALITY",
                f"FORMAT/{key} does not have {want} values in every sample",
                record.line_number,
            )


def _check_counts(record: VariantRecord, report: ValidationReport) -> None:
    freqs = allele_frequencies(record.genotypes, len(record.alts))
    counts = freqs.counts or ()
    observed = {"AC": ",".join(map(str, counts[1:])), "AN": str(freqs.an)}
    for key, value in observed.items():
        declared = record.info_str(key)
        if declared is not None and value and declared != value:
            report.add(
                "warning", f"INFO_{key}_MISMATCH", f"INFO/{key}={declared}, genotypes give {value}", record.line_number
            )


def require_usable(dataset: VCFDataset) -> None:
    """Raise when a file has data lines but none could be interpreted."""
    if dataset.malformed and not dataset.records:
        first = dataset.malformed[0]
        raise InputFileError(
            f"None of the {len(dataset.malformed)} data lines could be interpreted; "
            f"line {first.line_number}: {first.message}"
        )
