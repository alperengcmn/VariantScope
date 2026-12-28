"""VCF/BCF reading.

The default backend is a strict pure-Python reader. htslib-based readers coerce or
abort on malformed lines; this one keeps every unreadable line, with its number and
the reason, so nothing is dropped silently. BCF files and indexed region queries go
through cyvcf2, whose output is fed to the same line parser.
"""

from __future__ import annotations

import re
from collections.abc import Iterator
from pathlib import Path

from variantscope.exceptions import HeaderError, InputFileError, RecordError, ToolUnavailableError
from variantscope.models import (
    MISSING,
    HeaderField,
    MalformedRecord,
    VariantRecord,
    VCFDataset,
    VCFHeader,
)
from variantscope.utils import is_gzipped, open_text

FIXED_COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]

_REF = re.compile(r"[ACGTNRYSWKMBDHV]+", re.IGNORECASE)
_SEQ_ALT = re.compile(r"[ACGTNRYSWKMBDHV]+", re.IGNORECASE)
_SYMBOLIC = re.compile(r"<[^<>\s,]+>")
_BREAKEND = re.compile(
    r"[ACGTN]+[\[\]][^\[\]\s,]+[\[\]]|[\[\]][^\[\]\s,]+[\[\]][ACGTN]+|\.[ACGTN]+|[ACGTN]+\.", re.IGNORECASE
)
_ATTRIBUTE = re.compile(r'\s*([^=,\s]+)=("(?:[^"\\]|\\.)*"|[^,]*)(?:,|$)')
_STRUCTURED = re.compile(r"##(INFO|FORMAT|FILTER|ALT|contig)=<(.*)>\s*$")


def is_valid_alt(alt: str) -> bool:
    """True for a sequence, ``*``, symbolic (``<DEL>``) or breakend ALT allele."""
    return alt == "*" or any(p.fullmatch(alt) for p in (_SEQ_ALT, _SYMBOLIC, _BREAKEND))


def parse_header(lines: list[str]) -> VCFHeader:
    """Parse header lines, the last of which must be the ``#CHROM`` line."""
    if not lines or not lines[-1].startswith("#CHROM"):
        raise HeaderError("Missing '#CHROM' header line: this is not a VCF file, or it is truncated")
    columns = lines[-1].split("\t")
    if columns[:8] != FIXED_COLUMNS:
        raise HeaderError(f"The '#CHROM' line must start with the 8 fixed, tab-separated columns; found {columns[:8]}")
    if len(columns) > 8 and columns[8] != "FORMAT":
        raise HeaderError(f"Column 9 must be FORMAT, found {columns[8]!r}")
    samples = columns[9:]
    duplicates = sorted({s for s in samples if samples.count(s) > 1})
    if duplicates:
        raise HeaderError(f"Duplicate sample identifiers: {', '.join(duplicates)}")
    header = VCFHeader(lines=lines, samples=samples)
    targets = {
        "INFO": header.info,
        "FORMAT": header.formats,
        "FILTER": header.filters,
        "ALT": header.alts,
        "contig": header.contigs,
    }
    for line in lines[:-1]:
        if line.startswith("##fileformat="):
            header.fileformat = line.split("=", 1)[1].strip()
        elif line.startswith("##reference="):
            header.reference = line.split("=", 1)[1].strip()
        elif match := _STRUCTURED.match(line):
            attributes = {
                k: v[1:-1].replace('\\"', '"') if v.startswith('"') else v
                for k, v in _ATTRIBUTE.findall(match.group(2))
            }
            if "ID" in attributes:
                targets[match.group(1)][attributes["ID"]] = HeaderField(attributes["ID"], attributes)
    return header


def parse_record(line: str, line_number: int, n_samples: int) -> VariantRecord:
    """Parse one data line, raising :class:`RecordError` if it cannot be interpreted."""
    fields = line.split("\t")
    expected = 9 + n_samples if n_samples else 8
    # A header may declare FORMAT without samples; such records carry 9 columns.
    if len(fields) != expected and not (n_samples == 0 and len(fields) == 9):
        raise RecordError("COLUMN_COUNT", f"expected {expected} tab-separated columns, found {len(fields)}")
    chrom, pos_text, _, ref, alt_text, qual_text = fields[:6]
    if not chrom or any(c.isspace() for c in chrom):
        raise RecordError("BAD_CHROM", f"invalid CHROM {chrom!r}")
    if not (pos_text.isascii() and pos_text.isdigit()):
        raise RecordError("BAD_POS", f"POS {pos_text!r} is not a non-negative integer")
    if not _REF.fullmatch(ref):
        raise RecordError("BAD_REF", f"REF {ref!r} is not a nucleotide sequence")
    alts = () if alt_text == MISSING else tuple(alt_text.split(","))
    for alt in alts:
        if not is_valid_alt(alt):
            raise RecordError("BAD_ALT", f"ALT allele {alt!r} is not valid")
    if len(set(alts)) != len(alts):
        raise RecordError("DUPLICATE_ALT", f"ALT {alt_text!r} lists the same allele twice")
    qual: float | None = None
    if qual_text != MISSING:
        try:
            qual = float(qual_text)
        except ValueError:
            raise RecordError("BAD_QUAL", f"QUAL {qual_text!r} is not numeric") from None
        if not 0 <= qual < float("inf"):
            raise RecordError("BAD_QUAL", f"QUAL {qual_text!r} is not a finite non-negative number")
    record = VariantRecord(fields, line_number, int(pos_text), alts, qual)
    _check_samples(record)
    return record


def _check_samples(record: VariantRecord) -> None:
    keys = record.format_keys
    if not keys:
        return
    for text in record.sample_fields:
        if text.count(":") >= len(keys):
            raise RecordError("SAMPLE_FIELDS", f"sample column {text!r} has more values than FORMAT")
    if "GT" not in keys:
        return
    limit = len(record.alts)
    for genotype in set(record.genotypes):
        if any(a > limit for a in genotype.called):
            raise RecordError(
                "ALLELE_INDEX",
                f"a genotype refers to allele {max(genotype.called)}, but only {limit} ALT allele(s) are listed",
            )


def _parse_lines(lines: Iterator[tuple[int, str]], header: VCFHeader, path: str, backend: str) -> VCFDataset:
    records: list[VariantRecord] = []
    malformed: list[MalformedRecord] = []
    for number, line in lines:
        if not line.strip():
            malformed.append(MalformedRecord(number, "BLANK_LINE", "blank line inside the data section", line))
            continue
        try:
            record = parse_record(line, number, len(header.samples))
        except RecordError as error:
            malformed.append(MalformedRecord(number, error.code, str(error), line))
            continue
        record.index = len(records)
        records.append(record)
    return VCFDataset(path, header, records, malformed, backend)


def _numbered(handle: Iterator[str]) -> Iterator[tuple[int, str]]:
    for number, line in enumerate(handle, start=1):
        yield number, line.rstrip("\r\n")


def _read_python(path: Path) -> VCFDataset:
    header_lines: list[str] = []
    try:
        with open_text(path) as handle:
            lines = _numbered(handle)
            for _, line in lines:
                if not line.startswith("#"):
                    raise HeaderError(f"{path.name}: data line found before the '#CHROM' header line")
                header_lines.append(line)
                if line.startswith("#CHROM"):
                    break
            header = parse_header(header_lines)
            return _parse_lines(lines, header, str(path), "python")
    except (EOFError, OSError) as error:
        raise InputFileError(f"{path.name}: compressed data is truncated or corrupt ({error})") from error
    except UnicodeDecodeError as error:
        raise InputFileError(f"{path.name}: not a UTF-8 text file ({error})") from error


def _read_cyvcf2(path: Path, region: str | None, threads: int) -> VCFDataset:
    try:
        from cyvcf2 import VCF
    except ImportError as error:
        raise ToolUnavailableError(
            "Reading BCF files or indexed regions requires cyvcf2 (not available on Windows)"
        ) from error
    try:
        reader = VCF(str(path), threads=threads)
    except OSError as error:
        raise InputFileError(f"{path.name}: htslib cannot open this file ({error})") from error
    header = parse_header(reader.raw_header.rstrip("\n").split("\n"))
    if region and not any(Path(f"{path}{ext}").exists() for ext in (".tbi", ".csi")):
        reader.close()
        raise InputFileError(
            f"{path.name}: region queries need a .tbi or .csi index (create one with 'tabix -p vcf {path.name}')"
        )
    source = reader(region) if region else reader
    # htslib does not expose source line numbers; ordinal record numbers are used instead.
    lines = ((n, str(v).rstrip("\n")) for n, v in enumerate(source, start=1))
    dataset = _parse_lines(lines, header, str(path), "cyvcf2")
    reader.close()
    return dataset


def is_bcf(path: Path) -> bool:
    """Detect BCF by content (magic ``BCF`` after decompression)."""
    if not is_gzipped(path):
        with path.open("rb") as handle:
            return handle.read(3) == b"BCF"
    import gzip

    try:
        with gzip.open(path, "rb") as handle:
            return handle.read(3) == b"BCF"
    except (EOFError, OSError):
        return False


def read_vcf(path: Path, region: str | None = None, threads: int = 1) -> VCFDataset:
    """Read VCF, gzip/BGZF VCF or BCF. The input is opened read-only."""
    if not path.is_file():
        raise InputFileError(f"File not found: {path}")
    if path.stat().st_size == 0:
        raise InputFileError(f"{path.name} is empty")
    if region or is_bcf(path):
        return _read_cyvcf2(path, region, threads)
    return _read_python(path)
