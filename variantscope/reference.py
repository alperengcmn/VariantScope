"""Random access to a reference FASTA.

pysam (indexed) is used when installed, Biopython otherwise. The index is written
next to the FASTA only if that directory is writable; the FASTA is never modified.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from variantscope.exceptions import InputFileError, ReferenceMismatchError
from variantscope.models import VariantRecord, VCFHeader
from variantscope.utils import is_gzipped, open_text


class ReferenceGenome:
    """Reference sequence with 1-based closed coordinates and per-contig caching."""

    def __init__(self, path: Path) -> None:
        """Open a plain or gzip-compressed FASTA file."""
        if not path.is_file():
            raise InputFileError(f"Reference FASTA not found: {path}")
        self.path = path
        self._cache: dict[str, str] = {}
        self._pysam: Any = None
        self._sequences: dict[str, str] = {}
        if not is_gzipped(path):
            try:
                import pysam

                self._pysam = pysam.FastaFile(str(path))
            except (ImportError, OSError, ValueError):
                self._pysam = None
        if self._pysam is not None:
            self.lengths = dict(zip(self._pysam.references, self._pysam.lengths, strict=True))
        else:
            self._sequences = _read_fasta(path)
            self.lengths = {name: len(seq) for name, seq in self._sequences.items()}
        if not self.lengths:
            raise InputFileError(f"{path.name} contains no FASTA sequences")

    def __contains__(self, contig: str) -> bool:
        """True when the FASTA has this contig."""
        return contig in self.lengths

    def sequence(self, contig: str) -> str:
        """Upper-case sequence of one contig."""
        if contig not in self._cache:
            if contig not in self.lengths:
                raise ReferenceMismatchError(f"Contig {contig!r} is not in {self.path.name}")
            text = self._pysam.fetch(contig) if self._pysam is not None else self._sequences[contig]
            self._cache = {contig: text.upper()}
        return self._cache[contig]

    def fetch(self, contig: str, start: int, end: int) -> str:
        """Bases ``start..end`` (1-based, inclusive), clipped to the contig."""
        return self.sequence(contig)[max(start - 1, 0) : max(end, 0)]

    def ref_matches(self, record: VariantRecord) -> bool | None:
        """Compare REF with the FASTA.

        Returns ``None`` when the comparison is undefined (contig absent, or POS 0,
        the telomere convention). An ``N`` on either side matches any base.
        """
        if record.chrom not in self or record.pos == 0:
            return None
        observed = self.fetch(record.chrom, record.pos, record.pos + len(record.ref) - 1)
        ref = record.ref.upper()
        return len(observed) == len(ref) and all(
            a == b or a not in "ACGT" or b not in "ACGT" for a, b in zip(ref, observed, strict=True)
        )


def _read_fasta(path: Path) -> dict[str, str]:
    from Bio import SeqIO

    with open_text(path) as handle:
        return {record.id: str(record.seq) for record in SeqIO.parse(handle, "fasta")}  # type: ignore[no-untyped-call]


def check_contigs(header: VCFHeader, records: list[VariantRecord], reference: ReferenceGenome) -> list[str]:
    """Describe contig-level disagreements between a VCF and a FASTA."""
    problems = []
    used = list(dict.fromkeys(r.chrom for r in records))
    for name in used:
        if name not in reference:
            problems.append(f"contig {name!r} is used by the VCF but absent from {reference.path.name}")
            continue
        declared = header.contig_length(name)
        if declared is not None and declared != reference.lengths[name]:
            problems.append(
                f"contig {name!r}: the VCF header declares {declared} bp, the FASTA has {reference.lengths[name]} bp"
            )
    return problems
