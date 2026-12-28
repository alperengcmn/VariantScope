"""Variant normalisation: reference validation, decomposition, parsimony, left alignment.

The alignment procedure is that of Tan, Abecasis & Kang (2015): remove shared trailing
bases, extending leftwards with reference sequence whenever an allele becomes empty,
then remove shared leading bases while every allele keeps at least one.

Every change is written to INFO/VS_OLD and to a transformation log. The input file is
never modified, and a reference FASTA is always required.
"""

from __future__ import annotations

import tempfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from variantscope.config import NormalizationConfig
from variantscope.exceptions import ReferenceMismatchError
from variantscope.external import run_bcftools
from variantscope.models import MISSING, VariantRecord, VCFDataset, VCFHeader
from variantscope.parser import read_vcf
from variantscope.reference import ReferenceGenome, check_contigs

OLD_TAG = "VS_OLD"
_HEADER_LINE = (
    f'##INFO=<ID={OLD_TAG},Number=1,Type=String,Description="Original variant. Format: CHROM|POS|REF|ALT|USED_ALT_IDX">'
)
#: Cardinality of reserved keys, used when a header does not declare them.
_RESERVED = {"AC": "A", "AF": "A", "AD": "R", "ADF": "R", "ADR": "R", "PL": "G", "GL": "G", "GP": "G"}


@dataclass
class NormalizationResult:
    """Normalised VCF lines and the log of every record's treatment."""

    header_lines: list[str]
    records: list[list[str]]
    log: pd.DataFrame
    backend: str
    summary: dict[str, object] = field(default_factory=dict)

    @property
    def lines(self) -> list[str]:
        """Complete VCF content."""
        return self.header_lines + ["\t".join(r) for r in self.records]


def is_sequence(allele: str) -> bool:
    """True for alleles written as bases, which are the only ones that can be shifted."""
    return allele.isalpha()


def normalize_alleles(
    chrom: str, pos: int, alleles: list[str], reference: ReferenceGenome, left_align: bool = True
) -> tuple[int, list[str]]:
    """Return the parsimonious, optionally left-aligned form of REF + ALT alleles.

    Without ``left_align`` only shared bases are removed; no reference is consulted.
    """
    alleles = [a.upper() for a in alleles]
    if len(set(alleles)) < 2:
        return pos, alleles
    while len({a[-1] for a in alleles}) == 1:
        if min(len(a) for a in alleles) > 1:
            alleles = [a[:-1] for a in alleles]
        elif left_align and pos > 1:
            pos -= 1
            base = reference.fetch(chrom, pos, pos)
            alleles = [base + a[:-1] for a in alleles]
        else:
            break
    while min(len(a) for a in alleles) > 1 and len({a[0] for a in alleles}) == 1:
        alleles = [a[1:] for a in alleles]
        pos += 1
    return pos, alleles


def _genotype_indices(allele: int, ploidy: int) -> list[int] | None:
    if ploidy == 1:
        return [0, allele]
    if ploidy == 2:
        return [0, allele * (allele + 1) // 2, allele * (allele + 1) // 2 + allele]
    return None


def _subset(value: str, number: str, allele: int, n_alt: int, ploidy: int) -> str:
    """Values of a per-allele field that belong to REF and one ALT allele."""
    if value == MISSING or number not in ("A", "R", "G"):
        return value
    parts = value.split(",")
    n = n_alt + 1
    expected = {"A": n_alt, "R": n, "G": n if ploidy == 1 else n * (n + 1) // 2}[number]
    wanted = {"A": [allele - 1], "R": [0, allele], "G": _genotype_indices(allele, ploidy)}[number]
    if len(parts) != expected or wanted is None:
        return MISSING
    return ",".join(parts[i] for i in wanted)


def _recode_gt(gt: str, allele: int, other: str) -> str:
    out = []
    token = ""
    for char in [*gt, ""]:
        if char.isdigit():
            token += char
            continue
        if token:
            out.append("0" if token == "0" else "1" if int(token) == allele else other)
            token = ""
        out.append(char)
    return "".join(out)


def decompose_record(record: VariantRecord, header: VCFHeader, other_allele: str = "0") -> list[list[str]]:
    """Split a multiallelic record into one record per ALT allele.

    Number=A/R/G fields are subset; G fields of polyploid calls and fields whose length
    contradicts their declaration become missing. In GT the retained ALT becomes ``1``
    and the other ALT alleles become ``other_allele``: ``"0"`` keeps AN, hence each
    allele's frequency, unchanged; ``"."`` states that the call is not described here.
    """
    if len(record.alts) < 2:
        return [list(record.fields)]
    n_alt = len(record.alts)
    out = []
    for index, alt in enumerate(record.alts, start=1):
        fields = list(record.fields[:9])
        fields[4] = alt
        items = []
        for item in record.fields[7].split(";"):
            key, sep, value = item.partition("=")
            number = header.info[key].number if key in header.info else _RESERVED.get(key, MISSING)
            items.append(f"{key}={_subset(value, number, index, n_alt, 2)}" if sep else item)
        fields[7] = ";".join(items)
        genotypes = record.genotypes
        for i, text in enumerate(record.sample_fields):
            ploidy = genotypes[i].ploidy if genotypes else 2
            values = text.split(":")
            for j, key in enumerate(record.format_keys[: len(values)]):
                if key == "GT":
                    values[j] = _recode_gt(values[j], index, other_allele)
                else:
                    number = header.formats[key].number if key in header.formats else _RESERVED.get(key, MISSING)
                    values[j] = _subset(values[j], number, index, n_alt, ploidy)
            fields.append(":".join(values))
        out.append(fields)
    return out


def check_reference(dataset: VCFDataset, reference: ReferenceGenome, on_mismatch: str = "abort") -> set[int]:
    """Verify contigs and REF alleles. Returns indices of mismatching records.

    Contig disagreements always abort: they indicate a different assembly.
    """
    problems = check_contigs(dataset.header, dataset.records, reference)
    if problems:
        raise ReferenceMismatchError("The reference does not belong to this VCF: " + "; ".join(problems[:5]))
    bad = {r.index for r in dataset.records if reference.ref_matches(r) is False}
    if bad and on_mismatch == "abort":
        first = dataset.records[min(bad)]
        raise ReferenceMismatchError(
            f"{len(bad)} of {len(dataset.records)} REF alleles disagree with {reference.path.name} "
            f"(first: line {first.line_number}, {first.key}). Use the assembly the variants were called "
            "against, or set normalization.on_ref_mismatch to 'skip'."
        )
    return bad


def normalize_dataset(
    dataset: VCFDataset, reference: ReferenceGenome, config: NormalizationConfig
) -> NormalizationResult:
    """Normalise a dataset with the configured backend after validating the reference."""
    mismatched = check_reference(dataset, reference, config.on_ref_mismatch)
    if config.backend == "bcftools":
        result = _normalize_bcftools(dataset, reference, config)
    else:
        result = _normalize_python(dataset, reference, config, mismatched)
    actions: Counter[str] = Counter()
    for text in result.log["actions"]:
        actions.update(text.split(","))
    keys = Counter((r[0], r[1], r[3], r[4]) for r in result.records)
    result.summary = {
        "backend": result.backend,
        "reference_file": reference.path.name,
        "assembly": config.assembly or "not declared by the user",
        "n_input_records": len(dataset.records),
        "n_output_records": len(result.records),
        "n_ref_mismatch": len(mismatched),
        "actions": dict(sorted(actions.items())),
        "n_duplicate_records_after": sum(n - 1 for n in keys.values() if n > 1),
        "n_malformed_excluded": len(dataset.malformed),
        "parameters": dict(config.__dict__),
    }
    return result


def _normalize_python(
    dataset: VCFDataset, reference: ReferenceGenome, config: NormalizationConfig, mismatched: set[int]
) -> NormalizationResult:
    output: list[list[str]] = []
    log = []
    for record in dataset.records:
        skip = record.index in mismatched
        split = config.decompose and len(record.alts) > 1 and not skip
        parts = decompose_record(record, dataset.header, config.other_allele) if split else [list(record.fields)]
        for number, fields in enumerate(parts, start=1):
            actions = ["decomposed"] if split else []
            alleles = [fields[3], *([] if fields[4] == MISSING else fields[4].split(","))]
            if skip:
                actions.append("ref_mismatch_skipped")
            elif len(alleles) < 2 or not all(is_sequence(a) for a in alleles):
                actions.append("not_applicable")
            else:
                trimmed_pos, trimmed = normalize_alleles(record.chrom, record.pos, alleles, reference, left_align=False)
                pos, final = normalize_alleles(record.chrom, record.pos, alleles, reference, config.left_align)
                if trimmed != [a.upper() for a in alleles]:
                    actions.append("trimmed")
                if pos < trimmed_pos or (pos == trimmed_pos and final != trimmed):
                    actions.append("left_aligned")
                if {"trimmed", "left_aligned"} & set(actions):
                    fields[1], fields[3], fields[4] = str(pos), final[0], ",".join(final[1:])
            if set(actions) & {"decomposed", "trimmed", "left_aligned"}:
                old = f"{OLD_TAG}={record.chrom}|{record.pos}|{record.ref}|{record.alt_text}"
                old += f"|{number}" if split else ""
                fields[7] = old if fields[7] == MISSING else f"{fields[7]};{old}"
            output.append(fields)
            log.append(
                {
                    "line": record.line_number,
                    "chrom": record.chrom,
                    "old_pos": record.pos,
                    "old_ref": record.ref,
                    "old_alt": record.alt_text,
                    "alt_index": number if split else None,
                    "new_pos": int(fields[1]),
                    "new_ref": fields[3],
                    "new_alt": fields[4],
                    "actions": ",".join(actions) or "unchanged",
                }
            )
    order = {name: i for i, name in enumerate(dict.fromkeys(r.chrom for r in dataset.records))}
    output.sort(key=lambda f: (order[f[0]], int(f[1])))
    return NormalizationResult(_header(dataset, reference, config), output, pd.DataFrame(log), "python")


def _header(dataset: VCFDataset, reference: ReferenceGenome, config: NormalizationConfig) -> list[str]:
    lines = [line for line in dataset.header.lines[:-1] if f"ID={OLD_TAG}," not in line]
    lines.append(_HEADER_LINE)
    lines.append(
        f'##variantscope_normalize=<Reference="{reference.path.name}",Assembly="{config.assembly or "undeclared"}",'
        f"Decompose={config.decompose},LeftAlign={config.left_align}>"
    )
    return [*lines, dataset.header.lines[-1]]


def _normalize_bcftools(
    dataset: VCFDataset, reference: ReferenceGenome, config: NormalizationConfig
) -> NormalizationResult:
    """Run ``bcftools norm``. Only the interpretable records are passed on."""
    with tempfile.TemporaryDirectory(prefix="variantscope_") as folder:
        source, target = Path(folder) / "in.vcf", Path(folder) / "out.vcf"
        body = [r.to_line() for r in dataset.records]
        source.write_text("\n".join(dataset.header.lines + body) + "\n", encoding="utf-8")
        arguments = ["--check-ref", "w", "--old-rec-tag", OLD_TAG, "--no-version", "-O", "v", "-o", str(target)]
        if config.left_align:
            arguments += ["-f", str(reference.path)]
        if config.decompose:
            arguments += ["-m", "-any", "--multi-overlaps", config.other_allele]
        run_bcftools("norm", [*arguments, str(source)])
        result = read_vcf(target)
    log = []
    for record in result.records:
        old = (record.info_str(OLD_TAG) or "").split("|")
        changed = len(old) >= 4
        actions = []
        if changed:
            if len(old) > 4:
                actions.append("decomposed")
            if (old[1], old[2]) != (str(record.pos), record.ref):
                actions.append("realigned")
        log.append(
            {
                "line": None,
                "chrom": record.chrom,
                "old_pos": int(old[1]) if changed else record.pos,
                "old_ref": old[2] if changed else record.ref,
                "old_alt": old[3] if changed else record.alt_text,
                "alt_index": int(old[4]) if len(old) > 4 else None,
                "new_pos": record.pos,
                "new_ref": record.ref,
                "new_alt": record.alt_text,
                "actions": ",".join(actions) or "unchanged",
            }
        )
    return NormalizationResult(result.header.lines, [r.fields for r in result.records], pd.DataFrame(log), "bcftools")
