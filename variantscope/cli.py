"""Command line interface. Parses options, calls the library, reports outcomes.

Exit codes: 0 success, 1 input or analysis error, 2 usage error, 3 validation found errors.
"""

from __future__ import annotations

import json
from collections.abc import Iterator
from contextlib import contextmanager
from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import typer

from variantscope import __version__
from variantscope.annotation import annotated_lines
from variantscope.config import Config, load_config
from variantscope.exceptions import VariantScopeError
from variantscope.external import tool_status
from variantscope.filtering import passed_lines, rejected_lines
from variantscope.models import VCFDataset
from variantscope.normalization import normalize_dataset
from variantscope.parser import read_vcf
from variantscope.pipeline import AnalysisInputs, AnalysisResult, analyze, resolve_annotations
from variantscope.reference import ReferenceGenome
from variantscope.reporting import load_summary, write_reports, write_tables
from variantscope.utils import ensure_distinct, to_jsonable, write_json, write_tsv, write_vcf_text
from variantscope.validation import require_usable, validate_file

EXIT_ERROR = 1
EXIT_INVALID = 3

app = typer.Typer(
    name="variantscope",
    help="Genomic variant analysis and annotation toolkit. For research use only.",
    no_args_is_help=True,
    add_completion=False,
    pretty_exceptions_enable=False,
)


class ReportFormat(StrEnum):
    """Report formats."""

    ALL = "all"
    HTML = "html"
    MARKDOWN = "markdown"
    JSON = "json"

    def expand(self) -> set[str]:
        """Concrete formats selected by this choice."""
        return {"html", "markdown", "json"} if self is ReportFormat.ALL else {self.value}


class Annotator(StrEnum):
    """Annotation sources."""

    AUTO = "auto"
    NONE = "none"
    GFF3 = "gff3"
    CSQ = "csq"
    SNPEFF = "snpeff"
    VEP = "vep"


Input = Annotated[Path, typer.Option("--input", "-i", help="VCF, VCF.GZ or BCF file.")]
Output = Annotated[Path, typer.Option("--output", "-o", help="Output directory.")]
OutputFile = Annotated[Path, typer.Option("--output", "-o", help="Output file (.vcf or .vcf.gz).")]
OptionalTable = Annotated[Path | None, typer.Option("--output", "-o", help="Write a TSV file instead of printing.")]
Reference = Annotated[Path | None, typer.Option("--reference", "-r", help="Reference FASTA.")]
Gff3 = Annotated[Path | None, typer.Option("--annotation", "-a", help="GFF3 gene models.")]
Metadata = Annotated[Path | None, typer.Option("--metadata", "-m", help="CSV/TSV sample metadata.")]
ClinVar = Annotated[Path | None, typer.Option("--clinvar", help="Local ClinVar VCF, matched by exact allele.")]
Source = Annotated[Annotator, typer.Option("--annotator", help="Annotation source.")]
ConfigFile = Annotated[Path | None, typer.Option("--config", "-c", help="YAML configuration file.")]
Region = Annotated[str | None, typer.Option("--region", help="chrom:start-end; needs an indexed file and cyvcf2.")]
Threads = Annotated[int | None, typer.Option("--threads", "-t", min=1, help="Threads for htslib and VEP.")]
MinQual = Annotated[float | None, typer.Option("--min-qual", min=0, help="Minimum QUAL.")]
MinDepth = Annotated[
    float | None, typer.Option("--min-depth", min=0, help="Minimum FORMAT/DP; lower calls become missing.")
]
MinGq = Annotated[float | None, typer.Option("--min-gq", min=0, help="Minimum FORMAT/GQ; lower calls become missing.")]
MinMaf = Annotated[float | None, typer.Option("--min-maf", min=0, max=0.5, help="Minimum minor allele frequency.")]
MaxMissing = Annotated[
    float | None, typer.Option("--max-missing", min=0, max=1, help="Maximum missing genotype rate per site.")
]
RequirePass = Annotated[bool, typer.Option("--require-pass", help="Keep only FILTER = PASS (or '.').")]
Format = Annotated[ReportFormat, typer.Option("--format", "-f", help="Report format.")]


def _say(message: str) -> None:
    typer.echo(message, err=True)


@contextmanager
def _errors() -> Iterator[None]:
    """Turn expected failures into one-line messages and exit code 1."""
    try:
        yield
    except (VariantScopeError, OSError) as error:
        typer.secho(f"Error: {error}", fg=typer.colors.RED, err=True)
        raise typer.Exit(EXIT_ERROR) from error


def _configure(path: Path | None, threads: int | None = None, **filters: Any) -> Config:
    config = load_config(path).with_overrides("filtering", **filters)
    if threads is not None:
        from dataclasses import replace

        config = replace(config, threads=threads)
    return config


def _load(path: Path, config: Config, region: str | None = None) -> VCFDataset:
    _say(f"Reading {path.name}")
    dataset = read_vcf(path, region, config.threads)
    if dataset.malformed:
        _say(f"Warning: {len(dataset.malformed)} malformed line(s) excluded and reported")
    require_usable(dataset)
    return dataset


def _write_vcfs(original: VCFDataset, result: AnalysisResult, folder: Path) -> None:
    for name, lines in (
        ("passed.vcf.gz", passed_lines(original, result.filtering, __version__)),
        ("rejected.vcf.gz", rejected_lines(original, result.filtering, __version__)),
    ):
        ensure_distinct(folder / name, Path(original.path))
        write_vcf_text(folder / name, lines)


def _print_filter_summary(summary: dict[str, Any]) -> None:
    typer.echo(f"Passed {summary['n_passed']:,} of {summary['n_input']:,} sites; {summary['n_rejected']:,} rejected")
    for name, counts in summary["rejections_per_filter"].items():
        typer.echo(f"  {name}: {counts['total']:,} ({counts['unique']:,} by this filter alone)")
    if masked := summary["masked_genotypes"]["total"]:
        typer.echo(f"  Genotypes set to missing: {masked:,}")
    if summary["dropped_samples"]:
        typer.echo(f"  Samples removed: {', '.join(summary['dropped_samples'])}")


def _show_version(value: bool) -> None:
    if value:
        typer.echo(f"VariantScope {__version__}")
        for name, status in tool_status().items():
            typer.echo(f"  {name}: {status}")
        raise typer.Exit


@app.callback()
def _root(
    version: Annotated[
        bool, typer.Option("--version", callback=_show_version, is_eager=True, help="Show version and optional tools.")
    ] = False,
) -> None:
    """Genomic variant analysis and annotation toolkit. For research use only."""


@app.command("analyze")
def analyze_command(
    input_path: Input,
    output: Output = Path("results"),
    reference: Reference = None,
    annotation: Gff3 = None,
    metadata: Metadata = None,
    clinvar: ClinVar = None,
    annotator: Source = Annotator.AUTO,
    config_path: ConfigFile = None,
    region: Region = None,
    min_qual: MinQual = None,
    min_depth: MinDepth = None,
    min_gq: MinGq = None,
    min_maf: MinMaf = None,
    max_missing: MaxMissing = None,
    require_pass: RequirePass = False,
    report_format: Format = ReportFormat.ALL,
    threads: Threads = None,
) -> None:
    """Run the complete analysis and write tables, figures, VCFs and reports."""
    with _errors():
        config = _configure(
            config_path, threads, min_qual=min_qual, min_depth=min_depth, min_gq=min_gq, min_maf=min_maf,
            max_missing=max_missing, require_pass=require_pass or None,
        )  # fmt: skip
        dataset = _load(input_path, config, region)
        inputs = AnalysisInputs(reference, annotation, metadata, clinvar, annotator.value)
        result = analyze(dataset, config, inputs, progress=_say)
        _say("Drawing figures")
        from variantscope.visualization import create_figures

        figures = create_figures(result, output / "figures", config.report.figure_dpi)
        result.summary["figures"] = [f.to_dict() for f in figures]
        _say("Writing results")
        write_tables(result.tables, output / "tables")
        _write_vcfs(dataset, result, output / "vcf")
        written = write_reports(result.summary, output, report_format.expand())
    _print_filter_summary(result.summary["filtering"])
    for note in result.summary["notes"]:
        typer.echo(f"Note: {note}")
    typer.echo(f"Results: {', '.join(str(p) for p in written)}")


@app.command()
def validate(
    input_path: Input,
    reference: Reference = None,
    output: Annotated[Path | None, typer.Option("--output", "-o", help="Write the report as JSON.")] = None,
) -> None:
    """Check a file and list every problem. Exit code 3 if there are errors."""
    with _errors():
        report = validate_file(input_path, ReferenceGenome(reference) if reference else None)
        if output is not None:
            ensure_distinct(output, input_path)
            write_json(output, report.to_dict())
    typer.echo(
        f"{input_path.name}: {report.n_records:,} records, {report.n_malformed:,} malformed, {report.n_samples} samples"
    )
    for (severity, code), count in sorted(report.counts.items()):
        typer.echo(f"  {severity:8}{code}: {count:,}")
    for issue in report.issues:
        if issue.severity != "info":
            where = f"line {issue.line}: " if issue.line else ""
            typer.echo(f"    {where}{issue.code}: {issue.message}")
    typer.echo("Result: valid" if report.is_valid else f"Result: {report.total('error'):,} error(s)")
    if not report.is_valid:
        raise typer.Exit(EXIT_INVALID)


@app.command()
def summarize(
    input_path: Input, config_path: ConfigFile = None, region: Region = None, threads: Threads = None
) -> None:
    """Print a JSON summary of variant classes, frequencies and genotypes."""
    with _errors():
        config = _configure(config_path, threads)
        result = analyze(_load(input_path, config, region), config, AnalysisInputs(annotator="none"))
        keys = ("dataset", "classification", "allele_frequency", "genotypes", "quality")
        typer.echo(json.dumps(to_jsonable({k: result.summary[k] for k in keys}), indent=2))


@app.command("filter")
def filter_command(
    input_path: Input,
    output: Output,
    config_path: ConfigFile = None,
    min_qual: MinQual = None,
    min_depth: MinDepth = None,
    min_gq: MinGq = None,
    min_maf: MinMaf = None,
    max_missing: MaxMissing = None,
    require_pass: RequirePass = False,
) -> None:
    """Apply hard filters; write passed and rejected VCFs, decisions and parameters."""
    with _errors():
        config = _configure(
            config_path, min_qual=min_qual, min_depth=min_depth, min_gq=min_gq, min_maf=min_maf,
            max_missing=max_missing, require_pass=require_pass or None,
        )  # fmt: skip
        dataset = _load(input_path, config)
        result = analyze(dataset, config, AnalysisInputs(annotator="none"))
        _write_vcfs(dataset, result, output)
        write_tables({k: result.tables[k] for k in ("filter_decisions", "malformed_records")}, output)
        write_json(output / "filter_summary.json", result.summary["filtering"])
    _print_filter_summary(result.summary["filtering"])


@app.command()
def normalize(
    input_path: Input,
    output: OutputFile,
    reference: Annotated[
        Path, typer.Option("--reference", "-r", help="Reference FASTA the variants were called against.")
    ],
    assembly: Annotated[str | None, typer.Option("--assembly", help="Assembly name recorded in the output.")] = None,
    backend: Annotated[str | None, typer.Option("--backend", help="python or bcftools.")] = None,
    config_path: ConfigFile = None,
) -> None:
    """Left-align, trim and split variants; log every transformation."""
    with _errors():
        config = _configure(config_path).with_overrides("normalization", assembly=assembly, backend=backend)
        ensure_distinct(output, input_path, reference)
        dataset = _load(input_path, config)
        result = normalize_dataset(dataset, ReferenceGenome(reference), config.normalization)
        write_vcf_text(output, result.lines)
        stem = output.name.removesuffix(".gz").removesuffix(".vcf")
        write_tsv(output.with_name(f"{stem}.transformations.tsv"), result.log)
        write_json(output.with_name(f"{stem}.normalization.json"), result.summary)
    typer.echo(f"{result.summary['n_input_records']} records in, {result.summary['n_output_records']} records out")
    for action, count in dict(result.summary["actions"]).items():  # type: ignore[call-overload]
        typer.echo(f"  {action}: {count:,}")


@app.command()
def annotate(
    input_path: Input,
    output: OutputFile,
    annotation: Gff3 = None,
    reference: Reference = None,
    annotator: Source = Annotator.AUTO,
    config_path: ConfigFile = None,
    threads: Threads = None,
) -> None:
    """Add INFO/VS_ANN to a copy of the VCF and write the annotation table."""
    with _errors():
        config = _configure(config_path, threads)
        ensure_distinct(output, input_path, annotation, reference)
        dataset = _load(input_path, config)
        notes: list[str] = []
        inputs = AnalysisInputs(reference, annotation, annotator=annotator.value)
        found = resolve_annotations(dataset, inputs, config, notes)
        if found is None:
            raise VariantScopeError(notes[0] if notes else "Choose an annotation source other than 'none'")
        write_vcf_text(output, annotated_lines(dataset, found))
        stem = output.name.removesuffix(".gz").removesuffix(".vcf")
        write_tsv(output.with_name(f"{stem}.annotations.tsv"), found.table(dataset))
    typer.echo(f"{len(found.records):,} annotations from {found.source} (computational predictions)")
    for note in found.notes:
        typer.echo(f"Note: {note}")


def _emit_table(result: AnalysisResult, name: str, output: Path | None, source: Path) -> None:
    frame = result.tables.get(name)
    if frame is None or frame.empty:
        raise VariantScopeError(f"No {name} table: the file or its annotation has no such information")
    if output is None:
        typer.echo(frame.to_csv(sep="\t", index=False, na_rep="NA", float_format="%.6g"), nl=False)
        return
    ensure_distinct(output, source)
    write_tsv(output, frame)
    typer.echo(f"{len(frame):,} rows written to {output}")


@app.command("sample-stats")
def sample_stats(input_path: Input, output: OptionalTable = None, config_path: ConfigFile = None) -> None:
    """Per-sample genotype, burden and depth statistics as TSV."""
    with _errors():
        config = _configure(config_path)
        result = analyze(_load(input_path, config), config, AnalysisInputs(annotator="none"))
        _emit_table(result, "samples", output, input_path)


@app.command("gene-stats")
def gene_stats(
    input_path: Input,
    output: OptionalTable = None,
    annotation: Gff3 = None,
    reference: Reference = None,
    annotator: Source = Annotator.AUTO,
    config_path: ConfigFile = None,
) -> None:
    """Per-gene variant statistics as TSV."""
    with _errors():
        config = _configure(config_path)
        inputs = AnalysisInputs(reference, annotation, annotator=annotator.value)
        _emit_table(analyze(_load(input_path, config), config, inputs), "genes", output, input_path)


@app.command()
def report(
    input_path: Annotated[Path, typer.Option("--input", "-i", help="results.json from 'variantscope analyze'.")],
    output: Annotated[
        Path | None, typer.Option("--output", "-o", help="Folder; defaults to that of the input.")
    ] = None,
    report_format: Format = ReportFormat.ALL,
) -> None:
    """Rebuild the HTML and Markdown reports from results.json."""
    with _errors():
        summary = load_summary(input_path)
        folder = output or input_path.parent
        source = input_path.parent / "figures"
        if folder.resolve() != input_path.parent.resolve() and source.is_dir():
            import shutil

            shutil.copytree(source, folder / "figures", dirs_exist_ok=True)
        formats = report_format.expand()
        if (folder / "results.json").resolve() == input_path.resolve():
            formats = formats - {"json"}
        written = write_reports(summary, folder, formats)
    typer.echo(f"Written: {', '.join(str(p) for p in written) or 'nothing'}")


def main() -> None:
    """Console entry point."""
    app()
