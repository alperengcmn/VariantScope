"""HTML, Markdown and JSON reports.

Reports are rendered from the JSON summary alone, so ``variantscope report`` can rebuild
them without the VCF. Interpretive sentences are derived from the numbers by fixed rules
and never assert biological or clinical effects.
"""

from __future__ import annotations

import base64
import json
from pathlib import Path
from typing import Any

from jinja2 import Environment, PackageLoader, StrictUndefined

from variantscope.exceptions import InputFileError
from variantscope.utils import to_jsonable, write_json, write_text, write_tsv

DISCLAIMER = (
    "Computational annotation does not establish clinical pathogenicity. The presence, frequency or predicted "
    "consequence of a variant is not evidence that it causes disease. This report is for research use only."
)

METHODS: list[tuple[str, str]] = [
    ("Coordinates", "VCF and GFF3 positions are 1-based; intervals are closed. No coordinate is converted between assemblies."),
    ("Parsing", "Records that violate the VCF specification are excluded and listed with line number and reason; they are never dropped silently."),
    ("Classification", "Each ALT allele is classified after trimming the bases it shares with REF (suffix first, then prefix). Symbolic alleles and breakends form their own classes and are never counted as SNPs or indels. Sites whose ALT alleles differ in class are labelled 'mixed'."),
    ("Ts/Tv", "Transitions (A<->G, C<->T) over transversions, counted per SNP allele, including SNP alleles at multiallelic sites. MNPs are not decomposed."),
    ("Filtering", "Hard filters run in a fixed order: genotype masking, sample removal, site filters. Every site filter is evaluated for every record. Statistics after the filtering section describe the passing variants only."),
    ("Allele frequency", "AF = AC / AN. AN is the number of called alleles, so missing alleles are excluded and haploid calls contribute one allele. Frequencies are reported for every ALT allele. MAF = min(p, 1 - p) is defined for biallelic sites only."),
    ("Genotypes", "Genotype frequencies are relative to fully called genotypes. The missing rate is the share of genotypes with at least one missing allele. Heterozygosity is relative to fully called genotypes of ploidy two or higher. Expected heterozygosity uses the small-sample correction of [11]."),
    ("Hardy-Weinberg", "Exact test [4] for biallelic, polymorphic loci where all called genotypes are diploid, outside the configured non-autosomal contigs. q-values use the Benjamini-Hochberg procedure [5]."),
    ("Annotation", "The source is stated in the results. GFF3 overlap gives positions, not protein effects. Severity order and impact classes follow Ensembl [6]."),
    ("Genes", "A variant overlapping several genes is counted in each of them."),
    ("Populations", "Populations are those defined in the metadata file. FST is Hudson's estimator, combined over sites as a ratio of averages [7]. Allele counts are compared with Fisher's exact test, which treats alleles as independent draws."),
]  # fmt: skip

LIMITATIONS: list[str] = [
    "Variants are taken as called: errors of sequencing, alignment and variant calling propagate into every statistic.",
    "Indel representation is not unique. Counts and matches of indels depend on whether the input was normalised.",
    "Allele frequencies describe the analysed samples. They are not population frequencies unless the sampling design supports it, and relatedness is not modelled.",
    "Hard filters are user-chosen thresholds, not a statistical model of variant quality.",
    "Consequence predictions depend on the gene models and tool used, consider variants one at a time, and are not experimental evidence.",
    "Heterozygote allele-balance p-values assume independent reads and are descriptive only.",
    "FST and Fisher tests have limited precision for small samples; no confidence interval is computed.",
]

REFERENCES: list[str] = [
    "Danecek P, et al. The variant call format and VCFtools. Bioinformatics. 2011;27(15):2156-2158. doi:10.1093/bioinformatics/btr330",
    "Danecek P, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008. doi:10.1093/gigascience/giab008",
    "Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. Bioinformatics. 2015;31(13):2202-2204. doi:10.1093/bioinformatics/btv112",
    "Wigginton JE, Cutler DJ, Abecasis GR. A note on exact tests of Hardy-Weinberg equilibrium. Am J Hum Genet. 2005;76(5):887-893. doi:10.1086/429864",
    "Benjamini Y, Hochberg Y. Controlling the false discovery rate. J R Stat Soc B. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x",
    "McLaren W, et al. The Ensembl Variant Effect Predictor. Genome Biol. 2016;17:122. doi:10.1186/s13059-016-0974-4",
    "Bhatia G, et al. Estimating and interpreting FST: the impact of rare variants. Genome Res. 2013;23(9):1514-1521. doi:10.1101/gr.154831.113",
    "Danecek P, McCarthy SA. BCFtools/csq: haplotype-aware variant consequences. Bioinformatics. 2017;33(13):2037-2039. doi:10.1093/bioinformatics/btx100",
    "Cingolani P, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff: SNPs in the genome of Drosophila melanogaster strain w1118; iso-2; iso-3. Fly. 2012;6(2):80-92. doi:10.4161/fly.19695",
    "Richards S, et al. Standards and guidelines for the interpretation of sequence variants. Genet Med. 2015;17(5):405-424. doi:10.1038/gim.2015.30",
    "Nei M. Estimation of average heterozygosity and genetic distance from a small number of individuals. Genetics. 1978;89(3):583-590. doi:10.1093/genetics/89.3.583",
]

SAMPLE_COLUMNS = ["sample", "n_called", "missing_rate", "heterozygosity", "n_variant_sites", "n_snp", "n_insertion",
                  "n_deletion", "ts_tv_ratio", "n_singletons", "mean_depth", "mean_gq"]  # fmt: skip
GENE_COLUMNS = ["gene_id", "gene_name", "n_sites", "n_alleles", "n_high", "n_moderate", "n_low", "n_modifier",
                "mean_af", "mean_qual", "n_shared_with_other_genes", "consequences"]  # fmt: skip
POPULATION_COLUMNS = ["population", "n_samples", "missing_rate", "segregating_sites", "private_alt_alleles",
                      "mean_observed_heterozygosity", "mean_expected_heterozygosity", "inbreeding_coefficient"]  # fmt: skip


def number(value: Any, digits: int = 3) -> str:
    """Format a value for display; undefined values become ``NA``."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        if value.is_integer() and abs(value) >= 1:
            return f"{int(value):,}"
        return f"{value:,.{digits}f}" if abs(value) >= 10**-digits or value == 0 else f"{value:.1e}"
    if isinstance(value, list):
        return ", ".join(map(str, value))
    return str(value)


def percent(value: float | None) -> str:
    """Format a fraction as a percentage."""
    return "NA" if value is None else f"{value:.1%}"


def interpretation(summary: dict[str, Any]) -> list[str]:
    """Rule-based statements about the results. Each one restates computed values."""
    out = []
    checks, filters, classes = summary["validation"], summary["filtering"], summary["classification"]
    if checks["n_malformed"]:
        out.append(
            f"{number(checks['n_malformed'])} data line(s) could not be interpreted and were excluded; inspect them before relying on totals."
        )
    if any(c["code"] in ("REF_MISMATCH", "REFERENCE_CONTIG") for c in checks["counts"]):
        out.append(
            "REF alleles or contigs disagree with the supplied FASTA. The file was probably called against another assembly."
        )
    if filters["n_rejected"]:
        out.append(
            f"{number(filters['n_rejected'])} of {number(filters['n_input'])} sites failed the hard filters. Removing them changes every statistic below, so conclusions are conditional on these thresholds."
        )
    if (value := classes["ts_tv_ratio"]) is not None:
        snps = classes["transitions"] + classes["transversions"]
        text = f"Ts/Tv is {value:.2f} over {number(snps)} SNP alleles. Random substitution would give 0.5."
        if snps < 100:
            text += " With so few alleles the ratio is imprecise."
        out.append(
            text + " Expected values depend on the species and the targeted regions, so compare only with matched data."
        )
    if n := classes["n_multiallelic_sites"]:
        out.append(
            f"{number(n)} site(s) are multiallelic. Their frequencies are reported per allele, and no MAF is assigned."
        )
    rate = summary["genotypes"]["missing_rate"]
    if rate is not None:
        worst = max(summary["samples"], key=lambda s: s["missing_rate"] or 0.0)
        out.append(
            f"{percent(rate)} of genotypes are not fully called; the highest sample rate is {percent(worst['missing_rate'])} ({worst['sample']})."
        )
    ploidies = summary["genotypes"]["called_genotypes_by_ploidy"]
    if len(ploidies) > 1:
        out.append(
            f"Genotypes of different ploidy ({', '.join(ploidies)}) are present. Allele counts are weighted by the alleles actually called."
        )
    hwe = summary["hardy_weinberg"]
    if hwe["n_tested"]:
        out.append(
            f"{number(hwe['n_q_below_0.05'])} of {number(hwe['n_tested'])} tested loci deviate from Hardy-Weinberg proportions at q < 0.05. Deviations can reflect genotyping error, population mixture, relatedness or selection; the test cannot tell them apart."
        )
    annotation = summary["annotation"]
    if annotation["available"]:
        high = annotation["alleles_by_impact"].get("HIGH", 0)
        out.append(
            f"{number(high)} allele(s) carry a term of the HIGH impact class according to {annotation['source']}. This is a prediction from sequence and gene models, not an observed effect."
        )
    else:
        out.append("No functional annotation was available, so no consequence is reported.")
    for row in summary["population"].get("fst", []):
        if row["fst_hudson"] is not None:
            out.append(
                f"Hudson's FST between {row['population_1']} and {row['population_2']} is {row['fst_hudson']:.3f} over {number(row['n_sites'])} sites ({row['n_samples_1']} and {row['n_samples_2']} samples). It is an estimate for these samples without a confidence interval."
            )
    return out  # fmt: skip


def key_figures(summary: dict[str, Any]) -> list[tuple[str, str]]:
    """Headline numbers."""
    classes, filters = summary["classification"], summary["filtering"]
    types = classes["site_types"]
    indels = types.get("insertion", 0) + types.get("deletion", 0)
    return [
        ("Input sites", number(filters["n_input"])),
        ("Passing sites", number(filters["n_passed"])),
        ("Samples", number(len(summary["samples"]))),
        ("SNP sites", number(types.get("SNP", 0))),
        ("Indel sites", number(indels)),
        ("Multiallelic sites", number(classes["n_multiallelic_sites"])),
        ("Ts/Tv", number(classes["ts_tv_ratio"], 2)),
        ("Missing genotypes", percent(summary["genotypes"]["missing_rate"])),
    ]


def _rows(records: list[dict[str, Any]], columns: list[str], limit: int) -> dict[str, Any]:
    present = [c for c in columns if records and c in records[0]]
    body = []
    for record in records[:limit]:
        body.append([percent(record[c]) if c == "missing_rate" else number(record[c]) for c in present])
    return {"columns": present, "rows": body, "total": len(records), "shown": len(body)}


def _pairs(data: dict[str, Any], first: str, second: str, share: bool = False) -> dict[str, Any]:
    total = sum(v for v in data.values() if isinstance(v, (int, float))) if share else 0
    rows = [
        [k.replace("_", " "), number(v)] + ([percent(v / total) if total else "NA"] if share else [])
        for k, v in data.items()
    ]
    return {
        "columns": [first, second] + (["Share"] if share else []),
        "rows": rows,
        "total": len(rows),
        "shown": len(rows),
    }


def build_context(summary: dict[str, Any]) -> dict[str, Any]:
    """Arrange the JSON summary for the templates."""
    limit = summary["analysis"]["configuration"]["report"]["max_table_rows"]
    filters = summary["filtering"]
    active = {k: v for k, v in filters["parameters"].items() if v not in (None, [], False)}
    frequency = summary["allele_frequency"]
    describe_columns = ["n", "mean", "median", "q1", "q3", "min", "max"]

    def described(items: dict[str, dict[str, Any] | None]) -> dict[str, Any]:
        rows = [
            [name, *(number(stats[c]) for c in describe_columns)]
            for name, stats in items.items()
            if stats and stats["n"]
        ]
        return {"columns": ["Metric", *describe_columns], "rows": rows, "total": len(rows), "shown": len(rows)}

    genotypes = summary["genotypes"]
    genotype_rows = [
        [k.replace("_", " "), number(v), percent(genotypes["frequencies_among_called"].get(k))]
        for k, v in genotypes["counts"].items()
    ]
    quality = summary["quality"]
    counts = summary["validation"]["counts"]
    issues = summary["validation"]["issues"]
    tables = {
        "validation_counts": _rows(counts, ["severity", "code", "count"], 100),
        "validation_issues": _rows(
            [i for i in issues if i["severity"] != "info"], ["severity", "line", "code", "message"], limit
        ),
        "site_types": _pairs(summary["classification"]["site_types"], "Site class", "Sites", share=True),
        "allele_types": _pairs(summary["classification"]["allele_types"], "ALT allele class", "Alleles", share=True),
        "alt_per_site": _pairs(summary["classification"]["alt_alleles_per_site"], "ALT alleles", "Sites"),
        "filters": {
            "columns": ["Filter", "Rejected", "Rejected by this filter alone"],
            "rows": [[k, number(v["total"]), number(v["unique"])] for k, v in filters["rejections_per_filter"].items()],
            "total": len(filters["rejections_per_filter"]),
            "shown": len(filters["rejections_per_filter"]),
        },
        "filter_parameters": _pairs(active, "Parameter", "Value"),
        "masked": _pairs(filters["masked_genotypes"]["by_reason"], "Genotype filter", "Genotypes masked"),
        "frequency": described(
            {
                "ALT allele frequency": frequency.get("alt_allele_frequency"),
                "MAF (biallelic sites)": frequency.get("minor_allele_frequency_biallelic"),
            }
        ),
        "quality": described(
            {
                "QUAL": quality["qual"],
                "INFO/DP": quality["site_depth"],
                "Mean genotype depth": quality["mean_genotype_depth"],
                "Mean genotype quality": quality["mean_genotype_quality"],
                "Heterozygote allele balance": quality["het_allele_balance"],
            }
        ),
        "genotypes": {
            "columns": ["Genotype class", "Count", "Frequency among called"],
            "rows": genotype_rows,
            "total": len(genotype_rows),
            "shown": len(genotype_rows),
        },
        "samples": _rows(summary["samples"], SAMPLE_COLUMNS, limit),
        "consequences": _pairs(
            summary["annotation"].get("alleles_by_category", {}), "Most severe consequence", "ALT alleles", share=True
        ),
        "genes": _rows(summary["genes"]["table"], GENE_COLUMNS, limit),
        "populations": _rows(summary["population"].get("populations", []), POPULATION_COLUMNS, limit),
        "fst": _rows(
            summary["population"].get("fst", []),
            [
                "population_1",
                "population_2",
                "n_samples_1",
                "n_samples_2",
                "n_sites",
                "fst_hudson",
                "mean_abs_delta_af",
            ],
            limit,
        ),
        "files": {
            "columns": ["Role", "File", "SHA-256"],
            "rows": [["input", summary["dataset"]["input_file"], summary["validation"]["sha256"]]]
            + [[k, v["file"], v["sha256"]] for k, v in summary["analysis"]["companion_files"].items()],
            "total": 1,
            "shown": 1,
        },
        "packages": _pairs(summary["analysis"]["packages"], "Package", "Version"),
        "tools": _pairs(summary["analysis"]["external_tools"], "Optional tool", "Status"),
    }
    return {
        "s": summary,
        "title": summary["analysis"]["configuration"]["report"]["title"],
        "key_figures": key_figures(summary),
        "tables": tables,
        "interpretation": interpretation(summary),
        "methods": METHODS,
        "limitations": LIMITATIONS,
        "references": REFERENCES,
        "disclaimer": DISCLAIMER,
        "configuration": json.dumps(summary["analysis"]["configuration"], indent=2),
    }


def _environment(html: bool) -> Environment:
    environment = Environment(
        loader=PackageLoader("variantscope", "templates"),
        autoescape=html,
        undefined=StrictUndefined,
        trim_blocks=True,
        lstrip_blocks=True,
    )
    environment.filters["num"] = number
    environment.filters["pct"] = percent
    environment.filters["cell"] = lambda v: str(v).replace("|", "\\|").replace("\n", " ").replace("<", "&lt;")
    return environment


def render_html(summary: dict[str, Any], folder: Path) -> str:
    """Self-contained HTML; figures found under ``folder`` are embedded."""
    figures = []
    for item in summary.get("figures", []):
        path = folder / item["png"] if item["png"] else None
        data = base64.b64encode(path.read_bytes()).decode("ascii") if path and path.is_file() else None
        reason = item["reason"] or (None if data else "the image file is missing")
        figures.append({**item, "data": data, "reason": reason})
    return _environment(True).get_template("report.html").render(**build_context(summary), figures=figures)


def render_markdown(summary: dict[str, Any]) -> str:
    """Markdown report that links to the figure files."""
    return (
        _environment(False)
        .get_template("report.md")
        .render(**build_context(summary), figures=summary.get("figures", []))
    )


def write_reports(summary: dict[str, Any], folder: Path, formats: set[str]) -> list[Path]:
    """Write the requested formats (``html``, ``markdown``, ``json``) and return their paths."""
    clean = to_jsonable(summary)
    written = []
    if "json" in formats:
        write_json(folder / "results.json", clean)
        written.append(folder / "results.json")
    if "html" in formats:
        write_text(folder / "report.html", render_html(clean, folder))
        written.append(folder / "report.html")
    if "markdown" in formats:
        write_text(folder / "report.md", render_markdown(clean))
        written.append(folder / "report.md")
    return written


def load_summary(path: Path) -> dict[str, Any]:
    """Read a ``results.json`` written by VariantScope."""
    if not path.is_file():
        raise InputFileError(f"Results file not found: {path}")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError) as error:
        raise InputFileError(f"{path.name} is not valid JSON: {error}") from error
    if not isinstance(data, dict) or data.get("schema_version") != "1.0" or "analysis" not in data:
        raise InputFileError(f"{path.name} is not a VariantScope 1.0 results file")
    return data


def write_tables(tables: dict[str, Any], folder: Path) -> list[Path]:
    """Write every non-empty table as TSV."""
    written = []
    for name, frame in tables.items():
        if not frame.empty:
            write_tsv(folder / f"{name}.tsv", frame)
            written.append(folder / f"{name}.tsv")
    return written
