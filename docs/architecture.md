# Architecture

VariantScope separates *measuring* from *presenting*. Analytical modules take plain Python objects and
return plain Python objects or data frames. They never import the CLI, the report code or the plots.

```mermaid
flowchart TB
  subgraph Interface
    cli[cli.py]
  end
  subgraph Presentation
    viz[visualization.py]
    rep[reporting.py]
  end
  subgraph Orchestration
    pipe[pipeline.py]
  end
  subgraph Analysis
    val[validation.py]
    cls[classification.py]
    gt[genotypes.py]
    af[allele_frequency.py]
    qual[quality.py]
    filt[filtering.py]
    norm[normalization.py]
    ann[annotation.py]
    gene[gene_analysis.py]
    pop[population.py]
    stat[statistics.py]
  end
  subgraph Foundation
    parse[parser.py]
    ref[reference.py]
    ext[external.py]
    mod[models.py]
    conf[config.py]
  end
  cli --> pipe
  cli --> viz
  cli --> rep
  viz --> pipe
  pipe --> Analysis
  Analysis --> Foundation
```

## Modules

| Module | Responsibility |
| --- | --- |
| `models.py` | `VariantRecord`, `Genotype`, `VCFHeader` and the enumerations. Keeps the original columns verbatim |
| `parser.py` | Strict VCF reader; cyvcf2 for BCF and region queries |
| `validation.py` | Errors, warnings and notes about an input file |
| `reference.py` | FASTA access through pysam, or Biopython when pysam is absent |
| `classification.py` | Class of each ALT allele and of each site |
| `genotypes.py` | Genotype classes per site and per sample |
| `allele_frequency.py` | AC, AN, AF, MAF |
| `quality.py` | Descriptive quality measures; removes nothing |
| `filtering.py` | Hard filters, reasons, filtered VCF output |
| `normalization.py` | Left alignment, trimming, decomposition, transformation log |
| `annotation.py` | ANN, CSQ and BCSQ parsing, GFF3 overlap, external annotators, ClinVar lookup |
| `external.py` | Finds and runs optional tools |
| `gene_analysis.py`, `population.py` | Summaries per gene, sample pair and population |
| `statistics.py` | Statistical functions that know nothing about VCF |
| `pipeline.py` | Runs the analysis and assembles the JSON document |
| `visualization.py`, `reporting.py` | Figures and reports, made from the pipeline result |

## Changes to the originally suggested layout

- `models.py`, `reference.py`, `external.py`, `pipeline.py` and `exceptions.py` were added, so that shared
  types, FASTA access, tool execution and orchestration each have one home.
- The report templates and `default.yaml` live inside the package. A template outside it would be missing
  from an installed wheel. `config/default.yaml` is a copy for users to edit.

## Decisions

**A Python parser as the default.** htslib stops at some malformed lines and silently adjusts others.
VariantScope has to report every bad line with its number, so it reads VCF text itself. The tests compare the
result with cyvcf2 and bcftools. The price is speed; see [limitations](scientific_limitations.md).

**Alleles before sites.** Classification, frequency and annotation all work per ALT allele. Site values are
derived from them, so multiallelic sites need no special case.

**Reports come from the JSON document.** `variantscope report` rebuilds HTML and Markdown from
`results.json`, which guarantees that the JSON holds everything the reports show.

**Matplotlib and Seaborn only.** Plotly was considered. The figures are static, and embedding its JavaScript
would add several megabytes to every report without adding information.

## Exit codes

| Code | Meaning |
| --- | --- |
| 0 | Success |
| 1 | Input or analysis error |
| 2 | Wrong command line usage |
| 3 | `validate` found errors in the file |
