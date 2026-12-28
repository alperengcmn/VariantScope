# VariantScope

**Genomic Variant Analysis & Annotation Toolkit**

VariantScope reads VCF files and reports what is in them: which variants, in which samples, at what frequency
and quality, and where they lie relative to genes. It handles multiallelic sites, any ploidy and missing data
explicitly, states the denominator of every frequency, and never drops a record without telling you.

> [!IMPORTANT]
> **For research use only.** Computational variant annotation does not establish clinical pathogenicity. The
> presence, frequency or predicted consequence of a variant is not evidence that it causes disease.

```bash
pip install .
variantscope analyze --input cohort.vcf.gz --output results/
```

![HTML report preview](docs/images/report_preview.png)

## Contents

| Start | Methods | Results | Project |
| --- | --- | --- | --- |
| [Motivation](#scientific-motivation) | [VCF parsing](#vcf-parsing) | [Gallery](#visualization-gallery) | [Testing](#testing) |
| [Features](#key-features) | [Classification](#variant-classification) | [HTML report](#html-report) | [Structure](#project-structure) |
| [Formats](#supported-input-formats) | [Genotypes](#genotype-analysis) | [Example outputs](#example-outputs) | [Dependencies](#dependencies) |
| [Architecture](#architecture-overview) | [Allele frequency](#allele-frequency) | [Configuration](#configuration) | [Roadmap](#development-roadmap) |
| [Installation](#installation) | [Filtering](#variant-filtering) | [Interpretation](#scientific-interpretation) | [Citation](#citation) |
| [Usage](#usage) | [Normalization](#normalization) | [Limitations](#limitations) | [License](#license) |
| [CLI](#command-line-reference) | [Annotation](#functional-annotation) | [Reproducibility](#reproducibility) | [Author](#author) |

## Scientific motivation

A VCF looks like a table, but several common shortcuts give wrong numbers without any error message:

| Shortcut | What goes wrong |
| --- | --- |
| Dividing by twice the number of samples | Missing genotypes lower every allele frequency |
| Assuming diploidy | Male X and mitochondrial calls are counted twice |
| Treating ALT frequency as MAF | Sites where ALT is the common allele are misjudged |
| Using only the first ALT allele | Multiallelic sites lose part of their variation |
| Comparing unnormalised indels | The same deletion appears as two variants |
| Assigning a variant to one gene | Overlapping genes disappear |
| Skipping unreadable lines | Totals are wrong and nobody notices |

VariantScope makes each of these decisions explicit, documents it, and tests it against independent tools.

## Key features

- **Strict parsing.** Malformed lines are excluded and listed with line number and reason.
- **Validation** of header, records, REF alleles and contig lengths.
- **Classification** of every ALT allele: SNP, MNP, insertion, deletion, complex, symbolic SV, breakend.
- **Genotype statistics** for haploid, diploid and polyploid calls, phased or not, complete or partial.
- **Allele-specific frequencies** at multiallelic sites.
- **Hard filters** for genotypes, samples and sites, with every rejection reason recorded.
- **Normalization** with a log of every change; refuses a mismatched reference.
- **Annotation** from existing `ANN`, `CSQ` or `BCSQ` fields, GFF3 overlap, bcftools csq, SnpEff or VEP.
- **Gene, sample and population summaries**, with an exact Hardy-Weinberg test and Hudson's FST.
- **Eleven figures** as 300 dpi PNG and SVG, and reports in HTML, Markdown and JSON.

## Supported input formats

| Input | Formats | Notes |
| --- | --- | --- |
| Variants | `.vcf`, `.vcf.gz` (BGZF or gzip) | VCF 4.x |
| Variants | `.bcf` | Needs cyvcf2 |
| Region of a file | BGZF VCF or BCF with `.tbi` or `.csi` index | `--region chr:start-end`; needs cyvcf2 |
| Reference | FASTA, plain or gzip | Verifies REF; needed for normalization and `csq` |
| Gene models | GFF3, plain or gzip | Ensembl and NCBI styles; `csq` needs Ensembl style |
| Sample metadata | CSV or TSV | Columns `sample` and `population` by default |
| ClinVar | A ClinVar VCF you downloaded | Exact allele match, values copied verbatim |

Input files are opened read-only, and VariantScope refuses to write its output over them.

## Architecture overview

```mermaid
flowchart TB
  subgraph Inputs
    vcf[VCF / BCF]
    fa[Reference FASTA]
    gff[GFF3]
    meta[Sample metadata]
  end
  subgraph Core["Analysis core (independent of interface)"]
    parser[Parser and validation]
    cls[Classification]
    gt[Genotypes and frequencies]
    flt[Quality and filtering]
    ann[Annotation and genes]
    pop[Samples and populations]
  end
  subgraph Outputs
    fig[Figures: PNG, SVG]
    rep[Reports: HTML, Markdown, JSON]
    tab[Tables: TSV]
    out[Passed and rejected VCF]
  end
  vcf --> parser
  fa --> parser
  parser --> cls --> flt --> gt
  gt --> ann
  gt --> pop
  gff --> ann
  meta --> pop
  ann --> Outputs
  pop --> Outputs
```

What one `analyze` run does:

```mermaid
flowchart TD
  A[Read VCF] --> B{Line readable?}
  B -- no --> M[malformed_records.tsv]
  B -- yes --> C[Validate and classify each ALT allele]
  C --> D[Mask genotypes: GQ, depth, allele balance]
  D --> E[Remove samples with too much missing data]
  E --> F{Site passes every filter?}
  F -- no --> R[rejected.vcf.gz with all reasons]
  F -- yes --> G[passed.vcf.gz]
  G --> H[Frequencies, genotypes, quality]
  H --> I{Annotation source available?}
  I -- yes --> J[Consequences and gene summary]
  I -- no --> K[State that none is available]
  J --> L[Samples and populations]
  K --> L
  L --> N[Figures and reports]
```

Details: [docs/architecture.md](docs/architecture.md).

## Installation

Python 3.11 or newer. Get the source, then use one of the following in its folder.

### pip

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install .
variantscope --version
```

For the exact versions used in development:

```bash
pip install -r requirements-lock.txt
pip install --no-deps .
```

### Conda

```bash
conda env create -f environment.yml
conda activate variantscope
pip install --no-deps .
```

### Optional tools

Nothing below is needed for parsing, statistics, filtering, normalization or GFF3 overlap.

| Tool | Used for | Installation |
| --- | --- | --- |
| bcftools | `--annotator csq`, `--backend bcftools` | Included in pysam |
| tabix | Index for `--region` | `conda install -c bioconda htslib` |
| SnpEff | `--annotator snpeff` | `conda install -c bioconda snpeff`, then download a database |
| Ensembl VEP | `--annotator vep` | `conda install -c bioconda ensembl-vep`, then install a cache |

`variantscope --version` lists what was found.

| Platform | Status |
| --- | --- |
| Linux x86-64 | Tested with Python 3.11, 3.12 and 3.13 |
| macOS, including Apple Silicon | In the CI matrix; not tested before release |
| Windows | pysam and cyvcf2 are not available there, so BCF, `--region`, `csq` and the bcftools backend are not either. Experimental |

## Usage

All commands run on the bundled **synthetic** data: 624 simulated variants in 24 simulated samples.

```bash
# Everything: statistics, annotation, genes, populations, figures, reports
variantscope analyze \
  --input data/example_vcf/synthetic_cohort.vcf.gz \
  --output results/demo \
  --reference data/example_reference/synthetic_reference.fasta \
  --annotation data/example_reference/synthetic_genes.gff3 \
  --metadata data/example_metadata/samples.tsv \
  --annotator csq \
  --config config/example.yaml

# Thresholds on the command line override the configuration file
variantscope analyze -i data/example_vcf/synthetic_cohort.vcf.gz -o results/strict \
  --min-qual 30 --min-depth 10 --min-maf 0.05 --format all

# Is this file valid, and does it match my reference?
variantscope validate -i data/example_vcf/synthetic_cohort.vcf.gz \
  -r data/example_reference/synthetic_reference.fasta

# Left-align, trim and split
variantscope normalize -i data/example_vcf/synthetic_cohort.vcf.gz -o results/norm.vcf.gz \
  -r data/example_reference/synthetic_reference.fasta --assembly VariantScope-synthetic-1

# Tables only
variantscope sample-stats -i data/example_vcf/synthetic_cohort.vcf.gz -o results/samples.tsv
variantscope gene-stats -i data/example_vcf/synthetic_cohort.vcf.gz \
  -a data/example_reference/synthetic_genes.gff3 -o results/genes.tsv
```

A damaged file produces a list of problems rather than a wrong answer. This one returns exit code 3:

```console
$ variantscope validate -i data/example_vcf/malformed_example.vcf
malformed_example.vcf: 2 records, 4 malformed, 2 samples
  error   ALLELE_INDEX: 1
  error   BAD_ALT: 1
  error   BAD_POS: 1
  error   COLUMN_COUNT: 1
  info    NO_ANNOTATION: 1
  warning INFO_AC_MISMATCH: 2
  warning INFO_AN_MISMATCH: 2
    line 24: BAD_POS: POS '12x' is not a non-negative integer
    line 25: BAD_ALT: ALT allele 'Q' is not valid
    line 26: COLUMN_COUNT: expected 11 tab-separated columns, found 7
    line 27: ALLELE_INDEX: a genotype refers to allele 7, but only 1 ALT allele(s) are listed
    line 23: INFO_AC_MISMATCH: INFO/AC=12, genotypes give 0
    line 23: INFO_AN_MISMATCH: INFO/AN=40, genotypes give 4
    line 28: INFO_AC_MISMATCH: INFO/AC=14, genotypes give 2
    line 28: INFO_AN_MISMATCH: INFO/AN=46, genotypes give 4
Result: 4 error(s)
```

From Python:

```python
from pathlib import Path

from variantscope.config import Config
from variantscope.parser import read_vcf
from variantscope.pipeline import analyze

dataset = read_vcf(Path("data/example_vcf/synthetic_cohort.vcf.gz"))
result = analyze(dataset, Config().with_overrides("filtering", min_qual=30.0))

print(result.summary["classification"]["ts_tv_ratio"])
print(result.tables["variants"][["chrom", "pos", "ref", "alt", "alt_af", "maf"]].head())
```

## Command line reference

| Command | Purpose | Main output |
| --- | --- | --- |
| `analyze` | Complete analysis | Reports, figures, tables, VCFs |
| `validate` | Check a file | List of findings, optional JSON |
| `summarize` | Variant, frequency and genotype summary | JSON on standard output |
| `filter` | Hard filters only | Passed and rejected VCF, decisions, parameters |
| `normalize` | Left alignment, trimming, splitting | VCF, transformation log, summary |
| `annotate` | Add INFO `VS_ANN` | VCF and annotation table |
| `sample-stats` | Statistics per sample | TSV |
| `gene-stats` | Statistics per gene | TSV |
| `report` | Rebuild reports from `results.json` | HTML, Markdown |

Options of `analyze`; other commands accept those that apply (`variantscope COMMAND --help`).

| Option | Meaning |
| --- | --- |
| `--input`, `-i` | VCF, VCF.GZ or BCF |
| `--output`, `-o` | Output folder |
| `--reference`, `-r` | FASTA |
| `--annotation`, `-a` | GFF3 |
| `--metadata`, `-m` | Sample metadata |
| `--clinvar` | Local ClinVar VCF |
| `--annotator` | `auto`, `none`, `gff3`, `csq`, `snpeff`, `vep` |
| `--config`, `-c` | YAML configuration |
| `--region` | `chrom:start-end`, for indexed files |
| `--min-qual` | Minimum QUAL |
| `--min-depth`, `--min-gq` | Minimum FORMAT/DP or GQ; **failing genotypes become missing** |
| `--min-maf` | Minimum minor allele frequency |
| `--max-missing` | Maximum share of missing genotypes per site |
| `--require-pass` | Keep only sites with FILTER `PASS` (or `.`) |
| `--format`, `-f` | `all`, `html`, `markdown`, `json` |
| `--threads`, `-t` | Threads for htslib and VEP; the analysis itself uses one |

Exit codes: 0 success, 1 input or analysis error, 2 wrong usage, 3 validation found errors. Results go to standard output,
progress and errors to standard error.

## VCF parsing

VCF text is read by a strict Python parser, because htslib-based readers adjust or abort on malformed lines. A
record is excluded only if it cannot be interpreted, for example because of a non-numeric position or a genotype
that refers to an ALT allele that is not listed. Excluded lines are kept in `malformed_records.tsv` with number,
reason and original text. Unusual but readable records are kept and reported as warnings.

Passing records are written back unchanged, unless a genotype filter altered them.

Full rules: [docs/vcf_interpretation.md](docs/vcf_interpretation.md).

## Variant classification

Each ALT allele is classified on its own, after removing the bases it shares with REF.

### SNP and indel definitions

| Class | Definition after trimming | Example |
| --- | --- | --- |
| SNP | One base replaced by one base | `A>G`, `ACG>ATG` |
| MNP | *n* bases replaced by *n* bases, *n* > 1 | `AT>GC` |
| Insertion | Bases added, none removed | `A>AT` |
| Deletion | Bases removed, none added | `AT>A` |
| Complex | Different lengths, both non-empty | `AC>G` |
| Symbolic SV | `<DEL>`, `<DUP>`, `<INV>`, ... | `A><DEL>` |
| Breakend | Breakend notation | `G]17:198982]` |

Symbolic variants are never counted as SNPs or indels. A site whose ALT alleles belong to different classes is
labelled `mixed`. *Indel* means insertion or deletion of known sequence; complex variants are reported separately.

### Transitions and transversions

$$Ts/Tv = \frac{\text{SNP alleles with } A \leftrightarrow G \text{ or } C \leftrightarrow T}{\text{all other SNP alleles}}$$

SNP alleles at multiallelic sites count individually, MNPs are not split, and the ratio is undefined without
transversions. Random substitution gives 0.5, because there are twice as many possible transversions. Expected
values depend on species and target regions, so VariantScope prints no "good" range.

## Genotype analysis

| Class | Examples | Class | Examples |
| --- | --- | --- | --- |
| Homozygous reference | `0/0` | Haploid reference, alternate | `0`, `1` |
| Heterozygous | `0/1`, `1\|0`, `1/2`, `0/0/1` | Partially missing | `./1` |
| Homozygous alternate | `1/1`, `2/2` | Missing | `./.`, `.` |

Ploidy is read from each genotype and never assumed.

| Statistic | Denominator |
| --- | --- |
| Genotype frequency | Fully called genotypes |
| Missing rate | All genotypes; partial calls count as missing |
| Heterozygosity | Fully called genotypes with ploidy ≥ 2 |

Details: [docs/genotype_analysis.md](docs/genotype_analysis.md).

## Allele frequency

$$AF_i = \frac{AC_i}{AN}, \qquad AN = \sum_{i=0}^{k} AC_i$$

*AC<sub>i</sub>* counts allele *i* over all called alleles. **AN is the number of called alleles**, not twice the number
of samples: `./.` adds nothing, `./1` and `1` add one, `0/1` adds two. If AN is 0, the frequency is undefined and
written as `NA`.

### Minor allele frequency

$$MAF = \min(p,\ 1-p)$$

- MAF differs from the ALT frequency whenever ALT is the more common allele.
- It is reported for biallelic sites only. Multiallelic sites get one frequency per allele and no MAF.
- For filtering multiallelic sites, `min_maf` uses $1 - \max_i p_i$ (column `nonmajor_af`), which can be disabled.
- A low MAF says that a variant is rare in these samples. It does not say that the variant is harmful.

Details and a worked example: [docs/allele_frequency.md](docs/allele_frequency.md).

## Variant filtering

No filter is active by default. Filters run in three stages, each on the result of the previous one.

| Stage | Settings | Effect |
| --- | --- | --- |
| Genotype | `min_gq`, `min_depth`, `min_allele_balance`, `max_allele_balance` | Call becomes missing |
| Sample | `max_sample_missing` | Sample is removed |
| Site | `min_qual`, `require_pass`, `exclude_filters`, `max_missing`, `min_maf`, `min_af`, `max_af`, `include_types`, `exclude_types` | Site is rejected |

Every site filter is evaluated for every site, so a rejected variant lists all its reasons. For the example:

| Filter | Rejected | Rejected by this filter alone |
| --- | --- | --- |
| `EXCLUDED_FILTER_VALUE` | 44 | 2 |
| `LOW_QUAL` | 41 | 0 |
| `HIGH_MISSINGNESS` | 23 | 0 |

These are **hard filters**: fixed thresholds that you choose. They are not a statistical quality model. Descriptive
quality measures (depth, genotype quality, allele balance) are reported separately and never remove anything.

## Normalization

`variantscope normalize` follows Tan et al. (2015) [[3]](#references): split multiallelic records, remove shared
bases, and shift indels as far left as possible. For the example, 624 records become 669, of which 20 were shifted
and 32 trimmed.

- A reference FASTA is required. The command stops if a contig or any REF allele disagrees with it.
- Changed records keep their original form in INFO `VS_OLD`, and a table lists every record and what was done.
- `--backend bcftools` runs `bcftools norm` instead. For sequence variants both backends give the same result in the tests.

`analyze` does not normalize. Normalize first if you want to compare files or match databases.

## Functional annotation

| `--annotator` | Predicts protein effects | Status |
| --- | --- | --- |
| `gff3` | No, position only | Tested |
| `csq` | Yes, with the bcftools bundled in pysam | Tested |
| `snpeff`, `vep` | Yes, with your installation | Tested with mock programs only |

With `auto`, VariantScope uses annotation already present in the VCF, then a GFF3 file, then nothing. A requested
tool that is missing causes an error; a different source is never substituted silently.

Consequences use Sequence Ontology terms: synonymous, missense, stop gained, stop lost, frameshift, in-frame insertion and
deletion, splice donor and acceptor, intronic, upstream, downstream, intergenic and others. Alleles
without a result are shown as *Not annotated*.

A predicted consequence describes a molecular change expected from a gene model. It is not an observed effect.
Details: [docs/variant_annotation.md](docs/variant_annotation.md).

## Gene-level analysis

`genes.tsv` contains, for each gene: number of sites and alleles, variant classes, consequences, impact classes, mean and
maximum allele frequency, mean quality, depth and missingness. `gene_sample_counts.tsv` counts variant sites per
gene and sample.

A variant in two overlapping genes is counted in **both**, and the column `n_shared_with_other_genes` shows how
many sites this concerns. GFF3 coordinates are 1-based and closed, as in VCF. Counts are not corrected for gene
length.

## Population analysis

Populations are the groups in your metadata file. VariantScope does not infer ancestry or structure.

| Output | Method | Requirement |
| --- | --- | --- |
| Observed and expected heterozygosity | Nei's unbiased estimator [[11]](#references) | Diploid calls |
| Hardy-Weinberg test | Exact test [[4]](#references), Benjamini-Hochberg q-values [[5]](#references) | Biallelic, autosomal, ≥ 10 samples |
| Allele frequency differences | Fisher's exact test, q-values | ≥ 5 samples per population |
| FST | Hudson's estimator, ratio of averages [[7]](#references) | ≥ 5 samples per population, ≥ 20 sites |
| Pairwise samples | Concordance and identity by state | Shared diploid calls |

The limits are configurable minimums, not a guarantee of precision. If one is not met, the statistic is left out and
the reason is reported. Sex chromosomes are recognised by name; adapt `non_autosomal_contigs` to your assembly.

The example cohort was simulated with an FST of 0.10. VariantScope estimates 0.095.

Formulas: [docs/methodology.md](docs/methodology.md).

## Visualization gallery

All figures below were generated by `scripts/run_example.sh` from the synthetic cohort.

| | |
| --- | --- |
| ![Variant classes](results/example/figures/01_variant_types.png) | ![Substitution spectrum](results/example/figures/02_ts_tv.png) |
| **Variant classes** | **Substitutions and Ts/Tv** |
| ![Allele frequency spectrum](results/example/figures/03_allele_frequency_spectrum.png) | ![Quality](results/example/figures/06_quality_distribution.png) |
| **Allele frequency spectrum** | **Variant quality by filter outcome** |
| ![Genotypes](results/example/figures/04_genotype_distribution.png) | ![Burden](results/example/figures/05_sample_burden.png) |
| **Genotypes per sample** | **Variant burden per sample** |
| ![Missingness](results/example/figures/07_missingness_heatmap.png) | ![Genes](results/example/figures/08_gene_distribution.png) |
| **Missing genotypes** (one sample was simulated with poor coverage) | **Alleles per gene by predicted impact** |
| ![Consequences](results/example/figures/09_consequence_distribution.png) | ![Multiallelic sites](results/example/figures/10_multiallelic_summary.png) |
| **Predicted consequences** | **Multiallelic sites** |

![Population allele frequencies](results/example/figures/11_population_frequencies.png)

A figure without data is not drawn, and the report states why.

## HTML report

`report.html` is one self-contained file: figures are embedded and nothing is loaded from the internet. It covers
input, validation, filtering, classification, frequencies, genotypes, samples, annotation, genes, populations,
interpretation, methods, limitations and reproducibility. The image at the top of this page shows its first screen.

The interpretation section is written by fixed rules from the computed numbers. It makes no biological or clinical claims.

## Example outputs

```text
results/example/
├── report.html, report.md, results.json
├── figures/                     11 figures as PNG and SVG
├── tables/
│   ├── variants.tsv             one row per passing site
│   ├── alleles.tsv              one row per ALT allele
│   ├── samples.tsv              one row per sample
│   ├── genes.tsv, gene_sample_counts.tsv
│   ├── annotations.tsv          one row per allele and transcript
│   ├── filter_decisions.tsv     every input variant with all rejection reasons
│   ├── missingness.tsv, sample_pairs.tsv
│   └── populations.tsv, population_sites.tsv, population_fst.tsv
├── vcf/                         passed.vcf.gz, rejected.vcf.gz
└── normalized/                  VCF, transformation log, summary
```

`malformed_records.tsv` and `clinvar.tsv` appear when there is something to list. Undefined values are `NA` in tables and
`null` in JSON.

Summary of the example after filtering:

| Quantity | Value |
| --- | --- |
| Sites, input and passing | 624, 580 |
| Genotypes masked by depth | 131 |
| SNP, insertion and deletion sites | 465, 33, 46 |
| Multiallelic sites | 41 |
| Ts/Tv | 1.94 (334 / 172 alleles) |
| Missing genotypes | 2.8% |

## Configuration

Every threshold is in one YAML file. Copy [config/default.yaml](config/default.yaml), which documents all settings, and
change what you need:

```yaml
filtering:
  min_qual: 30
  min_depth: 8
  max_missing: 0.25
  exclude_filters: [LowQual]
annotation:
  upstream_window: 1000
population:
  non_autosomal_contigs: [chrX, chrY, chrM]
```

Unknown keys, wrong types and impossible values are errors. Command line options take precedence. The complete
configuration is stored in every `results.json`.

## Scientific interpretation

| You see | It means | It does not mean |
| --- | --- | --- |
| Low allele frequency | Rare in these samples | Harmful, or rare in the population |
| `HIGH` impact | A large molecular change is predicted | The gene is inactive, or disease follows |
| Many variants in a gene | Many sites overlap it | The gene is important; it may only be long |
| Hardy-Weinberg deviation | Genotype proportions are unexpected | Which cause applies: errors, structure, relatedness, selection |
| High burden in one sample | More ALT alleles were called | Worse health; check missingness and depth first |
| Rejected site | It failed a threshold you set | The variant is false |

## Limitations

- **No clinical use.** Pathogenicity needs evidence that a VCF does not contain [[10]](#references).
- Errors of sequencing, alignment and calling carry over into every statistic.
- Consequences are predicted one variant at a time and depend on the gene models.
- FST and Fisher tests are imprecise for small samples, and no confidence interval is given for FST.
- SnpEff and VEP integrations have only been tested with mock programs.
- All records are held in memory. The tool suits gene panels, exomes and small cohorts, not whole-genome cohorts.

As a guide to scale, one run on a two-core Linux container took 18 s for 10,000 sites × 100 samples.
Measure your own machine with `python scripts/measure_throughput.py 10000 100`.

Full list: [docs/scientific_limitations.md](docs/scientific_limitations.md).

## Reproducibility

Every `results.json` and HTML report records the software version, SHA-256 checksums of the input files, the complete
configuration, package versions, available external tools and a timestamp.

```bash
python scripts/generate_example_data.py    # rebuild the synthetic data from a fixed seed
bash scripts/run_example.sh                # rebuild results/example
```

On the same system with the same package versions, two runs of the example give byte-identical files. The script sets
`SOURCE_DATE_EPOCH`, which fixes the timestamp. Across systems the tables should agree, while images and recorded
platform details can differ.

## Testing

```bash
pip install -e ".[dev]"
make check        # Ruff, mypy (strict), pytest with coverage
```

State of release 1.0.0 (Linux, Python 3.13):

| Check | Result |
| --- | --- |
| pytest | 315 passed, 2 skipped (SnpEff and VEP not installed) |
| Coverage | 99% of the package, branches included |
| Ruff, mypy strict | No findings |
| Other environments | Passes on Python 3.11 and 3.12, with the oldest supported dependencies, and without pysam and cyvcf2 |

Beyond unit tests, results are compared with independent implementations:

| Result | Compared with |
| --- | --- |
| Site counts, Ts/Tv, per-sample counts | `bcftools stats` |
| AC and AN of every example site | `bcftools view` |
| Genotype classes | cyvcf2 |
| Normalization | `bcftools norm`, on the example and 400 random variants |
| Hardy-Weinberg p-values | Exact rational arithmetic, all tables up to 15 genotypes |
| Expected heterozygosity and FST | Simulations with known true values |

## Project structure

```text
VariantScope/
├── variantscope/        package (templates and default.yaml are inside, so that wheels are complete)
├── tests/               test suite
├── docs/                methodology and design
├── config/              default.yaml (documented copy), example.yaml
├── data/                synthetic example data
├── results/example/     committed example output
├── scripts/             example data generator, example run, throughput measurement
├── .github/workflows/   continuous integration
├── pyproject.toml, requirements.txt, requirements-lock.txt, environment.yml
└── CHANGELOG.md, CITATION.cff, CONTRIBUTING.md, LICENSE, Makefile, SECURITY.md
```

## Dependencies

| Package | Used for |
| --- | --- |
| pysam | FASTA access, BGZF output, bundled bcftools (not on Windows) |
| cyvcf2 | BCF and region queries (not on Windows) |
| Biopython | FASTA reading without pysam, and for gzip files |
| pandas, NumPy, SciPy | Tables, arrays, statistical tests |
| Matplotlib, Seaborn | Figures |
| Jinja2, Typer, PyYAML | Reports, command line, configuration |

The minimum versions in `pyproject.toml` are tested, not guessed.

## Citation

If you use VariantScope, please cite it with the metadata in [CITATION.cff](CITATION.cff). There is no DOI yet. Please also cite
the methods and tools you used, such as bcftools [[2]](#references), [[8]](#references), VEP [[6]](#references) or SnpEff [[9]](#references).

### References

1. Danecek P, et al. The variant call format and VCFtools. *Bioinformatics* 2011;27(15):2156-2158. [doi:10.1093/bioinformatics/btr330](https://doi.org/10.1093/bioinformatics/btr330)
2. Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience* 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
3. Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. *Bioinformatics* 2015;31(13):2202-2204. [doi:10.1093/bioinformatics/btv112](https://doi.org/10.1093/bioinformatics/btv112)
4. Wigginton JE, Cutler DJ, Abecasis GR. A note on exact tests of Hardy-Weinberg equilibrium. *Am J Hum Genet* 2005;76(5):887-893. [doi:10.1086/429864](https://doi.org/10.1086/429864)
5. Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B* 1995;57(1):289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
6. McLaren W, et al. The Ensembl Variant Effect Predictor. *Genome Biol* 2016;17:122. [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
7. Bhatia G, et al. Estimating and interpreting FST: the impact of rare variants. *Genome Res* 2013;23(9):1514-1521. [doi:10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113)
8. Danecek P, McCarthy SA. BCFtools/csq: haplotype-aware variant consequences. *Bioinformatics* 2017;33(13):2037-2039. [doi:10.1093/bioinformatics/btx100](https://doi.org/10.1093/bioinformatics/btx100)
9. Cingolani P, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff: SNPs in the genome of *Drosophila melanogaster* strain w1118; iso-2; iso-3. *Fly* 2012;6(2):80-92. [doi:10.4161/fly.19695](https://doi.org/10.4161/fly.19695)
10. Richards S, et al. Standards and guidelines for the interpretation of sequence variants. *Genet Med* 2015;17(5):405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)
11. Nei M. Estimation of average heterozygosity and genetic distance from a small number of individuals. *Genetics* 1978;89(3):583-590. [doi:10.1093/genetics/89.3.583](https://doi.org/10.1093/genetics/89.3.583)

## License

[MIT](LICENSE). External tools and databases have their own licenses.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the setup and the rules for scientific code, and [SECURITY.md](SECURITY.md) for
reporting vulnerabilities and handling genomic data.

## Development roadmap

Not implemented yet, in order of priority:

1. Test the SnpEff and VEP integrations against the real programs.
2. Streaming statistics, so that memory use no longer grows with the number of sites.
3. Haplotype-aware consequences for phased data.
4. Block-jackknife confidence intervals for FST.
5. Separate handling of pseudoautosomal regions.

## Author

Alperen Göçmen

VariantScope is Project 05 of a 14-day challenge to build ten independent bioinformatics tools in Python.
