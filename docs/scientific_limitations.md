# Scientific limitations

## Clinical use

VariantScope is research software. It is not a medical device and must not be used for diagnosis or treatment
decisions. Classifying a variant as pathogenic requires evidence that no VCF contains, such as segregation,
functional assays, phenotype and curated case data, assessed under guidelines like those of Richards et al.
(2015, [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)).

## Input

- Variants are taken as called. Errors of sequencing, alignment and calling carry over into every statistic.
- A plain VCF lists variant sites only. An absent site is either homozygous reference or was never covered, and
  the file cannot tell which.
- Counts of indels depend on their representation. Normalise files before comparing them.
- No assembly conversion is performed. A header can name one assembly while the data come from another; checking
  REF alleles against a FASTA detects this.

## Statistics

- Frequencies describe the samples at hand. Relatedness is not modelled.
- Hard filter thresholds are the user's choice. No default is suggested as generally valid.
- Ts/Tv depends on species, target regions and filtering. There is no universal expected value.
- Hardy-Weinberg tests have little power in small samples and do not identify the cause of a deviation.
- FST is given without a confidence interval. Linkage between sites is ignored.
- Sex chromosomes are recognised by the names in `non_autosomal_contigs`. Extend the list if yours differ.
  Pseudoautosomal regions are not treated separately.
- Heterozygote allele-balance p-values pool reads as if they were independent, so they are too small.

## Annotation

- Results depend on gene models and tool versions. The report records file checksums.
- Consequences are predicted one variant at a time.
- Regulatory, structural and non-coding effects are mostly invisible to these methods.
- For symbolic structural variants only the affected interval is annotated, not the effect.

## Software

- All records are held in memory, and genotypes are processed in Python. The tool suits gene panels, exomes and small
  cohorts. Extract regions or use bcftools first for whole-genome cohorts.
- SnpEff and VEP integrations were tested with mock programs only.
- Windows has no pysam or cyvcf2. Parsing, statistics, filtering, normalisation, GFF3 overlap and reports work without them;
  BCF, region queries, `csq` and the bcftools backend do not. The test suite passes on Linux with both packages
  removed, but it has not been run on Windows itself.
