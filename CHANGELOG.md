# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [1.0.0] - 2026-12-29

### Added

- Strict VCF reader that keeps every malformed line with its number and reason; BCF and indexed region queries through cyvcf2.
- Input validation, including REF alleles and contig lengths against a FASTA.
- Per-allele classification of SNPs, MNPs, insertions, deletions, complex, symbolic and breakend alleles.
- Genotype and allele statistics for any ploidy, partial calls and multiallelic sites.
- Hard filtering at genotype, sample and site level with a full decision log.
- Normalisation (left alignment, parsimony, decomposition) with a transformation log and an optional bcftools backend.
- Annotation from ANN, CSQ and BCSQ fields, GFF3 overlap, bcftools csq, SnpEff, VEP and a local ClinVar file.
- Gene, sample and population summaries, exact Hardy-Weinberg test and Hudson's FST.
- Eleven figures (PNG and SVG) and HTML, Markdown and JSON reports.
- Synthetic example cohort with a generator script.
