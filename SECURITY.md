# Security policy

## Supported versions

Only the latest release receives security fixes.

## Reporting a vulnerability

Please do not open a public issue. Use the private vulnerability reporting form in the repository's
*Security* tab. Describe the affected version, how to reproduce the problem, and its impact. Do not
attach real genomic data: build a small synthetic file that shows the problem.

## Handling genomic data

- VariantScope runs locally and makes no network requests of its own. Ensembl VEP may, if you remove
  `--offline` from `annotation.vep_args`.
- Reports, tables and filtered VCFs contain sample identifiers and genotypes. Treat them with the
  same care as the input.
- External annotation tools receive positions and alleles only, never genotypes, sample names or INFO.
- External programs are started without a shell. The executable names come from the configuration
  file, so do not run VariantScope with a configuration file you do not trust.
