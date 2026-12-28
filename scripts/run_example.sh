#!/usr/bin/env bash
# Rebuild results/example from the bundled synthetic data.
# The fixed SOURCE_DATE_EPOCH keeps the report timestamp constant between runs.
set -euo pipefail
cd "$(dirname "$0")/.."
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1767225600}"
out="${1:-results/example}"

variantscope analyze \
  --input data/example_vcf/synthetic_cohort.vcf.gz \
  --output "$out" \
  --reference data/example_reference/synthetic_reference.fasta \
  --annotation data/example_reference/synthetic_genes.gff3 \
  --metadata data/example_metadata/samples.tsv \
  --annotator csq \
  --config config/example.yaml \
  --format all

variantscope normalize \
  --input data/example_vcf/synthetic_cohort.vcf.gz \
  --output "$out/normalized/synthetic_cohort.norm.vcf.gz" \
  --reference data/example_reference/synthetic_reference.fasta \
  --assembly VariantScope-synthetic-1
