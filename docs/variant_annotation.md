# Variant annotation

Annotation is optional. Without it, every other analysis still runs, and the report says that no consequence is
available.

> Annotations are computational predictions. They do not show that a variant has an effect, and they do not
> establish clinical pathogenicity.

## Sources

| `--annotator` | Needs | Provides |
| --- | --- | --- |
| `auto` (default) | - | An annotation already in the VCF (CSQ, ANN or BCSQ), otherwise GFF3 overlap, otherwise nothing |
| `gff3` | GFF3 | Position relative to genes and transcripts |
| `csq` | GFF3 (Ensembl style), FASTA | Consequences from bcftools csq, which is included in pysam |
| `snpeff` | SnpEff and a database | Consequences from SnpEff |
| `vep` | Ensembl VEP and a cache | Consequences from VEP |
| `none` | - | Nothing |

If a requested tool is missing, the command stops with an explanation. It does not switch to another source.

External tools receive one row per ALT allele with an internal identifier, so every result maps back to one
allele. They never receive genotypes, sample names or INFO.

**Tested status.** `gff3` and `csq` are tested on the example data. The SnpEff and VEP integrations are tested
with mock programs and with hand-written `ANN` and `CSQ` fields; they were not run against the real programs
before release 1.0.0.

## GFF3 overlap

| Position | Term |
| --- | --- |
| CDS | `coding_sequence_variant` |
| Exon outside the CDS | `5_prime_UTR_variant`, `3_prime_UTR_variant` |
| First or last two bases of an intron | `splice_donor_variant`, `splice_acceptor_variant` |
| Rest of the intron | `intron_variant` |
| Exon of a transcript without CDS | `non_coding_transcript_exon_variant` |
| Insertion exactly at an exon-intron boundary | `splice_region_variant` |
| Within the configured distance of a gene | `upstream_gene_variant`, `downstream_gene_variant` |
| Elsewhere on a contig with genes | `intergenic_variant` |

Strand is taken into account. This source knows *where* a variant lies and not *what it does*: it never reports
missense, synonymous or stop gained. Variants on contigs without gene models remain unannotated.

Every overlapping gene and transcript is kept.

## Consequence categories

Terms are translated to Sequence Ontology names. Where one value per allele is needed, the most severe term is
used, in the order published by Ensembl. The impact class comes from the tool if it provides one, and otherwise
from the Ensembl table; `impact_source` records which.

| Category | Terms | Usual impact |
| --- | --- | --- |
| Stop gained, Stop lost, Start lost | `stop_gained`, `stop_lost`, `start_lost` | HIGH |
| Frameshift | `frameshift_variant` | HIGH |
| Splice donor, Splice acceptor | `splice_donor_variant`, `splice_acceptor_variant` | HIGH |
| Missense | `missense_variant` | MODERATE |
| In-frame insertion, In-frame deletion | `inframe_insertion`, `inframe_deletion` | MODERATE |
| Synonymous | `synonymous_variant`, `stop_retained_variant` | LOW |
| Splice region | `splice_region_variant` and related terms | LOW |
| UTR, Intronic, Upstream, Downstream, Intergenic | the corresponding terms | MODIFIER |

`HIGH` means that the predicted molecular change is large. It is not a statement about disease.

bcftools csq runs in local mode: each variant is judged alone. Two variants in the same codon can have a joint
effect that this mode misses.

## ClinVar

`--clinvar FILE` matches alleles against a ClinVar VCF you downloaded. `CLNSIG`, `CLNREVSTAT` and `CLNDN` are
copied verbatim into `clinvar.tsv`. They are assertions by third parties, with very different levels of review,
and VariantScope neither checks nor interprets them. ClinVar data are not distributed with this software. Both files
must use the same assembly and should be left-aligned; a `chr` prefix is ignored.

## Genes

A variant in two overlapping genes is counted in both. `n_shared_with_other_genes` shows how many sites of a gene
this concerns. Upstream and downstream variants are not counted unless `flanking_counts_as_gene` is set. Counts are
not corrected for gene length, so a long gene has more variants by chance alone.
