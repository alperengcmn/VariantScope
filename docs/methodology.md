# Methodology

The steps of `variantscope analyze`, in order.

1. **Read.** Every data line becomes a record or an entry in the malformed list.
2. **Validate.** Header, records and, if a FASTA is given, REF alleles and contig lengths.
3. **Classify** every ALT allele of every input record.
4. **Filter**: mask genotypes, remove samples, evaluate sites.
5. **Measure** the passing sites: frequencies, genotypes, quality.
6. **Annotate** the passing sites and summarise per gene.
7. **Compare** samples and, if metadata define them, populations.
8. **Write** tables, figures, VCFs and reports.

Normalisation is a separate command. It changes how variants are written, so it should be a deliberate step
with its own output rather than a side effect of the analysis.

## Coordinates

| Format | Convention |
| --- | --- |
| VCF `POS` | 1-based; indels include the base before the event |
| GFF3 | 1-based, start and end included |
| Internal intervals | 1-based, start and end included |
| BCF, BED | 0-based; BCF is converted by htslib on reading |

A deletion affects the deleted bases, not the anchor base. An insertion affects the junction between two bases
and overlaps a feature only if it lies strictly inside it. A symbolic allele spans `POS + 1` to `END`, or to
`POS + |SVLEN|`.

## Filtering

| Stage | Filters | Effect |
| --- | --- | --- |
| 1. Genotype | `min_gq`, `min_depth`, allele balance | The call becomes missing |
| 2. Sample | `max_sample_missing` | The sample is removed |
| 3. Site | QUAL, FILTER, missingness, AF, MAF, type | The site is rejected |

Later stages see the result of earlier ones. All site filters are evaluated for every site, so a rejected
variant lists every reason. `filter_decisions.tsv` has one row per input variant. The summary gives, for each
filter, the total number of rejections and the number rejected by that filter alone.

`passed.vcf.gz` contains passing records verbatim unless genotypes were masked or samples removed. In that case
only GT changes, and INFO `AC`, `AN` and `AF` are recomputed if present. `rejected.vcf.gz` is always verbatim.

**Hard filtering is not a quality model.** `quality.py` describes depth, genotype quality and allele balance,
including a binomial test of heterozygote read balance and robust depth outliers. None of these removes a
variant.

## Hardy-Weinberg equilibrium

The exact test of Wigginton et al. (2005). Given *N* genotypes and the two allele counts, the probability of
*n*<sub>AB</sub> heterozygotes is

$$P(n_{AB}) = \frac{2^{n_{AB}}\, N!}{n_{AA}!\, n_{AB}!\, n_{BB}!} \cdot \frac{n_A!\, n_B!}{(2N)!}$$

The p-value sums the probabilities of all outcomes that are no more likely than the observed one. A locus is
tested only if it is biallelic, polymorphic, outside `non_autosomal_contigs`, diploid in every called sample
and called in at least `hwe_min_samples` samples. q-values follow Benjamini and Hochberg (1995). The test pools
all samples: mixing populations is enough to produce a deficit of heterozygotes.

## Populations

Populations come only from the metadata file. For population *k* with ALT frequency $p_k$ and $n_k$ called
alleles, Hudson's estimator (Bhatia et al. 2013) is

$$\hat F_{ST} = \frac{\sum_s \left[(p_1-p_2)^2 - \frac{p_1(1-p_1)}{n_1-1} - \frac{p_2(1-p_2)}{n_2-1}\right]}{\sum_s \left[p_1(1-p_2) + p_2(1-p_1)\right]}$$

The sums run over biallelic sites outside `non_autosomal_contigs` that vary in the two populations together.
The estimate can be slightly negative, which means no detectable differentiation. It is withheld when a
population has fewer than `min_samples_per_population` samples or there are fewer than `min_fst_sites` sites.

Allele counts are compared with Fisher's exact test. It treats the two alleles of a person as independent,
which is an approximation outside Hardy-Weinberg proportions.

## Pairwise samples

Concordance is the share of sites where two samples have the same unphased genotype. Identity by state is the
mean share of alleles in common: 1, 0.5 or 0 per site. Only sites where both samples have a fully called
diploid genotype count.

## How the numbers were checked

| Quantity | Independent check |
| --- | --- |
| Site and allele counts, Ts/Tv | `bcftools stats` on the example cohort |
| AC and AN | Recomputed by `bcftools view` for every example site |
| Per-sample genotype counts | `bcftools stats -s -` |
| Genotype classes per site | cyvcf2 |
| Normalisation | `bcftools norm` on the example cohort and on 400 random variants in repetitive sequence; also a check that each haplotype has one normal form |
| Hardy-Weinberg | A second implementation in exact rational arithmetic, all genotype tables up to N = 15 |
| Expected heterozygosity, FST | Simulation from known frequencies; the FST used to simulate the example cohort |
| Benjamini-Hochberg | `scipy.stats.false_discovery_control` |
| GFF3 overlap | Region agreement with `bcftools csq` |
| Consequences | Codon changes whose effect follows from the genetic code |

## References

1. Wigginton JE, Cutler DJ, Abecasis GR. *Am J Hum Genet* 2005;76:887-893. [doi:10.1086/429864](https://doi.org/10.1086/429864)
2. Benjamini Y, Hochberg Y. *J R Stat Soc B* 1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
3. Bhatia G, et al. *Genome Res* 2013;23:1514-1521. [doi:10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113)
