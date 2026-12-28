# Genotype analysis

## Classes

| Class | Definition | Examples |
| --- | --- | --- |
| `hom_ref` | Ploidy ≥ 2, only allele 0 | `0/0`, `0\|0` |
| `het` | Ploidy ≥ 2, at least two different alleles | `0/1`, `1/2`, `0/0/1` |
| `hom_alt` | Ploidy ≥ 2, one ALT allele throughout | `1/1`, `2\|2` |
| `haploid_ref`, `haploid_alt` | One allele | `0`, `1` |
| `partial_missing` | Some alleles missing | `./1` |
| `missing` | All alleles missing | `./.`, `.` |

`1/2` is heterozygous because the two alleles differ. Such calls are also counted in `n_het_alt_alt`.

Ploidy is read from each genotype. Males on chromosome X, mitochondrial calls and polyploid species therefore
need no setting, and one site may contain several ploidies.

A genotype is phased if all its separators are `|`. Haploid genotypes count as unphased. Phase is reported but
not used in any statistic.

## Rates and their denominators

| Statistic | Numerator | Denominator |
| --- | --- | --- |
| Genotype frequency | Genotypes of the class | Fully called genotypes |
| Missing rate, site | Genotypes with any missing allele | All samples |
| Missing rate, sample | Genotypes with any missing allele | All sites with genotypes |
| Heterozygosity | `het` | Fully called genotypes with ploidy ≥ 2 |
| Expected heterozygosity | see below | Alleles of fully called diploid genotypes |
| ALT allele fraction, sample | ALT alleles | Called alleles of the sample |

Partial calls count as missing in the rates, but their known alleles do count in allele frequencies.

Expected heterozygosity uses all alleles, so it also covers multiallelic sites, with the small-sample correction
of Nei (1978), where *n* is the number of alleles:

$$H_E = \frac{n}{n-1}\left(1 - \sum_i p_i^2\right)$$

The inbreeding coefficient of a population is $1 - \bar H_O / \bar H_E$, from the means over sites. A positive
value may reflect inbreeding, but also hidden population structure or missed heterozygotes.

## Sample burden

| Column | Meaning |
| --- | --- |
| `n_variant_sites` | Sites where the sample carries at least one ALT allele (`*` and placeholders excluded) |
| `n_snp`, `n_insertion`, ... | Distinct ALT alleles of each class, once per site regardless of dosage |
| `n_alt_alleles` | ALT allele copies; `1/1` counts twice |
| `n_singletons` | ALT alleles seen exactly once in the analysed samples |

A sample with many missing genotypes has a lower burden for that reason alone. Compare burdens together with
`missing_rate`.

Reference: Nei M. *Genetics* 1978;89:583-590. [doi:10.1093/genetics/89.3.583](https://doi.org/10.1093/genetics/89.3.583)
