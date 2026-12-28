# Allele frequency

## Definitions

For a site with REF allele 0 and ALT alleles 1 to *k*:

$$AN = \sum_{i=0}^{k} AC_i \qquad AF_i = \frac{AC_i}{AN}$$

**The denominator is always AN, the number of called alleles.** It is not twice the number of samples.

| Genotype | Contribution to AN |
| --- | --- |
| `0/1` | 2 |
| `1` | 1 |
| `./1` | 1 |
| `./.` | 0 |
| `0/0/1` | 3 |

If AN is 0, every frequency is undefined and written as `NA`, never as 0.

## Worked example

Genotypes `0/1`, `1/2`, `0/2`, `0/0` at a site `G>A,T`:

| Allele | Count | Frequency |
| --- | --- | --- |
| G (REF) | 4 | 4/8 = 0.50 |
| A | 2 | 2/8 = 0.25 |
| T | 2 | 2/8 = 0.25 |

## ALT frequency is not MAF

The ALT allele is whatever differs from the reference, and it can be the common allele. With genotypes `1/1`,
`1/1`, `1/1`, `0/1`, AF is 0.875 and MAF is 0.125.

$$MAF = \min(p, 1-p)$$

VariantScope defines MAF for biallelic sites only and leaves it empty elsewhere. The column `nonmajor_af`,
$1 - \max_i p_i$ over all alleles, is defined for every site and equals the MAF when there are two alleles.
`min_maf` uses it for multiallelic sites; set `multiallelic_maf: skip` to exempt them. Some tools use the second
most common allele instead, which gives a different number.

## Source of the numbers

| `af_source` | Meaning |
| --- | --- |
| `genotypes` | Counted from GT. Always used when genotypes exist, whatever INFO says |
| `INFO_AC_AN` | Sites-only record with `AC` and `AN` |
| `INFO_AF` | Sites-only record with `AF`; counts are unknown |
| `unavailable` | Nothing usable |

If INFO `AC` or `AN` contradict the genotypes, validation reports it. This often happens after samples were
removed with a tool that does not update INFO.

## Interpretation

A frequency describes the analysed samples. It estimates a population frequency only if they are a random sample
of unrelated individuals. Rare variants are not necessarily harmful, and harmful variants are not necessarily rare.
The spectrum figure shows ALT rather than derived allele frequencies, because the ancestral allele is unknown.
