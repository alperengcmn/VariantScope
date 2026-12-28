# Synthetic cohort example

VariantScope 1.0.0, 2026-01-01T00:00:00Z, input `synthetic_cohort.vcf.gz`

> Computational annotation does not establish clinical pathogenicity. The presence, frequency or predicted consequence of a variant is not evidence that it causes disease. This report is for research use only.

## Executive summary

- **Input sites:** 624
- **Passing sites:** 580
- **Samples:** 24
- **SNP sites:** 465
- **Indel sites:** 79
- **Multiallelic sites:** 41
- **Ts/Tv:** 1.94
- **Missing genotypes:** 2.8%

## Methods

**Coordinates.** VCF and GFF3 positions are 1-based; intervals are closed. No coordinate is converted between assemblies.

**Parsing.** Records that violate the VCF specification are excluded and listed with line number and reason; they are never dropped silently.

**Classification.** Each ALT allele is classified after trimming the bases it shares with REF (suffix first, then prefix). Symbolic alleles and breakends form their own classes and are never counted as SNPs or indels. Sites whose ALT alleles differ in class are labelled 'mixed'.

**Ts/Tv.** Transitions (A&lt;->G, C&lt;->T) over transversions, counted per SNP allele, including SNP alleles at multiallelic sites. MNPs are not decomposed.

**Filtering.** Hard filters run in a fixed order: genotype masking, sample removal, site filters. Every site filter is evaluated for every record. Statistics after the filtering section describe the passing variants only.

**Allele frequency.** AF = AC / AN. AN is the number of called alleles, so missing alleles are excluded and haploid calls contribute one allele. Frequencies are reported for every ALT allele. MAF = min(p, 1 - p) is defined for biallelic sites only.

**Genotypes.** Genotype frequencies are relative to fully called genotypes. The missing rate is the share of genotypes with at least one missing allele. Heterozygosity is relative to fully called genotypes of ploidy two or higher. Expected heterozygosity uses the small-sample correction of [11].

**Hardy-Weinberg.** Exact test [4] for biallelic, polymorphic loci where all called genotypes are diploid, outside the configured non-autosomal contigs. q-values use the Benjamini-Hochberg procedure [5].

**Annotation.** The source is stated in the results. GFF3 overlap gives positions, not protein effects. Severity order and impact classes follow Ensembl [6].

**Genes.** A variant overlapping several genes is counted in each of them.

**Populations.** Populations are those defined in the metadata file. FST is Hudson's estimator, combined over sites as a ratio of averages [7]. Allele counts are compared with Fisher's exact test, which treats alleles as independent draws.

Active filter parameters:

| Parameter | Value | 
| --- | --- |
| min qual | 30 | 
| missing qual | keep | 
| unfiltered is pass | yes | 
| exclude filters | LowQual | 
| max missing | 0.250 | 
| multiallelic maf | nonmajor | 
| min depth | 8 | 
| missing format value | keep | 
| max sample missing | 0.500 | 


## Results

### Input and validation

624 records interpreted, 0 excluded as malformed, 24 samples. Reference named in the header: synthetic_reference.fasta. Assembly on contig lines: VariantScope-synthetic-1. Reference FASTA: synthetic_reference.fasta.

| severity | code | count | 
| --- | --- | --- |
| info | MIXED_PLOIDY | 1 | 
| info | NO_ANNOTATION | 1 | 


### Quality filtering

580 of 624 sites passed. 131 genotypes were set to missing. Samples removed: none.

| Filter | Rejected | Rejected by this filter alone | 
| --- | --- | --- |
| EXCLUDED_FILTER_VALUE | 44 | 2 | 
| HIGH_MISSINGNESS | 23 | 0 | 
| LOW_QUAL | 41 | 0 | 


| Metric | n | mean | median | q1 | q3 | min | max | 
| --- | --- | --- | --- | --- | --- | --- | --- |
| QUAL | 580 | 673.536 | 653.500 | 522.375 | 804.450 | 255.300 | 1,475.700 | 
| INFO/DP | 576 | 719.859 | 741.500 | 709 | 770.250 | 340 | 839 | 
| Mean genotype depth | 576 | 30.769 | 31.783 | 30.692 | 32.696 | 14.917 | 35.913 | 
| Mean genotype quality | 576 | 69.627 | 69.583 | 67.792 | 71.398 | 62 | 77.292 | 
| Heterozygote allele balance | 549 | 0.501 | 0.500 | 0.474 | 0.529 | 0.308 | 0.714 | 


![Variant quality distribution](figures/06_quality_distribution.png)

*Variant quality distribution. QUAL of all input sites, by filtering outcome. Rejection may be due to filters other than QUAL.*


### Variant classification

| Site class | Sites | Share | 
| --- | --- | --- |
| MNP | 5 | 0.9% | 
| SNP | 465 | 80.2% | 
| complex | 9 | 1.6% | 
| deletion | 46 | 7.9% | 
| insertion | 33 | 5.7% | 
| mixed | 18 | 3.1% | 
| symbolic SV | 4 | 0.7% | 


Transitions: 334. Transversions: 172. Ts/Tv: 1.94. Multiallelic sites: 41.

![SNP and indel distribution](figures/01_variant_types.png)

*SNP and indel distribution. Sites per variant class. 'Mixed' sites carry ALT alleles of different classes.*

![Transition/transversion ratio](figures/02_ts_tv.png)

*Transition/transversion ratio. SNP alleles by substitution, complementary changes combined. Multiallelic SNP alleles are counted individually.*

![Multiallelic site summary](figures/10_multiallelic_summary.png)

*Multiallelic site summary. Number of ALT alleles per site, and the allele classes that co-occur at multiallelic sites.*


### Allele frequency

| Metric | n | mean | median | q1 | q3 | min | max | 
| --- | --- | --- | --- | --- | --- | --- | --- |
| ALT allele frequency | 621 | 0.268 | 0.188 | 0.065 | 0.417 | 0.000 | 0.979 | 
| MAF (biallelic sites) | 539 | 0.212 | 0.188 | 0.083 | 0.333 | 0.000 | 0.500 | 


![Allele frequency spectrum](figures/03_allele_frequency_spectrum.png)

*Allele frequency spectrum. Left: frequency of every ALT allele. Right: minor allele frequency, defined for biallelic sites only.*


### Genotypes

| Genotype class | Count | Frequency among called | 
| --- | --- | --- |
| hom ref | 7,185 | 53.1% | 
| het | 3,523 | 26.0% | 
| hom alt | 1,767 | 13.1% | 
| haploid ref | 731 | 5.4% | 
| haploid alt | 330 | 2.4% | 
| partial missing | 27 | NA | 
| missing | 357 | NA | 


![Genotype distribution](figures/04_genotype_distribution.png)

*Genotype distribution. Genotype classes per sample as a share of all sites.*

![Missingness heatmap](figures/07_missingness_heatmap.png)

*Missingness heatmap. Genotypes that are not fully called, after genotype-level filtering.*


### Samples

| sample | n called | missing rate | heterozygosity | n variant sites | n snp | n insertion | n deletion | ts tv ratio | n singletons | mean depth | mean gq | 
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SYN_A01 | 573 | 1.2% | 0.263 | 230 | 189 | 13 | 20 | 2.203 | 2 | 31.712 | 68.967 | 
| SYN_A02 | 568 | 2.1% | 0.298 | 230 | 190 | 14 | 20 | 2.455 | 1 | 29.850 | 69.549 | 
| SYN_A03 | 566 | 2.4% | 0.264 | 239 | 193 | 15 | 25 | 1.757 | 1 | 31.727 | 69.837 | 
| SYN_A04 | 569 | 1.9% | 0.280 | 232 | 199 | 14 | 18 | 2.109 | 3 | 30.122 | 70.480 | 
| SYN_A05 | 568 | 2.1% | 0.288 | 237 | 193 | 15 | 25 | 2.063 | 4 | 31.660 | 70.386 | 
| SYN_A06 | 574 | 1.0% | 0.269 | 217 | 181 | 13 | 18 | 1.828 | 3 | 29.701 | 68.490 | 
| SYN_A07 | 571 | 1.6% | 0.281 | 236 | 192 | 15 | 26 | 1.909 | 3 | 31.704 | 70.019 | 
| SYN_A08 | 459 | 20.9% | 0.298 | 195 | 162 | 14 | 17 | 1.893 | 0 | 29.770 | 69.337 | 
| SYN_A09 | 573 | 1.2% | 0.263 | 228 | 189 | 17 | 17 | 1.953 | 1 | 31.477 | 70.405 | 
| SYN_A10 | 567 | 2.2% | 0.273 | 221 | 180 | 11 | 24 | 2.214 | 3 | 30.171 | 68.710 | 
| SYN_A11 | 572 | 1.4% | 0.269 | 237 | 191 | 20 | 22 | 2.237 | 2 | 31.258 | 68.918 | 
| SYN_A12 | 569 | 1.9% | 0.280 | 224 | 179 | 14 | 26 | 1.934 | 1 | 30.249 | 69.645 | 
| SYN_B01 | 567 | 2.2% | 0.269 | 220 | 178 | 15 | 24 | 1.825 | 3 | 31.640 | 69.065 | 
| SYN_B02 | 570 | 1.7% | 0.289 | 239 | 198 | 15 | 23 | 1.605 | 5 | 29.959 | 69.502 | 
| SYN_B03 | 570 | 1.7% | 0.282 | 257 | 213 | 18 | 21 | 1.731 | 5 | 31.125 | 69.878 | 
| SYN_B04 | 569 | 1.9% | 0.283 | 225 | 187 | 12 | 18 | 1.750 | 4 | 29.841 | 70.269 | 
| SYN_B05 | 570 | 1.7% | 0.275 | 254 | 212 | 11 | 23 | 1.827 | 3 | 31.436 | 70.005 | 
| SYN_B06 | 561 | 3.3% | 0.330 | 247 | 201 | 16 | 25 | 2.350 | 5 | 29.669 | 69.547 | 
| SYN_B07 | 570 | 1.7% | 0.293 | 254 | 213 | 14 | 23 | 1.840 | 1 | 31.789 | 69.617 | 
| SYN_B08 | 562 | 3.1% | 0.276 | 236 | 188 | 18 | 24 | 1.442 | 1 | 29.887 | 69.634 | 
| SYN_B09 | 563 | 2.9% | 0.284 | 249 | 204 | 17 | 23 | 1.684 | 4 | 31.474 | 70.053 | 
| SYN_B10 | 565 | 2.6% | 0.288 | 234 | 186 | 17 | 27 | 1.862 | 3 | 30.098 | 70.119 | 
| SYN_B11 | 570 | 1.7% | 0.303 | 250 | 209 | 15 | 21 | 1.903 | 2 | 32.074 | 69.201 | 
| SYN_B12 | 570 | 1.7% | 0.289 | 239 | 201 | 17 | 19 | 1.956 | 0 | 30.048 | 69.288 | 


![Sample-level variant burden](figures/05_sample_burden.png)

*Sample-level variant burden. Distinct ALT alleles carried by each sample, counted once per site regardless of dosage.*


### Functional annotation

Source: bcftools csq (local, not haplotype-aware). Evidence: computational prediction; not experimentally validated.

| Most severe consequence | ALT alleles | Share | 
| --- | --- | --- |
| Not annotated | 291 | 46.9% | 
| Missense | 108 | 17.4% | 
| Intronic | 90 | 14.5% | 
| 3' UTR | 36 | 5.8% | 
| Synonymous | 32 | 5.2% | 
| Frameshift | 23 | 3.7% | 
| 5' UTR | 22 | 3.5% | 
| Non-coding transcript | 5 | 0.8% | 
| Splice region | 3 | 0.5% | 
| Stop gained | 3 | 0.5% | 
| In-frame insertion | 2 | 0.3% | 
| Other | 2 | 0.3% | 
| Start lost | 2 | 0.3% | 
| In-frame deletion | 1 | 0.2% | 
| Splice donor | 1 | 0.2% | 


![Functional consequence distribution](figures/09_consequence_distribution.png)

*Functional consequence distribution. Each ALT allele is counted once, by its most severe annotation. These are computational predictions.*


### Genes

| gene id | gene name | n sites | n alleles | n high | n moderate | n low | n modifier | mean af | mean qual | n shared with other genes | consequences | 
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SYNG00005 | SYN5 | 28 | 29 | 5 | 6 | 3 | 15 | 0.262 | 623.479 | 0 | Intronic: 12; Frameshift: 4; Missense: 4; 3' UTR: 3; Synonymous: 2; In-frame deletion: 1; In-frame insertion: 1; Splice region: 1; Start lost: 1 | 
| SYNG00016 | SYN16 | 24 | 25 | 2 | 10 | 1 | 12 | 0.318 | 633.821 | 0 | Missense: 10; Intronic: 9; 3' UTR: 3; Frameshift: 2; Synonymous: 1 | 
| SYNG00011 | SYN11 | 21 | 21 | 2 | 7 | 1 | 11 | 0.364 | 758.695 | 3 | Intronic: 8; Missense: 7; 5' UTR: 2; Frameshift: 2; 3' UTR: 1; Synonymous: 1 | 
| SYNG00017 | SYN17 | 21 | 22 | 3 | 5 | 3 | 11 | 0.279 | 639.524 | 0 | Intronic: 8; Missense: 5; Frameshift: 3; Synonymous: 3; 5' UTR: 2; 3' UTR: 1 | 
| SYNG00018 | SYN18 | 20 | 20 | 2 | 7 | 3 | 8 | 0.264 | 692.310 | 0 | Missense: 7; 3' UTR: 3; Intronic: 3; Synonymous: 3; 5' UTR: 2; Frameshift: 2 | 
| SYNG00001 | SYN1 | 19 | 22 | 0 | 6 | 1 | 15 | 0.280 | 607.347 | 0 | Intronic: 11; Missense: 5; 3' UTR: 2; 5' UTR: 2; In-frame insertion: 1; Synonymous: 1 | 
| SYNG00007 | SYN7 | 19 | 22 | 3 | 9 | 2 | 8 | 0.234 | 808.579 | 0 | Missense: 9; Intronic: 4; 5' UTR: 3; Synonymous: 2; 3' UTR: 1; Frameshift: 1; Start lost: 1; Stop gained: 1 | 
| SYNG00014 | SYN14 | 19 | 19 | 2 | 8 | 4 | 5 | 0.249 | 748.147 | 0 | Missense: 8; Synonymous: 4; 3' UTR: 2; Intronic: 2; 5' UTR: 1; Frameshift: 1; Other: 1 | 
| SYNG00015 | SYN15 | 18 | 20 | 0 | 9 | 1 | 10 | 0.289 | 632.356 | 0 | Missense: 9; Intronic: 6; 3' UTR: 3; 5' UTR: 1; Synonymous: 1 | 
| SYNG00004 | SYN4 | 17 | 17 | 1 | 6 | 2 | 8 | 0.267 | 689.529 | 0 | Missense: 6; Intronic: 5; 5' UTR: 2; Synonymous: 2; 3' UTR: 1; Frameshift: 1 | 
| SYNG00006 | SYN6 | 17 | 18 | 2 | 6 | 4 | 6 | 0.321 | 662.276 | 0 | Missense: 6; Synonymous: 4; 3' UTR: 3; Intronic: 2; 5' UTR: 1; Frameshift: 1; Splice donor: 1 | 
| SYNG00010 | SYN10 | 17 | 20 | 2 | 5 | 2 | 11 | 0.234 | 616.400 | 0 | Intronic: 6; Missense: 5; 3' UTR: 4; Synonymous: 2; 5' UTR: 1; Frameshift: 1; Stop gained: 1 | 
| SYNG00002 | SYN2 | 16 | 17 | 1 | 5 | 4 | 7 | 0.310 | 711.650 | 2 | Missense: 5; 3' UTR: 3; Intronic: 3; Synonymous: 3; 5' UTR: 1; Frameshift: 1; Splice region: 1 | 
| SYNG00009 | SYN9 | 16 | 16 | 1 | 11 | 0 | 4 | 0.259 | 614.087 | 0 | Missense: 11; Intronic: 2; 3' UTR: 1; 5' UTR: 1; Frameshift: 1 | 
| SYNG00013 | SYN13 | 15 | 16 | 3 | 2 | 3 | 8 | 0.243 | 753.493 | 0 | Intronic: 5; Frameshift: 3; 3' UTR: 2; Missense: 2; Synonymous: 2; 5' UTR: 1; Splice region: 1 | 
| SYNG00008 | SYN8 | 13 | 14 | 1 | 6 | 1 | 6 | 0.264 | 658.254 | 0 | Missense: 6; Intronic: 3; 3' UTR: 2; 5' UTR: 1; Stop gained: 1; Synonymous: 1 | 
| SYNG00003 | SYN3-AS | 6 | 6 | 1 | 0 | 0 | 5 | 0.309 | 738.500 | 2 | Non-coding transcript: 5; Other: 1 | 
| SYNG00019 | SYN19 | 6 | 6 | 0 | 3 | 0 | 3 | 0.401 | 723.617 | 0 | Missense: 3; 3' UTR: 1; 5' UTR: 1; Intronic: 1 | 
| SYNG00012 | SYN12-AS | 5 | 5 | 0 | 0 | 0 | 5 | 0.380 | 743.060 | 3 | Non-coding transcript: 5 | 


![Gene-level variant distribution](figures/08_gene_distribution.png)

*Gene-level variant distribution. ALT alleles per gene by predicted impact. An allele in several genes is counted in each.*


### Populations

| population | n samples | missing rate | segregating sites | private alt alleles | mean observed heterozygosity | mean expected heterozygosity | inbreeding coefficient | 
| --- | --- | --- | --- | --- | --- | --- | --- |
| POP_A | 12 | 3.3% | 482 | 72 | 0.277 | 0.276 | -0.003 | 
| POP_B | 12 | 2.2% | 509 | 98 | 0.290 | 0.290 | 2.9e-04 | 


| population 1 | population 2 | n samples 1 | n samples 2 | n sites | fst hudson | mean abs delta af | 
| --- | --- | --- | --- | --- | --- | --- |
| POP_A | POP_B | 12 | 12 | 463 | 0.095 | 0.158 | 


115 multiallelic or non-autosomal site(s) are not used for pairwise tests and FST.

![Population allele frequencies](figures/11_population_frequencies.png)

*Population allele frequencies. ALT allele frequency in the first pair of user-defined populations, biallelic autosomal sites.*


## Interpretation

- 44 of 624 sites failed the hard filters. Removing them changes every statistic below, so conclusions are conditional on these thresholds.
- Ts/Tv is 1.94 over 506 SNP alleles. Random substitution would give 0.5. Expected values depend on the species and the targeted regions, so compare only with matched data.
- 41 site(s) are multiallelic. Their frequencies are reported per allele, and no MAF is assigned.
- 2.8% of genotypes are not fully called; the highest sample rate is 20.9% (SYN_A08).
- Genotypes of different ploidy (1, 2) are present. Allele counts are weighted by the alleles actually called.
- 0 of 463 tested loci deviate from Hardy-Weinberg proportions at q &lt; 0.05. Deviations can reflect genotyping error, population mixture, relatedness or selection; the test cannot tell them apart.
- 31 allele(s) carry a term of the HIGH impact class according to bcftools csq (local, not haplotype-aware). This is a prediction from sequence and gene models, not an observed effect.
- Hudson's FST between POP_A and POP_B is 0.095 over 463 sites (12 and 12 samples). It is an estimate for these samples without a confidence interval.

## Limitations

- Variants are taken as called: errors of sequencing, alignment and variant calling propagate into every statistic.
- Indel representation is not unique. Counts and matches of indels depend on whether the input was normalised.
- Allele frequencies describe the analysed samples. They are not population frequencies unless the sampling design supports it, and relatedness is not modelled.
- Hard filters are user-chosen thresholds, not a statistical model of variant quality.
- Consequence predictions depend on the gene models and tool used, consider variants one at a time, and are not experimental evidence.
- Heterozygote allele-balance p-values assume independent reads and are descriptive only.
- FST and Fisher tests have limited precision for small samples; no confidence interval is computed.

## Reproducibility

| Role | File | SHA-256 | 
| --- | --- | --- |
| input | synthetic_cohort.vcf.gz | b1e49ce81d41055cb77b7d76f248fd73a278988f69b5ef2abb04eedfedb21822 | 
| reference | synthetic_reference.fasta | 60e3ac9495002dbbeb8d0921a8c69d39ebae8f0972e576fe07ae69c0bd86e344 | 
| annotation | synthetic_genes.gff3 | 344a77edbf172dec02026f4718659d0d23e683318db0cbe0137d47ad240c8aee | 
| metadata | samples.tsv | 8a722c0327b373cef71a132aefcca6a7e89f28661390b2abbaed359348bc655c | 


Python 3.13.18 on Linux-6.18.44-fc-v5796-x86_64-with-glibc2.39. The complete configuration is stored in `results.json`.

## References

1. Danecek P, et al. The variant call format and VCFtools. Bioinformatics. 2011;27(15):2156-2158. doi:10.1093/bioinformatics/btr330
2. Danecek P, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008. doi:10.1093/gigascience/giab008
3. Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. Bioinformatics. 2015;31(13):2202-2204. doi:10.1093/bioinformatics/btv112
4. Wigginton JE, Cutler DJ, Abecasis GR. A note on exact tests of Hardy-Weinberg equilibrium. Am J Hum Genet. 2005;76(5):887-893. doi:10.1086/429864
5. Benjamini Y, Hochberg Y. Controlling the false discovery rate. J R Stat Soc B. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x
6. McLaren W, et al. The Ensembl Variant Effect Predictor. Genome Biol. 2016;17:122. doi:10.1186/s13059-016-0974-4
7. Bhatia G, et al. Estimating and interpreting FST: the impact of rare variants. Genome Res. 2013;23(9):1514-1521. doi:10.1101/gr.154831.113
8. Danecek P, McCarthy SA. BCFtools/csq: haplotype-aware variant consequences. Bioinformatics. 2017;33(13):2037-2039. doi:10.1093/bioinformatics/btx100
9. Cingolani P, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff: SNPs in the genome of Drosophila melanogaster strain w1118; iso-2; iso-3. Fly. 2012;6(2):80-92. doi:10.4161/fly.19695
10. Richards S, et al. Standards and guidelines for the interpretation of sequence variants. Genet Med. 2015;17(5):405-424. doi:10.1038/gim.2015.30
11. Nei M. Estimation of average heterozygosity and genetic distance from a small number of individuals. Genetics. 1978;89(3):583-590. doi:10.1093/genetics/89.3.583
