# VCF interpretation

## Records that are excluded

A record is excluded, and listed in `malformed_records.tsv`, when it cannot be interpreted.

| Code | Problem |
| --- | --- |
| `COLUMN_COUNT` | Number of columns differs from the header |
| `BAD_CHROM`, `BAD_POS` | Empty contig name; position is not a non-negative integer |
| `BAD_REF`, `BAD_ALT`, `DUPLICATE_ALT` | Invalid or repeated allele |
| `BAD_QUAL` | QUAL is not a finite, non-negative number |
| `BAD_GENOTYPE`, `ALLELE_INDEX` | Unreadable GT, or an allele that ALT does not list |
| `SAMPLE_FIELDS` | More sample values than FORMAT keys |
| `BLANK_LINE` | Empty line between records |

Everything else is kept and, if unusual, reported as a warning: unsorted or duplicate records, undeclared
fields, wrong number of values, INFO `AC` or `AN` that contradict the genotypes, ambiguity codes in REF.

## Missing values

| Value | Interpretation |
| --- | --- |
| QUAL `.` | Unknown. Kept by `min_qual` unless `missing_qual: fail` |
| FILTER `.` | No filter was applied, which differs from `PASS`. `unfiltered_is_pass` decides how `require_pass` treats it |
| GT `./.` or `.` | No call |
| GT `./1` | Partial call: one allele is known |
| Trailing sample fields left out | Missing, as the specification allows |

## Allele classes

Bases shared by REF and ALT are removed first, suffix before prefix. The remainder decides the class.

| Remainder | Class | Example |
| --- | --- | --- |
| 1 base to 1 base | SNP | `A>G`, `ACG>ATG` |
| *n* to *n* bases, *n* > 1 | MNP | `AT>GC` |
| nothing to bases | Insertion | `A>AT` |
| bases to nothing | Deletion | `AT>A` |
| different lengths, both non-empty | Complex | `AC>G` |
| `<DEL>`, `<DUP>`, ... | Symbolic SV | `A><DEL>` |
| Brackets, or a leading or trailing dot | Breakend | `G]17:198982]` |
| `*` | Spanning deletion | The base is deleted by an upstream variant |
| `<*>`, `<NON_REF>` | Reference placeholder | gVCF blocks |

Symbolic alleles and breakends are never counted as SNPs or indels, even if their type is a deletion.

A **site** takes the class of its ALT alleles, or `mixed` if they differ. `*` and gVCF placeholders do not
affect the label when a real variant is present. A site is **multiallelic** if it lists more than one ALT
allele, `*` included and gVCF placeholders excluded.

An MNP is any equal-length substitution. It may contain unchanged bases, as in `ACG>TCT`.

## Transitions and transversions

A↔G and C↔T are transitions; the other substitutions are transversions. Every SNP allele counts, including
those at multiallelic sites. Alleles with ambiguity codes count as SNPs but not towards the ratio. The ratio is
undefined without transversions. There are twice as many possible transversions as transitions, so random
substitution gives 0.5.

## Normalisation

`variantscope normalize` needs a reference FASTA, and refuses to run if

- a contig is missing from the FASTA or has another length than the header says, or
- any REF allele differs from the FASTA (`on_ref_mismatch: skip` leaves such records unchanged and logs them).

It then splits multiallelic records and applies the algorithm of Tan et al. (2015). Three outputs are written:
the VCF, a table of all transformations, and a JSON summary with the reference file and assembly label. Changed
records carry their original form in INFO `VS_OLD`.

When `1/2` is split, the other ALT allele is written as `0` by default, as in `bcftools norm`. This keeps AN, and
therefore each allele's frequency, unchanged, but the resulting `0` does not mean that the haplotype carries REF.
Use `other_allele: "."` if that distinction matters.

Symbolic alleles, breakends and `*` are not shifted by the Python backend. Recent versions of `bcftools norm`
do shift symbolic deletions, so the two backends can differ for those records.

Reference: Tan A, Abecasis GR, Kang HM. *Bioinformatics* 2015;31:2202-2204.
[doi:10.1093/bioinformatics/btv112](https://doi.org/10.1093/bioinformatics/btv112)
