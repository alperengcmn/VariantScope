#!/usr/bin/env python3
"""Generate the bundled SYNTHETIC example data set.

Every sequence, gene, sample and variant is simulated from a fixed seed. Nothing here
represents a real organism, person or measurement. Allele frequencies in the two
simulated populations follow the Balding-Nichols model with a known FST.

Usage: python scripts/generate_example_data.py [output_directory]
"""

from __future__ import annotations

import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

SEED = 20260505
ASSEMBLY = "VariantScope-synthetic-1"
SIMULATED_FST = 0.10
CONTIGS = {"synth1": 60_000, "synth2": 40_000, "synthX": 20_000, "synthMT": 5_000}
STOPS = {"TAA", "TAG", "TGA"}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}

rng = np.random.default_rng(SEED)


def bases(n: int) -> str:
    return "".join(rng.choice(list("ACGT"), size=n, p=[0.29, 0.21, 0.21, 0.29]))


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def coding_sequence(n_codons: int) -> str:
    codons = ["ATG"]
    while len(codons) < n_codons - 1:
        codon = bases(3)
        if codon not in STOPS:
            codons.append(codon)
    return "".join(codons) + "TAA"


def build_gene(n_codons: int, n_exons: int) -> tuple[str, list[tuple[int, int]], tuple[int, int]]:
    """Transcript-strand pre-mRNA, exon intervals and CDS bounds (0-based, half-open)."""
    cds = coding_sequence(n_codons)
    mature = bases(120) + cds + bases(180)
    cuts = sorted(int(c) for c in rng.choice(np.arange(200, 120 + len(cds) - 60), n_exons - 1, replace=False))
    while any(b - a < 60 for a, b in pairwise(cuts)):
        cuts = sorted(int(c) for c in rng.choice(np.arange(200, 120 + len(cds) - 60), n_exons - 1, replace=False))
    pieces = [mature[a:b] for a, b in zip([0, *cuts], [*cuts, len(mature)], strict=True)]
    text, exons = "", []
    cds_start = cds_end = 0
    done = 0
    for i, piece in enumerate(pieces):
        start = len(text)
        if done <= 120 < done + len(piece):
            cds_start = start + 120 - done
        last = 120 + len(cds) - 1
        if done <= last < done + len(piece):
            cds_end = start + last - done + 1
        text += piece
        exons.append((start, len(text)))
        done += len(piece)
        if i < len(pieces) - 1:
            text += "GT" + bases(int(rng.integers(150, 700))) + "AG"
    return text, exons, (cds_start, cds_end)


def gff_gene(chrom: str, offset: int, strand: str, number: int, length: int,
             exons: list[tuple[int, int]], cds: tuple[int, int]) -> list[str]:  # fmt: skip
    """GFF3 lines in the Ensembl dialect that bcftools csq expects."""

    def place(a: int, b: int) -> tuple[int, int]:
        return (offset + a + 1, offset + b) if strand == "+" else (offset + length - b + 1, offset + length - a)

    gene, name = f"SYNG{number:05d}", f"SYN{number}"
    whole = place(0, length)
    out = [f"{chrom}\tsynthetic\tgene\t{whole[0]}\t{whole[1]}\t.\t{strand}\t.\t"
           f"ID=gene:{gene};Name={name};biotype=protein_coding;gene_id={gene}"]  # fmt: skip
    models = [exons, [exons[0], *exons[2:]]] if number == 1 and len(exons) > 3 else [exons]
    for t, model in enumerate(models, start=1):
        transcript = f"SYNT{number:05d}.{t}"
        out.append(f"{chrom}\tsynthetic\tmRNA\t{whole[0]}\t{whole[1]}\t.\t{strand}\t.\t"
                   f"ID=transcript:{transcript};Parent=gene:{gene};biotype=protein_coding;transcript_id={transcript}")  # fmt: skip
        used = 0
        for a, b in model:
            s, e = place(a, b)
            out.append(f"{chrom}\tsynthetic\texon\t{s}\t{e}\t.\t{strand}\t.\tParent=transcript:{transcript}")
            ca, cb = max(a, cds[0]), min(b, cds[1])
            if ca < cb:
                s, e = place(ca, cb)
                out.append(f"{chrom}\tsynthetic\tCDS\t{s}\t{e}\t.\t{strand}\t{(3 - used % 3) % 3}\t"
                           f"ID=CDS:{transcript};Parent=transcript:{transcript}")  # fmt: skip
                used += cb - ca
            for ua, ub, kind in ((a, min(b, cds[0]), "five_prime_UTR"), (max(a, cds[1]), b, "three_prime_UTR")):
                if ua < ub:
                    s, e = place(ua, ub)
                    out.append(f"{chrom}\tsynthetic\t{kind}\t{s}\t{e}\t.\t{strand}\t.\tParent=transcript:{transcript}")
    return out


def make_alleles(genome: str, pos: int, kind: str) -> tuple[str, list[str]]:
    """REF and ALT strings at a 1-based position."""
    ref = genome[pos - 1]
    others = [b for b in "ACGT" if b not in (ref, TRANSITION[ref])]

    def substitute() -> str:
        return TRANSITION[ref] if rng.random() < 0.68 else str(rng.choice(others))

    size = int(min(rng.geometric(0.35), 24))
    if kind == "snp":
        return ref, [substitute()]
    if kind == "ins":
        return ref, [ref + bases(size)]
    if kind == "del":
        return genome[pos - 1 : pos + size], [ref]
    if kind == "mnp":
        block = genome[pos - 1 : pos + 1]
        return block, ["".join(TRANSITION[b] for b in block)]
    if kind == "complex":
        block = genome[pos - 1 : pos + 2]
        return block, [TRANSITION[block[0]] + TRANSITION[block[1]] + bases(1) + TRANSITION[block[2]] + "A"]
    if kind == "multi_snp":
        return ref, [TRANSITION[ref], str(rng.choice(others))]
    if kind == "multi_mixed":
        block = genome[pos - 1 : pos + 1]
        return block, [TRANSITION[ref] + block[1], ref]
    if kind == "padded":  # deliberately not parsimonious, to exercise normalisation
        block = genome[pos - 1 : pos + 2]
        return block, [TRANSITION[ref] + block[1:]]
    return ref, ["<DEL>"]


def main(out: Path) -> None:
    genome = {name: bases(size) for name, size in CONTIGS.items()}
    gff = ["##gff-version 3", f"#!genome-build {ASSEMBLY}", "# SYNTHETIC gene models: not a real organism"]
    exonic: dict[str, list[int]] = {name: [] for name in CONTIGS}
    number = 0
    for chrom, count in (("synth1", 9), ("synth2", 6), ("synthX", 2)):
        gff.append(f"##sequence-region {chrom} 1 {CONTIGS[chrom]}")
        slot = CONTIGS[chrom] // count
        for i in range(count):
            number += 1
            text, exons, cds = build_gene(int(rng.integers(220, 420)), int(rng.integers(3, 6)))
            strand = "+" if i % 2 == 0 else "-"
            offset = i * slot + 1200
            placed = text if strand == "+" else revcomp(text)
            genome[chrom] = genome[chrom][:offset] + placed + genome[chrom][offset + len(text) :]
            gff += gff_gene(chrom, offset, strand, number, len(text), exons, cds)
            for a, b in exons:
                lo, hi = (offset + a, offset + b) if strand == "+" else (offset + len(text) - b, offset + len(text) - a)
                exonic[chrom] += range(lo + 1, hi + 1)
            if number in (2, 11):  # overlapping non-coding gene on the opposite strand
                number += 1
                start, end = offset + len(text) // 2, offset + len(text) + 900
                other = "-" if strand == "+" else "+"
                gene, tx = f"SYNG{number:05d}", f"SYNT{number:05d}.1"
                gff.append(f"{chrom}\tsynthetic\tncRNA_gene\t{start}\t{end}\t.\t{other}\t.\t"
                           f"ID=gene:{gene};Name=SYN{number}-AS;biotype=lncRNA;gene_id={gene}")  # fmt: skip
                gff.append(f"{chrom}\tsynthetic\tlnc_RNA\t{start}\t{end}\t.\t{other}\t.\t"
                           f"ID=transcript:{tx};Parent=gene:{gene};biotype=lncRNA;transcript_id={tx}")  # fmt: skip
                gff.append(f"{chrom}\tsynthetic\texon\t{start}\t{end}\t.\t{other}\t.\tParent=transcript:{tx}")

    samples = [f"SYN_A{i:02d}" for i in range(1, 13)] + [f"SYN_B{i:02d}" for i in range(1, 13)]
    population = np.array([0] * 12 + [1] * 12)
    male = np.array([i % 2 == 1 for i in range(24)])
    kinds = ["snp", "ins", "del", "mnp", "complex", "multi_snp", "multi_mixed", "padded", "sv"]
    weights = [0.76, 0.055, 0.075, 0.015, 0.01, 0.03, 0.025, 0.02, 0.01]
    rows = []
    for chrom, count in (("synth1", 330), ("synth2", 210), ("synthX", 70), ("synthMT", 14)):
        pool = np.concatenate([rng.choice(exonic[chrom], count) if exonic[chrom] else np.array([], int),
                               rng.integers(50, CONTIGS[chrom] - 100, count * 2)])  # fmt: skip
        picked: list[int] = []
        for value in rng.permutation(pool):
            pos = int(value)
            if len(picked) < count and 50 < pos < CONTIGS[chrom] - 100 and all(abs(pos - p) > 30 for p in picked):
                picked.append(pos)
        for pos in sorted(picked):
            kind = str(rng.choice(kinds, p=weights))
            ref, alts = make_alleles(genome[chrom], pos, kind)
            if len({ref, *alts}) < len(alts) + 1:
                kind, (ref, alts) = "snp", make_alleles(genome[chrom], pos, "snp")
            rows.append(simulate_site(chrom, pos, ref, alts, population, male))
    write_outputs(out, genome, gff, samples, population, male, rows)


def simulate_site(chrom: str, pos: int, ref: str, alts: list[str], population: np.ndarray, male: np.ndarray) -> str:
    """Draw genotypes and quality fields and format one VCF line."""
    n = len(population)
    scale = (1 - SIMULATED_FST) / SIMULATED_FST
    while True:
        p = float(np.clip(rng.beta(0.5, 1.6), 0.02, 0.95))
        shares = rng.dirichlet(np.ones(len(alts)) * 3)
        base = np.array([1 - p, *(p * shares)])
        freqs = [rng.dirichlet(base * scale) for _ in range(2)]
        ploidy = np.array([1 if chrom == "synthMT" or (chrom == "synthX" and m) else 2 for m in male])
        calls = [
            sorted(int(a) for a in rng.choice(len(base), size=ploidy[i], p=freqs[population[i]])) for i in range(n)
        ]
        if any(a for c in calls for a in c):
            break
    poor = rng.random() < 0.09
    symbolic = alts[0].startswith("<")
    phased = rng.random() < 0.15
    columns, counts, total_depth = [], [0] * (len(alts) + 1), 0
    for i, call in enumerate(calls):
        depth = int(rng.poisson(11 if poor else 32 * ploidy[i] / 2))
        rate = 0.22 if i == 7 else 0.15 if poor else 0.015
        if rng.random() < rate or depth == 0:
            text = "." if ploidy[i] == 1 else "./."
            columns.append(text if symbolic else f"{text}:{','.join(['0'] * (len(alts) + 1))}:0:.")
            continue
        if len(call) == 2 and rng.random() < 0.002:
            text = f"./{call[1]}"
            counts[call[1]] += 1
        else:
            text = ("|" if phased else "/").join(map(str, call))
            for allele in call:
                counts[allele] += 1
        weights = np.full(len(alts) + 1, 0.004)
        for allele in call:
            weights[allele] += 1.0 if len(call) == 1 or call[0] == call[1] else (0.32 if poor and allele else 0.5)
        reads = rng.multinomial(depth, weights / weights.sum())
        gq = int(np.clip(rng.normal(22 if poor else 70, 12), 3, 99))
        total_depth += depth
        columns.append(text if symbolic else f"{text}:{','.join(map(str, reads))}:{depth}:{gq}")
    an = sum(counts)
    qual = float(rng.uniform(8, 32)) if poor else float(rng.gamma(9, 70) + 40)
    info = [f"AC={','.join(map(str, counts[1:]))}", f"AN={an}"]
    info.append("AF=" + ",".join(f"{c / an:.4f}" for c in counts[1:]))
    if symbolic:
        length = int(rng.integers(300, 1500))
        info += [
            "SVTYPE=DEL",
            f"END={min(pos + length, CONTIGS[chrom])}",
            f"SVLEN=-{min(length, CONTIGS[chrom] - pos)}",
        ]
    else:
        info.append(f"DP={total_depth}")
    head = [chrom, str(pos), ".", ref, ",".join(alts), f"{qual:.1f}", "LowQual" if poor else "PASS", ";".join(info)]
    return "\t".join([*head, "GT" if symbolic else "GT:AD:DP:GQ", *columns])


def write_outputs(out: Path, genome: dict[str, str], gff: list[str], samples: list[str],
                  population: np.ndarray, male: np.ndarray, rows: list[str]) -> None:  # fmt: skip
    from variantscope.utils import write_vcf_text

    for name in ("example_vcf", "example_metadata", "example_reference"):
        (out / name).mkdir(parents=True, exist_ok=True)
    fasta = []
    for name, sequence in genome.items():
        fasta.append(f">{name} SYNTHETIC sequence, assembly {ASSEMBLY}")
        fasta += [sequence[i : i + 60] for i in range(0, len(sequence), 60)]
    (out / "example_reference" / "synthetic_reference.fasta").write_text("\n".join(fasta) + "\n")
    (out / "example_reference" / "synthetic_genes.gff3").write_text("\n".join(gff) + "\n")
    header = [
        "##fileformat=VCFv4.2",
        "##source=VariantScope_synthetic_example_data (simulated; not real individuals)",
        "##reference=synthetic_reference.fasta",
        *[f"##contig=<ID={n},length={s},assembly={ASSEMBLY}>" for n, s in CONTIGS.items()],
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Simulated low-quality site">',
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="ALT allele count">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Called allele number">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele frequency">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length difference between REF and ALT">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##ALT=<ID=DEL,Description="Deletion">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples]),
    ]
    write_vcf_text(out / "example_vcf" / "synthetic_cohort.vcf.gz", header + rows)
    meta = ["sample\tpopulation\tsex\tdescription"]
    for i, name in enumerate(samples):
        meta.append(
            f"{name}\t{'POP_A' if population[i] == 0 else 'POP_B'}\t{'male' if male[i] else 'female'}\tsimulated"
        )
    (out / "example_metadata" / "samples.tsv").write_text("\n".join(meta) + "\n")
    broken = [h if not h.startswith("#CHROM") else "\t".join(h.split("\t")[:11]) for h in header]
    good = ["\t".join(r.split("\t")[:11]) for r in rows[:4]]
    f = good[1].split("\t")
    broken += [
        good[0],
        "\t".join([f[0], "12x", *f[2:]]),
        "\t".join([*f[:4], "Q", *f[5:]]),
        "\t".join(f[:7]),
        "\t".join([*f[:9], "0/7:1,1:2:30", f[10]]),
        good[2],
    ]
    write_vcf_text(out / "example_vcf" / "malformed_example.vcf", broken)
    print(f"{len(rows)} synthetic variants, {len(samples)} synthetic samples written to {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "data")
