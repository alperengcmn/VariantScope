"""Cross-checks of the numerical results against bcftools and cyvcf2 on the example cohort."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import COHORT
from variantscope.allele_frequency import allele_frequencies
from variantscope.classification import classify_record, summarize_classes
from variantscope.genotypes import sample_statistics, summarize_genotypes
from variantscope.models import GenotypeClass, VCFDataset
from variantscope.parser import read_vcf

pysam = pytest.importorskip("pysam")
cyvcf2 = pytest.importorskip("cyvcf2")


@pytest.fixture(scope="module")
def data() -> VCFDataset:
    return read_vcf(COHORT)


@pytest.fixture(scope="module")
def stats(tmp_path_factory: pytest.TempPathFactory) -> dict[str, list[list[str]]]:
    import pysam.bcftools

    text = pysam.bcftools.stats("-s", "-", str(COHORT))
    tables: dict[str, list[list[str]]] = {}
    for line in text.splitlines():
        if line and not line.startswith("#"):
            key, *rest = line.split("\t")
            tables.setdefault(key, []).append(rest)
    return tables


def test_counts_against_bcftools_stats(data: VCFDataset, stats: dict[str, list[list[str]]]) -> None:
    classes = [classify_record(r) for r in data.records]
    summary = summarize_classes(classes)
    numbers = {row[1].rstrip(":"): int(row[2]) for row in stats["SN"]}
    assert summary["n_sites"] == numbers["number of records"]
    assert summary["n_multiallelic_sites"] == numbers["number of multiallelic sites"]
    snp_only = sum(c.multiallelic and all(a.type == "SNP" for a in c.alleles) for c in classes)
    assert snp_only == numbers["number of multiallelic SNP sites"]
    with_snp = sum(any(a.type == "SNP" for a in c.alleles) for c in classes)
    assert with_snp == numbers["number of SNPs"]


def test_ts_tv_against_bcftools_stats(data: VCFDataset, stats: dict[str, list[list[str]]]) -> None:
    summary = summarize_classes(classify_record(r) for r in data.records)
    row = stats["TSTV"][0]
    assert (summary["transitions"], summary["transversions"]) == (int(row[1]), int(row[2]))
    assert summary["ts_tv_ratio"] == pytest.approx(float(row[3]), abs=0.005)


def test_allele_counts_against_bcftools(data: VCFDataset, tmp_path: Path) -> None:
    """``bcftools view --samples`` recomputes AC and AN; INFO in the source is removed first."""
    import pysam.bcftools

    bare, target = tmp_path / "bare.vcf", tmp_path / "view.vcf"
    pysam.bcftools.annotate("-x", "INFO/AC,INFO/AN,INFO/AF", "-o", str(bare), str(COHORT), catch_stdout=False)
    pysam.bcftools.view("-s", ",".join(data.samples), "-o", str(target), str(bare), catch_stdout=False)
    recomputed = read_vcf(target).records
    assert len(recomputed) == len(data.records)
    for ours, theirs in zip(data.records, recomputed, strict=True):
        freqs = allele_frequencies(ours.genotypes, len(ours.alts))
        assert str(freqs.an) == theirs.info["AN"]
        assert ",".join(map(str, (freqs.counts or ())[1:])) == theirs.info["AC"]


def test_genotypes_against_cyvcf2(data: VCFDataset) -> None:
    reader = cyvcf2.VCF(str(COHORT), gts012=True)
    checked = 0
    for ours, theirs in zip(data.records, reader, strict=True):
        assert (ours.chrom, ours.pos, ours.ref, list(ours.alts)) == (theirs.CHROM, theirs.POS, theirs.REF, theirs.ALT)
        summary = summarize_genotypes(ours.genotypes)
        # cyvcf2 folds haploid calls and partial genotypes into diploid classes: compare pure diploid sites.
        if set(summary.ploidies) == {2} and not summary.counts[GenotypeClass.PARTIAL]:
            checked += 1
            assert summary.counts[GenotypeClass.HOM_REF] == theirs.num_hom_ref
            assert summary.counts[GenotypeClass.HET] == theirs.num_het
            assert summary.counts[GenotypeClass.HOM_ALT] == theirs.num_hom_alt
            assert summary.counts[GenotypeClass.MISSING] == theirs.num_unknown
    assert checked > 400


def test_sample_counts_against_bcftools_stats(data: VCFDataset, stats: dict[str, list[list[str]]]) -> None:
    classes = [classify_record(r) for r in data.records]
    table = sample_statistics(data.records, classes, [r.genotypes for r in data.records], data.samples).set_index(
        "sample"
    )
    for row in stats["PSC"]:
        # PSC columns: id, sample, nRefHom, nNonRefHom, nHets, nTs, nTv, nIndels, depth, nSingletons, nHapRef, nHapAlt, nMissing
        name, i = row[1], data.samples.index(row[1])
        assert table.loc[name, "n_missing"] + table.loc[name, "n_partial_missing"] == int(row[12])
        assert table.loc[name, "n_haploid_ref"] == int(row[10])
        assert table.loc[name, "n_haploid_alt"] == int(row[11])
        assert table.loc[name, "n_hom_ref"] == int(row[2])
        # bcftools restricts these two columns to genotypes that carry a SNP allele.
        carrying_snp = [
            genotype.genotype_class
            for record, site in zip(data.records, classes, strict=True)
            if (genotype := record.genotypes[i]).is_fully_called
            and any(a and site.alleles[a - 1].type == "SNP" for a in genotype.called)
        ]
        assert carrying_snp.count(GenotypeClass.HOM_ALT) == int(row[3])
        assert carrying_snp.count(GenotypeClass.HET) == int(row[4])
