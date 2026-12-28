from __future__ import annotations

from pathlib import Path

import pytest

from variantscope.classification import classify_record
from variantscope.genotypes import sample_statistics, summarize_genotypes
from variantscope.models import GenotypeClass, parse_genotype
from variantscope.parser import read_vcf


def test_site_summary() -> None:
    calls = [parse_genotype(t) for t in ["0/0", "0|1", "1/2", "1/1", "0", "1", "./.", "./1", "0/0/1"]]
    summary = summarize_genotypes(calls)
    assert summary.counts == {
        GenotypeClass.HOM_REF: 1, GenotypeClass.HET: 3, GenotypeClass.HOM_ALT: 1, GenotypeClass.HAPLOID_REF: 1,
        GenotypeClass.HAPLOID_ALT: 1, GenotypeClass.PARTIAL: 1, GenotypeClass.MISSING: 1,
    }  # fmt: skip
    assert summary.called == 7
    assert summary.missing_rate == pytest.approx(2 / 9)
    assert summary.observed_heterozygosity == pytest.approx(3 / 5)  # haploid calls are not in the denominator
    assert summary.het_alt_alt == 1
    assert summary.phased == 1
    assert summary.ploidies == {1: 2, 2: 4, 3: 1}
    assert sum(f or 0 for f in summary.frequencies().values()) == pytest.approx(1)


def test_all_missing_and_empty() -> None:
    summary = summarize_genotypes([parse_genotype("./.")] * 3)
    assert summary.missing_rate == 1
    assert summary.observed_heterozygosity is None
    assert set(summary.frequencies().values()) == {None}
    assert summarize_genotypes([]).missing_rate is None


def test_sample_statistics_by_hand(truth: Path) -> None:
    data = read_vcf(truth)
    classes = [classify_record(r) for r in data.records]
    table = sample_statistics(data.records, classes, [r.genotypes for r in data.records], data.samples).set_index(
        "sample"
    )
    # S1: 0/0 0|1 0/1 0/0 0/1 0/0 0/1(SV) ./.
    s1 = table.loc["S1"]
    assert (s1["n_genotypes"], s1["n_called"], s1["n_het"], s1["n_hom_ref"], s1["n_missing"]) == (8, 7, 4, 3, 1)
    assert s1["heterozygosity"] == pytest.approx(4 / 7)
    assert (s1["n_snp"], s1["n_insertion"], s1["n_structural"], s1["n_variant_sites"]) == (2, 1, 1, 4)
    assert (s1["transitions"], s1["transversions"], s1["ts_tv_ratio"]) == (1, 1, 1.0)
    assert s1["n_phased"] == 1
    assert s1["n_singletons"] == 1  # the symbolic deletion
    # S2: 0/1 ./. 0/1 0/0 1/2 0/0 0/0 ./. -> both ALT alleles at the multiallelic site
    s2 = table.loc["S2"]
    assert (s2["n_snp"], s2["n_variant_sites"], s2["n_multiallelic_variant_sites"], s2["n_alt_alleles"]) == (3, 3, 1, 4)
    assert s2["missing_rate"] == pytest.approx(2 / 8)
    # S4: 0/0 1|1 ./1 0/0 0/0 1(haploid) 0/0 ./.
    s4 = table.loc["S4"]
    assert (s4["n_partial_missing"], s4["n_haploid_alt"], s4["n_hom_alt"], s4["n_mnp"]) == (1, 1, 1, 1)
    assert s4["heterozygosity"] == 0
    assert s4["ploidies"] == "1,2"
    assert s4["n_called_alleles"] == 2 + 2 + 1 + 2 + 2 + 1 + 2
    assert s4["mean_depth"] == pytest.approx((20 + 30 + 3 + 20 + 20 + 20) / 6)
