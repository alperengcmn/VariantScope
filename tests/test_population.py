from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import COHORT, SAMPLES, record
from variantscope.config import PopulationConfig
from variantscope.exceptions import InputFileError
from variantscope.models import parse_genotype
from variantscope.parser import read_vcf
from variantscope.population import (
    compare_populations,
    diploid_heterozygosity,
    pairwise_samples,
    population_groups,
    read_metadata,
)
from variantscope.statistics import hudson_fst_components, hwe_exact

LOOSE = PopulationConfig(min_samples_per_population=2, min_fst_sites=1, hwe_min_samples=2)


def calls(text: str):  # type: ignore[no-untyped-def]
    return [parse_genotype(t) for t in text.split()]


def test_heterozygosity_and_hwe() -> None:
    row = record("1 1 . A G . . .")
    stats = diploid_heterozygosity(row, calls("0/0 0/1 0/1 1/1 ./."), LOOSE)
    assert (stats.n_diploid, stats.observed) == (4, 0.5)
    assert stats.expected == pytest.approx(0.5 * 8 / 7)
    assert stats.hwe_p == hwe_exact(1, 2, 1)


@pytest.mark.parametrize(
    ("row", "genotypes"),
    [
        ("1 1 . A G,T . . .", "0/1 0/2 0/0"),  # multiallelic
        ("1 1 . A * . . .", "0/1 0/1 0/0"),
        ("X 1 . A G . . .", "0/1 0/1 0/0"),  # non-autosomal
        ("1 1 . A G . . .", "0/1 0/1 1"),  # mixed ploidy
        ("1 1 . A G . . .", "0/0 0/0 0/0"),  # monomorphic
        ("1 1 . A G . . .", "0/1"),  # too few
        ("1 1 . A G . . .", "1 0"),  # no diploids
    ],
)
def test_hwe_is_restricted_to_suitable_loci(row: str, genotypes: str) -> None:
    assert diploid_heterozygosity(record(row), calls(genotypes), LOOSE).hwe_p is None


def test_pairwise_by_hand() -> None:
    sites = [calls("0/0 0/1"), calls("0/1 1|0"), calls("0/0 1/1"), calls("1/2 0/2"), calls("./. 0/0"), calls("1 0"), []]
    table, notes = pairwise_samples(sites, ["a", "b"], LOOSE)
    row = table.iloc[0]
    assert notes == []
    assert (row["n_sites"], row["n_identical"], row["concordance"]) == (4, 1, 0.25)
    assert row["ibs"] == pytest.approx((0.5 + 1 + 0 + 0.5) / 4)


def test_pairwise_limits() -> None:
    assert "at least two" in pairwise_samples([], ["a"], LOOSE)[1][0]
    assert "exceed" in pairwise_samples([], ["a", "b"], PopulationConfig(max_pairwise_samples=1))[1][0]
    assert pairwise_samples([calls("1 0")], ["a", "b"], LOOSE)[0].loc[0, "ibs"] is None


def test_comparison_by_hand() -> None:
    records = [
        record("1 1 . A G . . ."),
        record("1 2 . A G,T . . ."),
        record("X 3 . A G . . ."),
        record("1 4 . A G . . ."),
    ]
    genotypes = [calls("0/0 0/1 1/1 1/1"), calls("0/1 0/2 0/0 0/0"), calls("0/1 0/1 0/0 0/0"), calls("0/0 0/0 0/0 0/0")]
    result = compare_populations(records, genotypes, {"A": [0, 1], "B": [2, 3]}, LOOSE)
    assert len(result.site_comparisons) == 1  # multiallelic, X and monomorphic sites are excluded
    row = result.site_comparisons.iloc[0]
    assert (row["af_1"], row["af_2"], row["delta_af"]) == (0.25, 1.0, -0.75)
    num, den = hudson_fst_components(1, 4, 4, 4) or (0, 0)
    assert result.fst.loc[0, "fst_hudson"] == pytest.approx(num / den)
    summary = result.summary.set_index("population")
    assert summary.loc["A", "private_alt_alleles"] == 3
    assert summary.loc["A", "segregating_sites"] == 3
    assert summary.loc["B", "missing_rate"] == 0
    assert any("2 multiallelic or non-autosomal" in n for n in result.notes)


def test_small_populations_are_not_compared() -> None:
    result = compare_populations([record("1 1 . A G . . .")], [calls("0/0 0/1 1/1")], {"A": [0, 1], "B": [2]}, LOOSE)
    assert result.fst.empty
    assert len(result.summary) == 2
    assert any("fewer than 2 samples" in n for n in result.notes)
    strict = PopulationConfig(min_samples_per_population=1, min_fst_sites=5)
    result = compare_populations([record("1 1 . A G . . .")], [calls("0/0 0/1 1/1")], {"A": [0, 1], "B": [2]}, strict)
    assert result.fst.loc[0, "fst_hudson"] is None
    assert any("not reported" in n for n in result.notes)


def test_recovers_simulated_fst() -> None:
    """The example data were simulated with FST = 0.10 (Balding-Nichols)."""
    data = read_vcf(COHORT)
    config = PopulationConfig(non_autosomal_contigs=["synthX", "synthMT"])
    metadata, notes = read_metadata(SAMPLES, data.samples, config)
    groups = population_groups(metadata, data.samples, config)
    assert notes == []
    assert {k: len(v) for k, v in groups.items()} == {"POP_A": 12, "POP_B": 12}
    result = compare_populations(data.records, [r.genotypes for r in data.records], groups, config)
    assert result.fst.loc[0, "fst_hudson"] == pytest.approx(0.10, abs=0.03)


def test_metadata_errors_and_notes(tmp_path: Path) -> None:
    config = PopulationConfig()
    path = tmp_path / "m.csv"
    path.write_text("sample,population\nb,X\na,\nz,Y\n")
    frame, notes = read_metadata(path, ["a", "b", "c"], config)
    assert frame["sample"].tolist() == ["a", "b"]
    assert len(notes) == 2
    assert population_groups(frame, ["a", "b", "c"], config) == {"X": [1]}
    assert population_groups(frame.drop(columns="population"), ["a", "b"], config) == {}
    for text, message in {
        "id\na\n": "no 'sample' column",
        "sample\na\na\n": "more than once",
        "sample\nq\n": "No sample",
        "": "Cannot read",
    }.items():
        path.write_text(text)
        with pytest.raises(InputFileError, match=message):
            read_metadata(path, ["a"], config)
    with pytest.raises(InputFileError, match="not found"):
        read_metadata(tmp_path / "none.tsv", ["a"], config)
