from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import MakeVCF
from tests.test_annotation import CONFIG, GFF
from variantscope.annotation import Annotation, annotate_gff3, read_gff3
from variantscope.classification import classify_record
from variantscope.config import Config
from variantscope.gene_analysis import consequence_distribution, gene_table, sample_gene_counts
from variantscope.parser import read_vcf
from variantscope.pipeline import site_tables

ROWS = [
    "1 2  . A G    10 . . GT:DP 0/1:10 0/0:10",
    "1 8  . A G    20 . . GT:DP 0/1:10 0/1:10",
    "1 16 . A G,T  30 . . GT:DP 0/1:10 2/2:10",
    "1 35 . A AT   40 . . GT:DP 0/0:10 ./.:0",
    "1 47 . A G    50 . . GT:DP 1/1:10 0/0:10",
]


@pytest.fixture
def parts(tmp_path: Path, make_vcf: MakeVCF):  # type: ignore[no-untyped-def]
    gff = tmp_path / "g.gff3"
    gff.write_text(GFF)
    data = read_vcf(make_vcf(ROWS, ["a", "b"]))
    classes = [classify_record(r) for r in data.records]
    calls = [r.genotypes for r in data.records]
    sites, alleles = site_tables(data.records, classes, calls, Config())
    return annotate_gff3(data, read_gff3(gff), CONFIG).records, classes, calls, sites, alleles


def test_gene_table(parts) -> None:  # type: ignore[no-untyped-def]
    annotations, classes, _, sites, alleles = parts
    table, summary = gene_table(annotations, classes, sites, alleles)
    genes = table.set_index("gene_id")
    assert list(genes.index) == ["G1", "G2"]
    alpha = genes.loc["G1"]
    assert (alpha["n_sites"], alpha["n_alleles"], alpha["n_multiallelic_sites"]) == (3, 4, 1)
    assert alpha["n_shared_with_other_genes"] == 1
    assert alpha["site_types"] == "SNP: 2; insertion: 1"
    assert alpha["consequences"] == "Coding (effect not predicted): 3; 3' UTR: 1"
    assert alpha["mean_af"] == pytest.approx((0.25 + 0.5 + 0 + 0.5) / 4)
    assert alpha["max_af"] == 0.5
    assert alpha["mean_qual"] == pytest.approx(40)
    assert genes.loc["G2", "n_sites"] == 1
    assert summary == {
        "n_genes_with_variants": 2,
        "n_sites_in_genes": 3,
        "n_sites_in_multiple_genes": 1,
        "flanking_variants_counted": False,
    }


def test_flanking_option(parts) -> None:  # type: ignore[no-untyped-def]
    annotations, classes, calls, sites, alleles = parts
    table, _ = gene_table(annotations, classes, sites, alleles, include_flanking=True)
    assert table.set_index("gene_id").loc["G1", "n_sites"] == 4
    counts = sample_gene_counts(annotations, classes, calls, ["a", "b"], include_flanking=True).set_index("gene_id")
    assert counts.loc["G1"].tolist() == [3, 2]


def test_sample_counts(parts) -> None:  # type: ignore[no-untyped-def]
    annotations, classes, calls, _, _ = parts
    counts = sample_gene_counts(annotations, classes, calls, ["a", "b"]).set_index("gene_id")
    assert counts.loc["G1"].tolist() == [2, 1]
    assert counts.loc["G2"].tolist() == [1, 0]


def test_each_allele_is_counted_once(parts) -> None:  # type: ignore[no-untyped-def]
    annotations, classes, *_ = parts
    result = consequence_distribution(annotations, classes)
    assert sum(result["alleles_by_category"].values()) == 6
    assert result["alleles_by_category"]["Intergenic"] == 1
    assert consequence_distribution([], classes)["alleles_by_category"] == {"Not annotated": 6}


def test_annotation_without_allele_applies_to_all(parts) -> None:  # type: ignore[no-untyped-def]
    _, classes, calls, sites, alleles = parts
    item = Annotation(2, None, ("intron_variant",), "MODIFIER", "x", "G", None, None, None, None, None, "x")
    assert consequence_distribution([item], classes)["alleles_by_category"] == {"Not annotated": 4, "Intronic": 2}
    table, _ = gene_table([item], classes, sites, alleles)
    assert (table.loc[0, "n_alleles"], table.loc[0, "gene_name"]) == (2, "G")
    assert sample_gene_counts([item], classes, calls, ["a", "b"]).iloc[0].tolist() == ["G", 1, 1]


def test_no_genes(parts) -> None:  # type: ignore[no-untyped-def]
    _, classes, calls, sites, alleles = parts
    table, summary = gene_table([], classes, sites, alleles)
    assert table.empty
    assert summary["n_genes_with_variants"] == 0
    assert sample_gene_counts([], classes, calls, ["a"]).empty
