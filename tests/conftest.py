"""Shared fixtures: a small hand-computed VCF, reference and gene model."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pytest

from variantscope.models import VariantRecord
from variantscope.parser import parse_record

DATA = Path(__file__).resolve().parents[1] / "data"
COHORT = DATA / "example_vcf" / "synthetic_cohort.vcf.gz"
MALFORMED = DATA / "example_vcf" / "malformed_example.vcf"
FASTA = DATA / "example_reference" / "synthetic_reference.fasta"
GFF3 = DATA / "example_reference" / "synthetic_genes.gff3"
SAMPLES = DATA / "example_metadata" / "samples.tsv"
EXAMPLE_CONFIG = Path(__file__).resolve().parents[1] / "config" / "example.yaml"

HEADER = [
    "##fileformat=VCFv4.2",
    "##reference=test.fa",
    "##contig=<ID=1,length=60>",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=q10,Description="Quality below 10">',
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Count">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Number">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV, type">',
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="Flag">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">',
]

#        position      1        10        20        30        40        50        60
REFERENCE = "GATCACACACAGTTTTTTCGATCGATGCATGCCCAGGTACCTTAGGCATTACGGATCCAA"


def vcf_text(rows: list[str], samples: list[str], header: list[str] | None = None) -> str:
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    columns += ["FORMAT", *samples] if samples else []
    lines = [*(HEADER if header is None else header), "\t".join(columns), *("\t".join(r.split()) for r in rows)]
    return "\n".join(lines) + "\n"


MakeVCF = Callable[..., Path]


@pytest.fixture
def make_vcf(tmp_path: Path) -> MakeVCF:
    def build(
        rows: list[str], samples: list[str] | None = None, name: str = "in.vcf", header: list[str] | None = None
    ) -> Path:
        path = tmp_path / name
        path.write_text(vcf_text(rows, samples or [], header), encoding="utf-8")
        return path

    return build


def record(row: str) -> VariantRecord:
    """Parse a whitespace-separated VCF line."""
    fields = row.split()
    return parse_record("\t".join(fields), 1, max(len(fields) - 9, 0))


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    path = tmp_path / "test.fa"
    path.write_text(f">1 test\n{REFERENCE[:30]}\n{REFERENCE[30:]}\n", encoding="utf-8")
    return path


#: Four samples S1-S4. Expected values are worked out by hand in the tests.
TRUTH_ROWS = [
    "1 2  .   A   G     50  PASS AC=3;AN=8     GT:AD:DP:GQ 0/0:20,0:20:60 0/1:10,10:20:60 1/1:0,20:20:60 0/0:20,0:20:60",
    "1 5  rs1 A   T     40  PASS .             GT:AD:DP:GQ 0|1:12,8:20:60 ./.:.:.:.       0/0:9,0:9:15   1|1:0,30:30:99",
    "1 10 .   C   CA    .   .    .             GT:AD:DP:GQ 0/1:5,5:10:30  0/1:18,2:20:50  0/0:20,0:20:60 ./1:0,3:3:5",
    "1 12 .   GT  G     9   q10  .             GT:AD:DP:GQ 0/0:20,0:20:60 0/0:20,0:20:60  0/1:7,7:14:40  0/0:20,0:20:60",
    "1 20 .   G   A,T   60  PASS .             GT:AD:DP:GQ 0/1:9,9,0:18:50 1/2:0,8,12:20:60 0/2:9,0,9:18:50 0/0:20,0,0:20:60",
    "1 25 .   AT  GC    60  PASS .             GT:AD:DP:GQ 0/0:20,0:20:60 0/0:20,0:20:60  0/1:7,7:14:40  1:0,20:20:60",
    "1 30 .   T   <DEL> 60  PASS SVTYPE=DEL;END=40 GT      0/1            0/0             0/0            0/0",
    "1 45 .   G   C     60  PASS .             GT          ./.            ./.             ./.            ./.",
]


@pytest.fixture
def truth(make_vcf: MakeVCF) -> Path:
    return make_vcf(TRUTH_ROWS, ["S1", "S2", "S3", "S4"])
