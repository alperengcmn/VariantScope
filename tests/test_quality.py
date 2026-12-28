from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tests.conftest import record
from variantscope.models import parse_genotype
from variantscope.parser import read_vcf
from variantscope.quality import allele_balance, robust_outliers, site_quality, summarize_quality


@pytest.mark.parametrize(
    ("gt", "ad", "expected"),
    [
        ("0/1", "12,8,0", (8, 20)),
        ("1/2", "1,8,12", (12, 20)),
        ("2|1", "1,8,12", (12, 20)),
        ("0/0", "20,0,0", None),
        ("0/1", None, None),
        ("0/1", "12,8", None),
        ("0/1", "12,.,1", None),
        ("0/1", "0,0,5", None),
        ("./1", "1,1,1", None),
        ("0/0/1", "9,9,9", None),
    ],
)
def test_allele_balance(gt: str, ad: str | None, expected: tuple[int, int] | None) -> None:
    assert allele_balance(parse_genotype(gt), ad, 3) == expected


def test_site_quality() -> None:
    row = record("1 1 . A G . . DP=99 GT:AD:DP:GQ 0/1:10,10:20:40 0/1:15,5:20:20 ./.:0,0:0:.")
    quality = site_quality(row, row.genotypes)
    assert (quality.site_depth, quality.mean_depth, quality.mean_gq) == (99, 20, 30)  # the missing call is excluded
    assert quality.het_allele_balance == pytest.approx(15 / 40)
    assert quality.allele_balance_p == pytest.approx(0.1538, abs=1e-3)
    bare = record("1 1 . A G . . DP=x")
    assert site_quality(bare, []).site_depth is None


def test_outliers() -> None:
    flags = robust_outliers([10, 11, 9, 10, 12, 100, None])
    assert flags == [False] * 5 + [True, False]
    assert robust_outliers([1, 2, 99]) == [False] * 3
    assert robust_outliers([5.0] * 6 + [9.0]) == [False] * 7


def test_summary(truth: Path) -> None:
    records = read_vcf(truth).records
    frame = pd.DataFrame({"qual": [r.qual for r in records]})
    summary = summarize_quality(records, frame)
    assert summary["n_missing_qual"] == 1
    assert summary["filter_column"] == {". (no filter applied)": 1, "PASS": 6, "q10": 1}
    assert summary["qual"]["n"] == 7  # type: ignore[index]
    assert summary["site_depth"]["mean"] is None  # type: ignore[index]
