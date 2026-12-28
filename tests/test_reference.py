from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pytest

from tests.conftest import REFERENCE, record
from variantscope.exceptions import InputFileError, ReferenceMismatchError
from variantscope.reference import ReferenceGenome


@pytest.mark.parametrize("mode", ["pysam", "biopython", "gzip"])
def test_backends_agree(fasta: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mode: str) -> None:
    path = fasta
    if mode == "biopython":
        monkeypatch.setitem(sys.modules, "pysam", None)
    elif mode == "gzip":
        path = tmp_path / "test.fa.gz"
        path.write_bytes(gzip.compress(fasta.read_bytes()))
    reference = ReferenceGenome(path)
    assert reference.lengths == {"1": 60}
    assert reference.sequence("1") == REFERENCE
    assert reference.fetch("1", 1, 4) == "GATC"
    assert reference.fetch("1", 58, 99) == REFERENCE[57:]
    assert "1" in reference
    with pytest.raises(ReferenceMismatchError):
        reference.fetch("2", 1, 1)


def test_ref_comparison(fasta: Path) -> None:
    reference = ReferenceGenome(fasta)
    assert reference.ref_matches(record("1 1 . gatc G . . .")) is True
    assert reference.ref_matches(record("1 1 . GNTC G . . .")) is True
    assert reference.ref_matches(record("1 1 . T G . . .")) is False
    assert reference.ref_matches(record("1 60 . AA A . . .")) is False
    assert reference.ref_matches(record("2 1 . T G . . .")) is None
    assert reference.ref_matches(record("1 0 . N G . . .")) is None


def test_errors(tmp_path: Path) -> None:
    with pytest.raises(InputFileError, match="not found"):
        ReferenceGenome(tmp_path / "no.fa")
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    with pytest.raises(InputFileError, match="no FASTA"):
        ReferenceGenome(empty)
