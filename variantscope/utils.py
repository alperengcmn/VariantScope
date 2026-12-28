"""Small helpers with no scientific content."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from datetime import UTC, datetime
from pathlib import Path
from typing import IO, Any, cast

import numpy as np
import pandas as pd

from variantscope.exceptions import InputFileError


def is_gzipped(path: Path) -> bool:
    """Detect gzip/BGZF by magic number, not by extension."""
    with path.open("rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def is_bgzf(path: Path) -> bool:
    """Detect the BGZF extra subfield (``BC``) required for tabix indexing."""
    with path.open("rb") as handle:
        head = handle.read(18)
    return len(head) == 18 and head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"


def open_text(path: Path) -> IO[str]:
    """Open plain or gzip-compressed UTF-8 text for reading."""
    if not path.is_file():
        raise InputFileError(f"File not found: {path}")
    if is_gzipped(path):
        return cast(IO[str], gzip.open(path, "rt", encoding="utf-8", newline="\n"))
    return path.open("r", encoding="utf-8", newline="\n")


def write_vcf_text(path: Path, lines: list[str]) -> None:
    """Write VCF lines. ``.gz`` output is BGZF when pysam is present, else gzip."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "\n".join(lines) + "\n"
    if path.suffix != ".gz":
        path.write_text(text, encoding="utf-8", newline="\n")
        return
    try:
        import pysam
    except ImportError:
        path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))
        return
    with pysam.BGZFile(str(path), "wb", index=None) as handle:
        handle.write(text.encode("utf-8"))


def ensure_distinct(output: Path, *inputs: Path | None) -> None:
    """Refuse to overwrite an input file."""
    for source in inputs:
        if source is not None and output.resolve() == source.resolve():
            raise InputFileError(f"Refusing to overwrite input file {source}")


def sha256(path: Path) -> str:
    """Hex SHA-256 of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def timestamp() -> str:
    """Current UTC time, or ``SOURCE_DATE_EPOCH`` when set (reproducible builds)."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    moment = datetime.fromtimestamp(int(epoch), UTC) if epoch else datetime.now(UTC)
    return moment.strftime("%Y-%m-%dT%H:%M:%SZ")


def to_jsonable(value: Any) -> Any:
    """Convert numpy/pandas objects to JSON types. NaN and infinities become null."""
    if isinstance(value, dict):
        return {str(k): to_jsonable(v) for k, v in value.items()}
    if isinstance(value, pd.DataFrame):
        return [to_jsonable(row) for row in value.to_dict(orient="records")]
    if isinstance(value, (list, tuple)):
        return [to_jsonable(v) for v in value]
    if isinstance(value, (set, frozenset)):
        return [to_jsonable(v) for v in sorted(value)]
    if isinstance(value, np.ndarray):
        return to_jsonable(value.tolist())
    if isinstance(value, np.generic):
        return to_jsonable(value.item())
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, str):
        return str(value)
    if value is None or isinstance(value, (bool, int)):
        return value
    if value is pd.NA or value is pd.NaT:
        return None
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f"Cannot serialise {type(value).__name__} to JSON")


def write_text(path: Path, text: str) -> None:
    """Write UTF-8 text with Unix line endings, creating the folder if needed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def write_json(path: Path, data: Any) -> None:
    """Write strictly valid JSON (no NaN tokens)."""
    write_text(path, json.dumps(to_jsonable(data), indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def write_tsv(path: Path, frame: pd.DataFrame) -> None:
    """Write a table as TSV with ``NA`` for undefined values."""
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.6g", lineterminator="\n")


def ratio(numerator: float, denominator: float) -> float | None:
    """Division that returns ``None`` when the denominator is zero."""
    return numerator / denominator if denominator else None
