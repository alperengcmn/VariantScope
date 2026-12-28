from __future__ import annotations

from pathlib import Path

import pytest

from tests.conftest import EXAMPLE_CONFIG
from variantscope.config import Config, config_from_dict, load_config
from variantscope.exceptions import ConfigError


def test_packaged_defaults_match_the_code() -> None:
    assert load_config() == Config()
    root = Path(__file__).resolve().parents[1]
    assert (root / "config/default.yaml").read_bytes() == (root / "variantscope/default.yaml").read_bytes()
    assert load_config(EXAMPLE_CONFIG).filtering.min_qual == 30


@pytest.mark.parametrize(
    ("data", "message"),
    [
        ({"filters": {}}, "Unknown configuration section"),
        ({"filtering": {"min_quall": 3}}, "Unknown key"),
        ({"filtering": 3}, "must be a mapping"),
        ({"filtering": {"min_qual": "high"}}, "invalid value"),
        ({"filtering": {"min_qual": True}}, "invalid value"),
        ({"filtering": {"min_qual": -1}}, "negative"),
        ({"filtering": {"max_missing": 5}}, "not a fraction"),
        ({"filtering": {"missing_qual": "drop"}}, "not one of"),
        ({"filtering": {"include_types": ["snp"]}}, "Unknown variant type"),
        ({"filtering": {"min_maf": 0.7, "multiallelic_maf": "skip"}}, "cannot exceed 0.5"),
        ({"annotation": {"vep_args": [1]}}, "invalid value"),
        ({"report": {"figure_dpi": 1.5}}, "invalid value"),
        ({"threads": 0}, "threads"),
        ({"threads": "2"}, "threads"),
    ],
)
def test_invalid_configuration(data: dict[str, object], message: str) -> None:
    with pytest.raises(ConfigError, match=message):
        config_from_dict(data)


def test_files(tmp_path: Path) -> None:
    path = tmp_path / "c.yaml"
    path.write_text("filtering:\n  min_qual: 5\nreport:\n")
    assert load_config(path).filtering.min_qual == 5
    for text in ("a: [", "- 1\n"):
        path.write_text(text)
        with pytest.raises(ConfigError):
            load_config(path)
    with pytest.raises(ConfigError, match="not found"):
        load_config(tmp_path / "none.yaml")


def test_overrides() -> None:
    config = Config().with_overrides("filtering", min_qual=3.0, min_gq=None)
    assert config.filtering.min_qual == 3
    assert Config().with_overrides("filtering", min_qual=None) == Config()
    with pytest.raises(ConfigError):
        Config().with_overrides("filtering", max_missing=2.0)
