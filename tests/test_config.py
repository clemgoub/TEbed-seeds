"""Tests for the exclude_tools config key."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lhfseeds.config import drop_excluded                 # noqa: E402

TOOLS = ["rm2", "edta", "pantera", "fastltr", "repet"]


@pytest.mark.parametrize("cfg", [{}, {"exclude_tools": []},
                                 {"exclude_tools": None}])
def test_nothing_excluded_by_default(cfg):
    assert drop_excluded(TOOLS, cfg) == TOOLS


def test_excluded_tool_is_dropped_and_order_kept():
    assert drop_excluded(TOOLS, {"exclude_tools": ["repet"]}) == \
        ["rm2", "edta", "pantera", "fastltr"]
    assert drop_excluded(TOOLS, {"exclude_tools": "edta"}) == \
        ["rm2", "pantera", "fastltr", "repet"]


def test_unknown_tool_id_is_an_error():
    with pytest.raises(ValueError, match="repett"):
        drop_excluded(TOOLS, {"exclude_tools": ["repett"]})


def test_norepet_config_differs_from_default_only_where_intended():
    import yaml
    root = Path(__file__).resolve().parents[1] / "config"
    base = yaml.safe_load(open(root / "pipeline.yaml"))
    alt = yaml.safe_load(open(root / "pipeline.norepet.yaml"))
    diff = {k for k in base.keys() | alt.keys() if base.get(k) != alt.get(k)}
    assert diff == {"exclude_tools", "work_dir"}
    assert alt["exclude_tools"] == ["repet"]
