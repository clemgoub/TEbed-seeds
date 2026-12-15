"""Tests for the decisions table the curation page writes."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

import curation_server as cs                              # noqa: E402

QUEUE = pd.DataFrame(dict(queue_rank=[1, 2], cluster=[10, 20], sid=["a", "b"],
                          tp=["LTR/Gypsy", "LINE/L1"], bp=[7000, 5000]))


def table(tmp_path):
    return cs.read_decisions(tmp_path / "curation_decisions.tsv")


def test_decision_is_written_and_logged(tmp_path):
    cs.apply_decision(tmp_path, QUEUE, dict(sid="b", verdict="reject",
                                            notes="two\tlines\nhere", minutes_add=1.26))
    rows = table(tmp_path)
    assert [r["sid"] for r in rows] == ["a", "b"]            # whole queue, queue order
    b = rows[1]
    assert (b["verdict"], b["notes"], b["minutes"]) == ("reject", "two lines here", "1.3")
    log = (tmp_path / "curation_decisions.log.tsv").read_text().splitlines()
    assert log[0].split("\t") == ["time", "sid", "column", "old", "new"]
    assert len(log) == 3


def test_rows_entered_by_hand_are_kept_and_ranks_follow_the_queue(tmp_path):
    cs.write_decisions(tmp_path / "curation_decisions.tsv", [
        dict(dict.fromkeys(cs.DECISION_COLS, ""), queue_rank="9", sid="b", notes="by hand"),
        dict(dict.fromkeys(cs.DECISION_COLS, ""), queue_rank="3", sid="gone", verdict="accept")])
    cs.apply_decision(tmp_path, QUEUE, dict(sid="a", verdict="accept"))
    rows = {r["sid"]: r for r in table(tmp_path)}
    assert rows["b"]["notes"] == "by hand" and rows["b"]["queue_rank"] == "2"
    assert rows["gone"]["verdict"] == "accept"               # no longer queued, still kept
    assert [r["sid"] for r in table(tmp_path)] == ["a", "b", "gone"]


def test_minutes_add_up_and_verdict_can_be_cleared(tmp_path):
    cs.apply_decision(tmp_path, QUEUE, dict(sid="a", verdict="accept", minutes_add=0.5))
    cs.apply_decision(tmp_path, QUEUE, dict(sid="a", verdict="", minutes_add=0.7))
    a = table(tmp_path)[0]
    assert a["verdict"] == "" and a["minutes"] == "1.2"


def test_unknown_packet_and_bad_verdict_are_refused(tmp_path):
    with pytest.raises(ValueError):
        cs.apply_decision(tmp_path, QUEUE, dict(sid="zzz", verdict="accept"))
    with pytest.raises(ValueError):
        cs.apply_decision(tmp_path, QUEUE, dict(sid="a", verdict="maybe"))
    assert not (tmp_path / "curation_decisions.tsv").exists()
