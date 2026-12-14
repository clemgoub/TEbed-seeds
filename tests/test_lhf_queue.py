"""Tests for the LHF strength cut and the queue head."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lhfseeds import domains as dom                       # noqa: E402

A = "A - autonomous (core domain + class size)"


def _hits(rows):
    return pd.DataFrame(rows, columns=["seq", "profile", "hmm_cov", "score", "pid"])


def test_accessory_domain_alone_is_not_catalytic():
    s = dom.summarise_domains(_hits([
        ("pao", "Integrase_H2C2", 0.9, 45.5, 30.0),
        ("gypsy", "Integrase_H2C2", 0.9, 60.0, 30.0),
        ("gypsy", "rve", 0.9, 115.7, 26.3),
    ])).set_index("seq")
    assert not s.loc["pao", "catalytic"]
    assert s.loc["gypsy", "catalytic"]
    assert s.loc["gypsy", "best_core_score"] == 115.7
    assert s.loc["gypsy", "best_core_pid"] == 26.3


def test_low_coverage_hit_does_not_set_the_best_score():
    s = dom.summarise_domains(_hits([
        ("x", "rve", 0.3, 200.0, 40.0),
        ("x", "RVT_1", 0.9, 88.6, 17.9),
    ])).set_index("seq")
    assert s.loc["x", "best_core_score"] == 88.6


def _models(rows):
    return pd.DataFrame(rows, columns=[
        "sid", "mode", "order", "tier", "catalytic", "best_core_score",
        "aln_rows", "median_depth", "n_core", "n_full", "bp"])


def test_lhf_pass_applies_every_condition():
    d = _models([
        ("ok", "gap_aware", "LTR", A, True, 50.0, 10, 5, 3, 9, 5000),
        ("weak", "gap_aware", "LTR", A, True, 49.9, 10, 5, 3, 9, 5000),
        ("accessory", "gap_aware", "LTR", A, False, 90.0, 10, 5, 3, 9, 5000),
        ("thin", "gap_aware", "LTR", A, True, 90.0, 9, 5, 3, 9, 5000),
        ("shallow", "gap_aware", "LTR", A, True, 90.0, 10, 4, 3, 9, 5000),
        ("tierB", "gap_aware", "LTR", "B - core domain, short for class",
         True, 90.0, 10, 5, 3, 9, 5000),
        ("nohit", "gap_aware", "LTR", A, None, float("nan"), 10, 5, 0, 9, 5000),
    ])
    assert d[dom.lhf_pass(d)].sid.tolist() == ["ok"]


def test_queue_takes_one_mode_and_caps_an_order_in_the_head():
    rows = [(f"ltr{i}", "gap_aware", "LTR", A, True, 100.0, 20, 9, 6, 50 - i, 7000)
            for i in range(8)]
    rows += [("line", "gap_aware", "LINE", A, True, 90.0, 20, 9, 2, 5, 4000),
             ("tir", "gap_aware", "TIR", A, True, 90.0, 20, 9, 1, 300, 1500),
             ("other_mode", "merge_always", "LINE", A, True, 90.0, 20, 9, 9, 99, 4000)]
    d = _models(rows)
    d["lhf_pass"] = dom.lhf_pass(d)
    q = dom.lhf_queue(d)
    assert "other_mode" not in set(q.sid)
    assert q.sid.tolist()[:8] == [f"ltr{i}" for i in range(8)]
    head = dom.queue_head(q, top=5, max_order_frac=0.6)
    assert head.sid.tolist() == ["ltr0", "ltr1", "ltr2", "line", "tir"]
    assert head.queue_rank.tolist() == [1, 2, 3, 4, 5]
    assert head.rank_uncapped.tolist() == [1, 2, 3, 9, 10]
    # with fewer other-order rows than free slots, the capped order refills
    assert len(dom.queue_head(q, top=8, max_order_frac=0.5)) == 8


def test_bath_is_called_with_a_fixed_search_space(monkeypatch, tmp_path):
    seen = {}

    class Done:
        returncode, stderr = 0, ""

    def fake_run(cmd, **kwargs):
        seen["cmd"] = cmd
        return Done()

    monkeypatch.setattr(dom.subprocess, "run", fake_run)
    dom.run_bath(tmp_path / "x.fa", tmp_path / "x.tbl", "bathsearch", "p.bhmm")
    cmd = seen["cmd"]
    assert cmd[cmd.index("-Z") + 1] == str(dom.SEARCH_SPACE_MB)
