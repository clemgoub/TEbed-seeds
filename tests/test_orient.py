"""Tests for orienting a seed by its coding domains."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lhfseeds import orient                               # noqa: E402


def hits(rows):
    return pd.DataFrame(rows, columns=["seq", "profile", "score", "hmm_cov", "strand"])


def test_all_domains_on_one_strand_decide():
    d = orient.decide(hits([("x", "RVT_1", 100, 0.9, "-"), ("x", "rve", 60, 0.9, "-")]))
    assert d["strand"] == "-" and d["basis"] == "all domains"


def test_low_coverage_hits_are_ignored():
    d = orient.decide(hits([("x", "RVT_1", 300, 0.2, "-"), ("x", "rve", 60, 0.9, "+")]))
    assert d["strand"] == "+"
    assert orient.decide(hits([("x", "RVT_1", 300, 0.2, "-")]))["strand"] == ""


def test_tyrosine_recombinase_guides_when_strands_disagree():
    d = orient.decide(hits([("x", "RVT_1", 150, 0.9, "+"),
                            ("x", "Phage_integrase", 80, 0.9, "-")]))
    assert d["strand"] == "-" and "tyrosine recombinase" in d["basis"]


def test_best_catalytic_domain_guides_without_a_recombinase():
    d = orient.decide(hits([("x", "Integrase_H2C2", 200, 0.9, "+"),
                            ("x", "RVT_1", 90, 0.9, "-"), ("x", "rve", 70, 0.9, "+")]))
    assert d["strand"] == "-" and "RVT_1" in d["basis"]


STK = """# STOCKHOLM 1.0
#=GF ID   test
#=GC RF        ACG.TN
asm:chr1:1-5_+ ACG.TT
asm:chr2:7-9_- A....T
//
"""


def test_reverse_stockholm_flips_rows_ids_and_reference_line():
    out = orient.reverse_stockholm(STK)
    lines = out.splitlines()
    assert lines[1] == "#=GF ID   test"
    assert lines[2] == "#=GC RF        NA.CGT"
    assert lines[3] == "asm:chr1:1-5_- AA.CGT"
    assert lines[4] == "asm:chr2:7-9_+ A....T"
    assert orient.reverse_stockholm(out) == STK


def test_flip_id_needs_a_strand_suffix():
    with pytest.raises(ValueError):
        orient.flip_id("asm:chr1:1-5")
