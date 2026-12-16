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


def test_cascade_takes_the_first_test_that_decides():
    none = dict(strand="", basis="no domain hit", plus_share=float("nan"))
    tail = dict(strand="-", basis="T tail at the 5' end of 80% of 10 rows")
    known = dict(strand="+", family="L2-1_DR", score=900.0)
    assert orient.cascade(dict(strand="+", basis="all domains", plus_share=1.0),
                          tail, known)["step"] == "domains"
    c = orient.cascade(none, tail, known)
    assert (c["strand"], c["step"]) == ("-", "tail")
    c = orient.cascade(none, dict(strand="", basis="x"), known)
    assert (c["strand"], c["step"]) == ("+", "known TE") and "L2-1_DR" in c["basis"]
    c = orient.cascade(none, dict(strand="", basis="x"), dict(strand="", family="", score=0))
    assert c["strand"] == "" and c["basis"] == "no domain hit; no tail; no known-TE hit"
    assert "known TE not tested" in orient.cascade(none, None, None)["basis"]


def test_decide_tail_needs_rows_share_and_a_clear_majority():
    ev = dict(rows_3p=10, a_tail_share=0.6, rows_5p=10, t_tail_share=0.1)
    assert orient.decide_tail(ev)["strand"] == "+"
    assert orient.decide_tail(dict(ev, rows_3p=4))["strand"] == ""            # too few rows
    assert orient.decide_tail(dict(ev, a_tail_share=0.2))["strand"] == ""     # too rare
    assert orient.decide_tail(dict(ev, t_tail_share=0.4))["strand"] == ""     # both ends
    assert orient.decide_tail(dict(rows_3p=10, a_tail_share=0.0, rows_5p=8,
                                   t_tail_share=0.5))["strand"] == "-"


def test_row_span_reads_a_smitten_identifier():
    assert orient.row_span("GCA_1.1:OX637595.1:101-250_-") == ("OX637595.1", 100, 250, "-")


def test_same_strand_compares_k_mers():
    import random
    r = random.Random(5)
    a = "".join(r.choice("ACGT") for _ in range(400))
    from lhfseeds.fasta import revcomp
    assert orient._same_strand(a, a[20:380]) is True
    assert orient._same_strand(a, revcomp(a[20:380])) is False
    assert orient._same_strand(a, "ACGT") is None


def test_mirror_bed_swaps_strand_and_mirrors_consensus_coordinates():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    import orient_sources as osrc
    rows = pd.DataFrame([
        ["c", "10", "60", "famA", "0", "+", "0", "1", "0", "0", "0", "LTR", "1", "50", "950", "1"],
        ["c", "70", "90", "famA", "0", "-", "0", "1", "0", "0", "0", "LTR", "981", "1000", "0", "2"],
        ["c", "5", "9", "famB", "0", "+", "0", "1", "0", "0", "0", "LTR", "1", "50", "950", "3"],
        ["c", "5", "9", "famA", "0", "+", "0", "1", "NA", "NA", "NA", "LTR", "NA", "NA", "NA", "4"],
    ], columns=osrc.BED_COLS)
    out = osrc.mirror_bed(rows, {"famA"})
    a = out.iloc[0]
    assert (a.strand, a.repeat_start, a.repeat_end, a.repeat_left) == ("-", "951", "1000", "0")
    b = out.iloc[1]
    assert (b.strand, b.repeat_start, b.repeat_end, b.repeat_left) == ("+", "1", "20", "980")
    assert out.iloc[2].tolist() == rows.iloc[2].tolist()                 # other family untouched
    d = out.iloc[3]
    assert (d.strand, d.repeat_start, d.repeat_end) == ("-", "NA", "NA")  # no coordinates
    assert osrc.mirror_bed(out, {"famA"}).values.tolist() == rows.values.tolist()
