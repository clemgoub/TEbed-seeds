"""Tests for the candidate selection rule."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

import select_candidates as sel                           # noqa: E402

LIB = pd.DataFrame(dict(tool=["fastltr", "pantera", "rm2"], name=["f1", "p1", "r1"],
                        library_ok=[True, False, True]))


def scores(rows):
    cols = ["sid", "tp", "candidate", "tool", "bp_vs_seed", "copies_aligned", "div_median",
            "longest_orf_aa", "ltr_len_5p", "direct_pair_len", "tir_len"]
    return pd.DataFrame(rows, columns=cols)


def test_structure_then_rank_sum_then_divergence():
    c = sel.annotate(scores([
        ("a", "LTR/Gypsy", "LHF seed", "lhf", 1.0, 20, 4.0, 900, 400, 400, 0),
        ("a", "LTR/Gypsy", "fastltr:f1", "fastltr", 1.0, 20, 1.5, 1400, 420, 420, 0),
        ("a", "LTR/Gypsy", "rm2:r1", "rm2", 0.9, 20, 1.0, 1450, 0, 0, 0),      # no LTR pair
    ]), LIB)
    ranked = sel.rank_packet(c)
    assert ranked.candidate.tolist() == ["fastltr:f1", "LHF seed"]


def test_library_mismatch_and_length_make_a_candidate_ineligible():
    c = sel.annotate(scores([
        ("a", "LINE/L1", "LHF seed", "lhf", 1.0, 20, 4.0, 900, 0, 0, 0),
        ("a", "LINE/L1", "pantera:p1", "pantera", 1.0, 20, 0.5, 1500, 0, 0, 0),  # wrong library entry
        ("a", "LINE/L1", "rm2:r1", "rm2", 0.4, 20, 0.5, 1500, 0, 0, 0),          # too short
        ("a", "LINE/L1", "fastltr:f1", "fastltr", 1.0, 0, None, 1500, 0, 0, 0),  # nothing aligns
    ]), LIB)
    assert c.eligible.tolist() == [True, False, False, False]
    assert sel.rank_packet(c).candidate.tolist() == ["LHF seed"]


def test_without_any_structure_all_eligible_candidates_are_ranked():
    c = sel.annotate(scores([
        ("a", "LTR/Gypsy", "LHF seed", "lhf", 1.0, 20, 4.0, 900, 0, 0, 0),
        ("a", "LTR/Gypsy", "rm2:r1", "rm2", 0.9, 20, 1.0, 1450, 0, 0, 0),
    ]), LIB)
    assert sel.rank_packet(c).candidate.tolist() == ["rm2:r1", "LHF seed"]
