"""Tests for the structural evidence rules."""
from __future__ import annotations

import random
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lhfseeds import structure as st                      # noqa: E402
from lhfseeds.fasta import revcomp                        # noqa: E402


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


ELEMENT = rnd(300, 1)


def test_exact_matches_reports_each_match_once_at_full_length():
    assert st.exact_matches("TTACGTACGG", "CCACGTACAA", 4) == [(3, 8, 3, 8)]


def test_tsd_outside_the_element_on_both_sides_scores_zero():
    tsd = "GATTACA"
    # the base after each copy differs, so the match cannot run past the TSD
    element = "C" + ELEMENT
    left, right = rnd(100, 2) + tsd, tsd + "T" + rnd(100, 3)
    c = st.tsd_for_copy(left, element, right)
    assert (c["tsd_len"], c["tsd_score"], c["tsd_pass"]) == (7, 0.0, True)
    assert c["tsd_5p"] == c["tsd_3p"] == tsd


def test_tsd_is_found_when_the_boundary_is_two_bases_off():
    tsd = "GATTACAG"
    left, right = rnd(100, 2) + tsd + "CC", tsd + "TT" + rnd(100, 3)
    c = st.tsd_for_copy(left, ELEMENT, right)
    assert c["tsd_len"] == 8 and c["tsd_pass"] and c["tsd_score"] == 1.0


def test_short_match_away_from_the_junction_fails():
    left = rnd(70, 4) + "ACGT" + rnd(10, 5)
    right = rnd(10, 6) + "ACGT" + rnd(70, 7)
    c = st.tsd_for_copy(left, ELEMENT, right)
    assert not c["tsd_pass"]


def test_family_tsd_passes_real_copies_and_few_swapped_ones():
    copies = []
    for i in range(20):
        tsd = rnd(6, 100 + i)
        copies.append((rnd(100, 200 + i) + tsd, ELEMENT, tsd + rnd(100, 300 + i)))
    f = st.family_tsd(copies)
    assert f["tsd_n_pass"] == 20 and f["tsd_modal_len"] == 6
    assert f["tsd_frac_swapped"] <= 0.2
    assert f["tsd_similarity"] < 0.3


def test_tail_rule_follows_graffite_thresholds():
    assert st.anchored_tail("CGCG" * 20 + "A" * 8, "A", 83, 88) == 8
    assert st.anchored_tail("CGCG" * 20 + "A" * 7, "A", 82, 87) == 0
    assert st.anchored_tail("CGCG" * 20 + "AAAAGAAAAA", "A", 85, 90) == 10   # 90% A
    assert st.anchored_tail("CGCG" * 20 + "A" * 8 + "CGCGCGCG", "A", 91, 96) == 0
    assert st.anchored_tail("ACGT" * 22, "A", 83, 88) == 0


def test_tail_in_the_flank_past_the_annotated_end_is_found():
    element = rnd(200, 9) + "CG"
    c = st.tail_for_copy(rnd(50, 10), element, "A" * 12 + rnd(40, 11))
    assert c["tail_a_3p"] >= 12 and c["tail_t_5p"] == 0


def test_sine_pattern_matches_either_strand():
    sine = "GGTGG" + rnd(30, 12) + "GTTCAA" + rnd(40, 13) + "A" * 8
    assert st.sine_pattern(rnd(20, 14) + sine) == "+"
    assert st.sine_pattern(revcomp(rnd(20, 14) + sine)) == "-"
    assert st.sine_pattern("ACGT" * 50) == ""


def test_simple_flank_uses_the_two_commonest_bases():
    assert st.simple_flank("AT" * 15)
    assert st.simple_flank("A" * 26 + "CGTC") is True
    assert not st.simple_flank("ACGT" * 8)


def test_junction_copies_drop_members_that_model_part_of_the_element():
    s = pd.DataFrame(dict(
        cons_start=[1, 1, 40, None], cons_end=[7000, 5000, 7000, None],
        cons_len=[7000, 5000, 7000, None]))
    kept = st.junction_copies(s, 7000)
    assert kept.index.tolist() == [0]        # row 1: internal-region model; 2: truncated


needs_blast = pytest.mark.skipif(shutil.which("blastn") is None,
                                 reason="blastn not on PATH")


@needs_blast
def test_terminal_repeats_finds_an_ltr_and_not_a_tir():
    ltr = rnd(300, 20)
    t = st.terminal_repeats(ltr + rnd(3000, 21) + ltr)
    assert 290 <= t["ltr_len_5p"] <= 300 and t["ltr_identity"] >= 99
    assert t["tir_len"] == 0


@needs_blast
def test_terminal_repeats_finds_a_tir_and_not_an_ltr():
    tir = rnd(30, 22)
    t = st.terminal_repeats(tir + rnd(800, 23) + revcomp(tir))
    assert t["tir_len"] >= 25 and t["ltr_len_5p"] == 0


def test_nonautonomous_call_applies_the_four_rules():
    base = dict(n_dom=0, n_full=5, bp=400, ltr_len_5p=0, tir_len=0, order="TIR",
                tsd_n_pass=10, tsd_frac_pass=0.8, tsd_frac_swapped=0.1,
                tsd_frac_modal=0.7, cons_tail_len=0, sine_pattern="")
    assert st.nonautonomous_call(base | dict(tir_len=20))["struct_fit"] == "MITE"
    assert st.nonautonomous_call(base | dict(tir_len=20))["struct_score"] == 4
    assert st.nonautonomous_call(base | dict(ltr_len_5p=120))["struct_fit"] == "TRIM"
    assert st.nonautonomous_call(base | dict(ltr_len_5p=120, bp=3000))["struct_fit"] == "LARD"
    assert st.nonautonomous_call(base | dict(sine_pattern="+"))["struct_fit"] == "SINE"
    with_domain = st.nonautonomous_call(base | dict(tir_len=20, n_dom=2))
    assert with_domain["struct_fit"] == "" and not with_domain["struct_no_domain"]
    weak = st.nonautonomous_call(base | dict(tir_len=20, tsd_frac_pass=0.3,
                                             tsd_frac_swapped=0.2))
    assert not weak["struct_tsd"] and weak["struct_score"] == 3


def test_tsd_motif_needs_agreement_and_enough_copies():
    assert st.tsd_motif(["TTAA"] * 6) == "TTAA"
    assert st.tsd_motif(["TTAA"] * 4) == ""                       # too few copies
    assert st.tsd_motif(["TTAA", "TTAC", "TTAG", "TTAT", "TTAA", "TTAC"]) == "TTAN"
    assert st.tsd_motif([rnd(8, i) for i in range(30)]) == ""     # no shared motif


@needs_blast
def test_diverged_ltr_pair_fails_the_strict_rule_and_is_still_reported():
    ltr = rnd(400, 30)
    r = random.Random(31)
    # 4 bases of every 16 changed: the arms are 75% identical, in runs blastn can seed
    other = "".join(b if i % 16 > 3 else {"A": "C", "C": "G", "G": "T", "T": "A"}[b]
                    for i, b in enumerate(ltr))
    t = st.terminal_repeats(ltr + rnd(3000, 32) + other)
    assert t["ltr_len_5p"] == 0
    assert t["direct_pair_len"] > 100 and t["direct_pair_identity"] < 80
    assert t["direct_pair_offset_5p"] < 60 and t["direct_pair_offset_3p"] < 60
