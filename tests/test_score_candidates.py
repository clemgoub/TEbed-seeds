"""Tests for the candidate scoring helpers."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

import score_candidates as sc                             # noqa: E402


def test_orfs_counts_stop_to_stop_frames_on_both_strands():
    body = "ATG" + "GCA" * 120                      # 121 codons with no stop in any frame
    whole = "TAA" + body + "TAA" + "C"
    n, longest = sc.orfs(whole)
    assert longest >= 121 and n >= 1
    # a stop in each of the three frames, in the middle, shortens every frame
    cut = len(whole) // 2
    broken = whole[:cut] + "TAGCTAGCTAGC" + whole[cut:]
    assert sc.orfs(broken)[1] < longest


def test_fastltr_name_carries_its_tsd():
    m = sc.FASTLTR_TSD.search("CONS_27-7040_clus9_tsdl4_tsdc0.67_tsdmNHBD")
    assert m.groups() == ("4", "0.67", "NHBD")
    assert sc.FASTLTR_TSD.search("CONS_44-7246_clus4_tsdl0_tsdc0.0_tsdmnone").group(3) == "none"
