"""Propose the best candidate consensus for each queue packet.

    PYTHONPATH=. .venv/bin/python tools/select_candidates.py \
        --work-dir runs/norepet/GCA_951799975.1

Reads `candidate_scores.tsv` (tools/score_candidates.py) and
`library_vs_annotation.tsv` (tools/check_libraries.py) and applies, in order:

  1. A candidate is eligible when its library entry matches its annotation
     (the rebuilt seed always does), at least one copy aligns to it, and its
     length is within LEN_WINDOW of the rebuilt seed's.
  2. Where the class expects a terminal structure (an LTR pair for LTR
     elements, a TIR for DNA transposons) and some eligible candidate has it,
     candidates without it are set aside.
  3. The rest are ranked on two measures taken on the same copies: median
     divergence of the copies, lowest first, and longest ORF, longest first.
     The candidate with the lowest sum of the two ranks is proposed; a tie
     goes to the lower divergence.

The proposal is evidence for the curator, who decides. The rule was fitted by
hand on one curated set of 78 packets of one genome and has not been tested on
any other.

Output: `candidate_selection.tsv` in the --lhf directory, one row per packet:
the proposed candidate, the runner-up, their measures, and the curator's
verdict and accepted source when there is one.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

LEN_WINDOW = (0.8, 1.25)


def annotate(scores: pd.DataFrame, lib: pd.DataFrame) -> pd.DataFrame:
    """Add the eligibility and structure columns the rule uses."""
    c = scores.copy()
    ok = {f"{r.tool}:{r.name}" for r in lib.itertuples() if r.library_ok}
    c["library_ok"] = (c.tool == "lhf") | c.candidate.isin(ok)
    c["len_ok"] = c.bp_vs_seed.between(*LEN_WINDOW)
    order = c.tp.fillna("").str.split("/").str[0]
    has_ltr = (c.ltr_len_5p.fillna(0) > 0) | (c.direct_pair_len.fillna(0) > 0)
    c["structure_expected"] = np.where(order == "LTR", "LTR pair",
                                       np.where(order == "DNA", "TIR", ""))
    c["structure_ok"] = np.where(order == "LTR", has_ltr,
                                 np.where(order == "DNA", c.tir_len.fillna(0) > 0, True))
    c["eligible"] = c.library_ok & c.len_ok & (c.copies_aligned.fillna(0) > 0)
    return c


def rank_packet(g: pd.DataFrame) -> pd.DataFrame:
    """Eligible candidates of one packet, best first, with a `rank_sum` column."""
    e = g[g.eligible]
    if not len(e):
        return e.assign(rank_sum=np.nan)
    if e.structure_ok.any():
        e = e[e.structure_ok]
    e = e.assign(rank_sum=e.div_median.rank(method="min")
                 + e.longest_orf_aa.rank(method="min", ascending=False))
    return e.sort_values(["rank_sum", "div_median"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    args = ap.parse_args(argv)
    lhf = Path(args.lhf or Path(args.work_dir) / "lhf")
    scores = pd.read_csv(lhf / "candidate_scores.tsv", sep="\t",
                         keep_default_na=False, na_values=[""])
    lib = pd.read_csv(lhf / "library_vs_annotation.tsv", sep="\t")
    c = annotate(scores, lib)
    c.to_csv(lhf / "candidate_scores.annotated.tsv", sep="\t", index=False)

    rows = []
    for sid, g in c.groupby("sid", sort=False):
        ranked = rank_packet(g)
        first = ranked.iloc[0] if len(ranked) else None
        second = ranked.iloc[1] if len(ranked) > 1 else None
        seed = g[g.tool == "lhf"].iloc[0]
        verdict = seed.verdict if isinstance(seed.verdict, str) else ""
        source = seed.accepted_source if isinstance(seed.accepted_source, str) else ""
        row = dict(queue_rank=seed.queue_rank, cluster=seed.cluster, sid=sid, tp=seed.tp,
                   n_candidates=len(g), n_eligible=int(g.eligible.sum()),
                   n_library_mismatch=int((~g.library_ok).sum()),
                   proposed=first.candidate if first is not None else "",
                   runner_up=second.candidate if second is not None else "")
        if first is not None:
            row.update(proposed_div=first.div_median, proposed_longest_orf_aa=first.longest_orf_aa,
                       proposed_bp=first.bp, proposed_structure_ok=bool(first.structure_ok),
                       proposed_copies_end_to_end=first.copies_end_to_end,
                       seed_div=seed.div_median, seed_longest_orf_aa=seed.longest_orf_aa)
        row.update(verdict=verdict, accepted_source=source,
                   source_library_ok=(source == "LHF seed" or
                                      bool(g[g.candidate == source].library_ok.any()))
                   if source else "",
                   agrees=(first is not None and first.candidate == source) if source else "",
                   source_in_top2=(source in {row["proposed"], row["runner_up"]}) if source else "")
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(lhf / "candidate_selection.tsv", sep="\t", index=False)

    print(f"packets: {len(out)}; proposed by tool: "
          f"{out.proposed.str.split(':').str[0].value_counts().to_dict()}")
    named = out[(out.verdict == "accept") & (out.accepted_source != "")]
    valid = named[named.source_library_ok == True]                      # noqa: E712
    print(f"accepted with a named source: {len(named)}; source matches its annotation: "
          f"{len(valid)}; proposal is the curator's source: {int((valid.agrees == True).sum())}; "  # noqa: E712
          f"curator's source is first or second: {int((valid.source_in_top2 == True).sum())}")  # noqa: E712
    print(f"written to {lhf / 'candidate_selection.tsv'}")


if __name__ == "__main__":
    main()
