"""Structural evidence for a packet: TSD, 3' tail, terminal repeats, flanks.

Everything here works on what stage 2 already wrote for a packet: the rebuilt
consensus, the sampled copies with and without their 500 bp flanks, and the
copy table. Nothing searches the genome and nothing extends a sequence.

The rules come from other people's tools. Each function names its source in
its docstring, and docs/CREDITS.md lists them all. None of their code is
copied here except where the docstring says so; GraffiTE is MIT.

The output is evidence for a curator and for ranking. No function here
changes a consensus or removes a packet.
"""
from __future__ import annotations

import re
import subprocess
import tempfile
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np

from .fasta import revcomp

# ------------------------------------------------------------------ junctions
WIN = 30                  # bases kept on each side of a junction (GraffiTE --tsd_win)
END_TOL = 20              # a copy "reaches" a consensus end within this many bp
LEN_TOL = 0.10            # ... and its member consensus is this close to the model's


def junction_copies(sampled, model_bp: int):
    """Rows of `sampled.tsv` whose two ends can be read as element ends.

    A row qualifies when the tool that annotated it placed both ends of its
    own consensus within END_TOL bp, and that consensus is within LEN_TOL of
    the rebuilt one. The second test drops members that model part of the
    element, such as RepeatModeler's internal-region entries of LTR elements,
    whose ends are not insertion junctions.
    """
    s = sampled
    ok = (s.cons_start.notna() & s.cons_end.notna()
          & (s.cons_start <= END_TOL + 1) & (s.cons_end >= s.cons_len - END_TOL)
          & ((s.cons_len - model_bp).abs() <= LEN_TOL * model_bp))
    return s[ok]


def split_flanks(element: str, flanked: str) -> tuple[str, str] | None:
    """(left flank, right flank) of a copy, found by locating it in its flanked record.

    The flanks are 500 bp unless the copy sits near a contig end, so the
    element is searched for in the record and the position is not assumed.
    """
    e, f = element.upper(), flanked.upper()
    i = f.find(e, max(0, len(f) - len(e) - 600))
    if i < 0:
        i = f.find(e)
    if i < 0:
        return None
    return f[:i], f[i + len(e):]


# ------------------------------------------------------------------------ TSD
TSD_MIN, TSD_MAX = 4, 20
TSD_SHORT, TSD_SHORT_SCORE = 6, 0.5
TSD_PASS_SCORE = 5.0
TSD_TIE_SCORE = 1.5


def exact_matches(query: str, target: str, min_len: int = TSD_MIN):
    """Maximal exact matches as (q_start, q_end, t_start, t_end), 1-based inclusive.

    Same definition as GraffiTE's bin/exact_match.py (Groza and Goubert, MIT):
    a match is reported once, at its full length, and a shorter match inside
    it on the same diagonal is not.
    """
    out = []
    for qs in range(len(query)):
        for ts in range(len(target)):
            if query[qs] != target[ts]:
                continue
            if qs and ts and query[qs - 1] == target[ts - 1]:
                continue
            n = 0
            while (qs + n < len(query) and ts + n < len(target)
                   and query[qs + n] == target[ts + n]):
                n += 1
            if n >= min_len:
                out.append((qs + 1, qs + n, ts + 1, ts + n))
    return out


def tsd_for_copy(left_flank: str, element: str, right_flank: str, win: int = WIN) -> dict:
    """Best target-site duplication candidate for one copy.

    The search and its ranking follow GraffiTE's bin/TSD_Match_v2.sh (Goubert
    and Groza, MIT). L is [last `win` bp of the 5' flank][first `win` bp of
    the element] and R is [last `win` bp of the element][first `win` bp of the
    3' flank]. Exact matches of TSD_MIN to TSD_MAX bp between R and L are
    candidates. A candidate's score is its distance from the junction, lower
    is better. A match shorter than TSD_SHORT counts only at a score of
    TSD_SHORT_SCORE or less. Candidates scoring TSD_TIE_SCORE or less tie, and
    the longest wins. A call passes at a score of TSD_PASS_SCORE or less.

    One change from GraffiTE. A variant call puts one copy of the TSD inside
    the inserted sequence, so GraffiTE scores two layouts: both copies start
    at the junction, or both end at it. An annotated copy in a reference
    genome has the TSD outside the element on both sides: it ends the 5' flank
    and starts the 3' flank. That third layout is scored here as well, and the
    best of the three is kept.
    """
    if len(left_flank) < win or len(right_flank) < win or len(element) < 2 * win:
        return dict(tsd_len=0, tsd_score=np.nan, tsd_pass=False, tsd_5p="", tsd_3p="")
    L = (left_flank[-win:] + element[:win]).upper()
    R = (element[-win:] + right_flank[:win]).upper()
    cands = []
    for rs, re_, ls, le in exact_matches(R, L):
        n = re_ - rs + 1
        if n > TSD_MAX or "N" in R[rs - 1:re_]:
            continue
        starts = (abs(win + 1 - rs) + abs(win + 1 - ls)) / 2     # [TSD---]TSD
        ends = (abs(win - re_) + abs(win - le)) / 2               # TSD[---TSD]
        outside = (abs(win - le) + abs(win + 1 - rs)) / 2         # TSD[-----]TSD
        score = min(starts, ends, outside)
        off = n < TSD_SHORT and score > TSD_SHORT_SCORE
        near = score <= TSD_TIE_SCORE
        key = (off, not near, -n if near else score, score if near else -n)
        cands.append((key, n, score, L[ls - 1:le], R[rs - 1:re_]))
    if not cands:
        return dict(tsd_len=0, tsd_score=np.nan, tsd_pass=False, tsd_5p="", tsd_3p="")
    _, n, score, s5, s3 = min(cands, key=lambda c: c[0])
    ok = score <= TSD_PASS_SCORE and (n >= TSD_SHORT or score <= TSD_SHORT_SCORE)
    return dict(tsd_len=n, tsd_score=score, tsd_pass=bool(ok), tsd_5p=s5, tsd_3p=s3)


def _jaccard_2mers(a: str, b: str) -> float:
    ka = {a[i:i + 2] for i in range(len(a) - 1)}
    kb = {b[i:i + 2] for i in range(len(b) - 1)}
    return len(ka & kb) / len(ka | kb) if ka | kb else 0.0


MOTIF_MIN_COPIES = 5      # TSD strings needed before a motif is reported
MOTIF_MIN_SHARE = 0.7     # share of strings that must agree at a position


def tsd_motif(strings: list[str]) -> str:
    """Consensus of TSD strings of one length, or '' when there is none.

    A position is written as its base when MOTIF_MIN_SHARE of the strings
    agree on it, and as N otherwise. The motif is returned only when at least
    MOTIF_MIN_COPIES strings are given and at least half the positions are a
    base. Most elements duplicate whatever sequence they land in and have no
    motif; some DNA transposons insert at a fixed site, such as TTAA for
    piggyBac or TA for Tc1/Mariner.
    """
    if len(strings) < MOTIF_MIN_COPIES:
        return ""
    motif = ""
    for column in zip(*strings):
        base, k = Counter(column).most_common(1)[0]
        motif += base if k / len(column) >= MOTIF_MIN_SHARE else "N"
    return motif if sum(b != "N" for b in motif) * 2 >= len(motif) else ""


def family_tsd(copies: list[tuple[str, str, str]], win: int = WIN) -> dict:
    """TSD evidence for a family, from (left flank, element, right flank) triples.

    Per copy, `tsd_for_copy`. Across copies: the number that pass, the modal
    TSD length among them and the share of passing copies at that length.

    `tsd_frac_swapped` is the control described in GraffiTE's TSD_Match_v2.sh:
    each copy's 3' flank is replaced with the next copy's, so that no
    duplication can span the pair, and the same search is run. It estimates
    how often the rule passes by chance on this family's sequence.

    `tsd_similarity` is the mean pairwise Jaccard similarity of 2-mers among
    the passing TSD strings, from TEtrimmer's TSD_search.py (Qian et al.
    2025). Insertions at different sites duplicate different sequences, so
    strings that resemble each other are more likely a conserved end of the
    element than a TSD. TEtrimmer drops a location above 0.3; here the value
    is reported.

    `tsd_motif` is the consensus of the passing TSD strings at the modal
    length, when they share one (see `tsd_motif`).

    `ta_flank_frac` is the share of copies with TA on both sides of the
    element. The search above starts at 4 bp and cannot see the 2 bp TSD of
    Tc1/Mariner (TA, as in TIR-Learner's table, Su et al. 2019).
    """
    calls = [tsd_for_copy(lf, el, rf, win) for lf, el, rf in copies]
    n = len(calls)
    out = dict(tsd_n_tested=n, tsd_n_pass=0, tsd_frac_pass=np.nan, tsd_modal_len=0,
               tsd_frac_modal=np.nan, tsd_frac_swapped=np.nan, tsd_similarity=np.nan,
               ta_flank_frac=np.nan, tsd_example="", tsd_motif="")
    if not n:
        return out
    passed = [c for c in calls if c["tsd_pass"]]
    out["tsd_n_pass"] = len(passed)
    out["tsd_frac_pass"] = round(len(passed) / n, 3)
    if passed:
        length, k = Counter(c["tsd_len"] for c in passed).most_common(1)[0]
        out["tsd_modal_len"] = length
        out["tsd_frac_modal"] = round(k / len(passed), 3)
        strings = [c["tsd_5p"] for c in passed][:60]
        if len(strings) > 1:
            out["tsd_similarity"] = round(float(np.mean(
                [_jaccard_2mers(a, b) for a, b in combinations(strings, 2)])), 3)
        modal = [c["tsd_5p"] for c in passed if c["tsd_len"] == length]
        out["tsd_example"] = modal[0] if modal else ""
        out["tsd_motif"] = tsd_motif(modal)
    if n > 1:
        swapped = [tsd_for_copy(copies[i][0], copies[i][1], copies[(i + 1) % n][2], win)
                   for i in range(n)]
        out["tsd_frac_swapped"] = round(sum(c["tsd_pass"] for c in swapped) / n, 3)
    out["ta_flank_frac"] = round(sum(
        lf[-2:].upper() == "TA" and rf[:2].upper() == "TA" for lf, _, rf in copies) / n, 3)
    return out


# ------------------------------------------------------------------- 3' tail
TAIL_MIN_LEN, TAIL_MIN_PURITY, TAIL_MAX_SLACK = 8, 0.8, 5
TAIL_FLANK = 15           # bases of flank scanned past the annotated end


def anchored_tail(seq: str, base: str, anchor_lo: int, anchor_hi: int) -> int:
    """Length of the longest window of `base` that ends in [anchor_lo, anchor_hi].

    The window rule is GraffiTE's bin/add_polyA.py (Groza and Goubert, MIT):
    at least TAIL_MIN_LEN long and at least TAIL_MIN_PURITY `base`. GraffiTE
    anchors the window within TAIL_MAX_SLACK bp of the end of an inserted
    sequence. Here the caller gives the range of end positions (0-based,
    exclusive end), because an annotated copy can stop before or after its
    tail. A window must also start on `base`, so that the length returned is
    the tail's and is not padded by the 20% of other bases the rule allows.
    Returns 0 when no window qualifies.
    """
    seq = seq.upper()
    n = len(seq)
    ps = np.concatenate([[0], np.cumsum([c == base for c in seq])])
    best = 0
    for end in range(max(TAIL_MIN_LEN, anchor_lo), min(n, anchor_hi) + 1):
        for start in range(end - TAIL_MIN_LEN, -1, -1):
            length = end - start
            if seq[start] == base and ps[end] - ps[start] >= TAIL_MIN_PURITY * length:
                best = max(best, length)
    return best


def tail_for_copy(left_flank: str, element: str, right_flank: str) -> dict:
    """A-rich tail at the 3' end, or T-rich at the 5' end, of one copy.

    Both ends are tested because the rebuilt consensus may be on either
    strand of the element. The scan covers the last 60 bp of the element and
    TAIL_FLANK bp of flank, and the tail must end within TAIL_MAX_SLACK bp
    before the annotated end or anywhere in the scanned flank.
    """
    body = 60
    three = element[-body:] + right_flank[:TAIL_FLANK]
    a_len = anchored_tail(three, "A", min(body, len(element)) - TAIL_MAX_SLACK,
                          len(three))
    five = (left_flank[-TAIL_FLANK:] + element[:body])[::-1]
    t_len = anchored_tail(five, "T", min(body, len(element)) - TAIL_MAX_SLACK,
                          len(five))
    return dict(tail_a_3p=a_len, tail_t_5p=t_len)


def family_tail(copies_3p: list[tuple[str, str, str]],
                copies_5p: list[tuple[str, str, str]]) -> dict:
    """Share of copies with a tail, and its median length, at each end.

    `copies_3p` are copies that reach the consensus 3' end and `copies_5p`
    those that reach its 5' end; a truncated copy says nothing about the end
    it lacks.
    """
    a = [tail_for_copy(*c)["tail_a_3p"] for c in copies_3p]
    t = [tail_for_copy(*c)["tail_t_5p"] for c in copies_5p]

    def summary(v):
        hit = [x for x in v if x]
        return (len(v), round(len(hit) / len(v), 3) if v else np.nan,
                int(np.median(hit)) if hit else 0)
    na, fa, la = summary(a)
    nt, ft, lt = summary(t)
    return dict(tail_n_3p=na, tail_a_3p_frac=fa, tail_a_3p_median_len=la,
                tail_n_5p=nt, tail_t_5p_frac=ft, tail_t_5p_median_len=lt)


# A box, spacer, B box, spacer, tail: the tRNA-derived SINE pattern of
# AnnoSINE_v2's bin/hyperSINEfinder.py (Liao, Ou and Sun 2024; MIT), which
# takes it from SINE-Finder.
SINE_PATTERN = re.compile(
    r"[GA][CGA]TGG.{25,50}GTTC[AG]A.{20,500}?(?:A{6,}|T{6,})")


def sine_pattern(consensus: str) -> str:
    """'+', '-' or '' for the strand on which the tRNA-SINE pattern matches."""
    c = consensus.upper()
    if SINE_PATTERN.search(c):
        return "+"
    if SINE_PATTERN.search(revcomp(c).upper()):
        return "-"
    return ""


def consensus_tail(consensus: str) -> int:
    """Longest A run at the 3' end or T run at the 5' end of the consensus.

    MCHelper's test (Orozco-Arias et al. 2024, `find_TRs2`) asks for 10 of the
    terminal 11 bases; this returns the length under the window rule above so
    that the consensus and the copies are measured the same way.
    """
    c = consensus.upper()
    return max(anchored_tail(c[-80:], "A", len(c[-80:]) - TAIL_MAX_SLACK, len(c[-80:])),
               anchored_tail(c[:80][::-1], "T", len(c[:80]) - TAIL_MAX_SLACK, len(c[:80])))


# ------------------------------------------------------------ terminal repeats
LTR_MIN_LEN, LTR_MIN_ID = 80, 80.0
TIR_MIN_LEN, TIR_MIN_ID = 10, 80.0
TIR_END_TOL = 20


def _blast_self(seq: str, blastn: str, task: str, word: int, strand: str,
                subject: str | None = None):
    with tempfile.TemporaryDirectory(prefix="lhf-selfblast-") as tmp:
        q = Path(tmp) / "q.fa"
        q.write_text(f">q\n{seq}\n")
        s = q
        if subject is not None:
            s = Path(tmp) / "s.fa"
            s.write_text(f">s\n{subject}\n")
        r = subprocess.run(
            [blastn, "-query", str(q), "-subject", str(s), "-task", task,
             "-word_size", str(word), "-dust", "no", "-strand", strand,
             "-evalue", "1e-5" if task == "blastn" else "10",
             "-outfmt", "6 qstart qend sstart send pident length"],
            capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        raise RuntimeError(f"blastn failed: {r.stderr.strip()[:300]}")
    return [(int(f[0]), int(f[1]), int(f[2]), int(f[3]), float(f[4]), int(f[5]))
            for f in (ln.split("\t") for ln in r.stdout.splitlines() if ln.strip())]


PAIR_MIN_SPAN = 0.5       # a candidate pair must bracket this share of the consensus


def _bracketing_pair(hits, n: int, kind: str) -> dict:
    """Best repeat pair whose two arms bracket most of the consensus.

    The test of TE-Aid's `analysis.terminal_repeats` (Goubert et al. 2022; v2):
    the arms do not overlap and the region from the start of the first to the
    end of the second covers at least PAIR_MIN_SPAN of the consensus. It sets
    no floor on identity and does not ask the arms to touch the ends, so it
    reports pairs that the stricter LTR and TIR rules below reject, with the
    numbers that show why: arm length, identity and the distance of each arm
    from its end. The pair with the highest length x identity is returned.
    """
    best = None
    for qs, qe, ss, se, pid, alen in hits:
        if qs > ss:
            qs, qe, ss, se = ss, se, qs, qe
        if qe >= ss or (se - qs + 1) < PAIR_MIN_SPAN * n:
            continue
        if best is None or alen * pid > best[5] * best[4]:
            best = (qs, qe, ss, se, pid, alen)
    if best is None:
        return {f"{kind}_pair_len": 0, f"{kind}_pair_identity": np.nan,
                f"{kind}_pair_offset_5p": np.nan, f"{kind}_pair_offset_3p": np.nan}
    return {f"{kind}_pair_len": best[5], f"{kind}_pair_identity": best[4],
            f"{kind}_pair_offset_5p": best[0] - 1, f"{kind}_pair_offset_3p": n - best[3]}


def terminal_repeats(consensus: str, blastn: str = "blastn") -> dict:
    """Long terminal repeats and terminal inverted repeats of a consensus.

    LTR: the rule of EDTA's bin/ltrbound_denovo.py (Ou et al. 2019; EDTA v2,
    Ou et al. 2026 preprint). A plus-strand self-alignment off the diagonal that starts
    within 5% + 50 bp of the 5' end and ends within the same distance of the
    3' end, at least LTR_MIN_LEN long and LTR_MIN_ID identical; the highest
    length x identity wins. Same blastn settings as EDTA.

    TIR: the rule of TIR-Learner's `wfa_align` (Su et al. 2019; v4 by Kenji
    Gerhardt): the start of the element against the reverse complement of its
    end, at least TIR_MIN_LEN bp at TIR_MIN_ID identity. TIR-Learner anchors
    the alignment on the first base of each half. Here a blastn-short
    alignment of the first and last 400 bp may start up to TIR_END_TOL bp in,
    because a rebuilt consensus does not always end on the exact base. That
    tolerance is this pipeline's and has not been calibrated.

    Both rules are strict, and a real LTR pair can fail them: on the first
    curation set, three rebuilt Gypsy consensi had LTR arms 65 to 80%
    identical to each other, under the 80% floor. So the best direct pair and
    the best inverted pair under TE-Aid's looser test are reported as well
    (`direct_pair_*`, `inverted_pair_*`), for the curator to judge.
    """
    n = len(consensus)
    out = dict(ltr_len_5p=0, ltr_len_3p=0, ltr_identity=np.nan,
               tir_len=0, tir_identity=np.nan, tir_offset_5p=np.nan, tir_offset_3p=np.nan)
    tol = 0.05 * n + 50
    best = None
    direct = _blast_self(consensus, blastn, "blastn", 11, "plus")
    out.update(_bracketing_pair(direct, n, "direct"))
    inverted = [(qs, qe, min(ss, se), max(ss, se), pid, alen) for qs, qe, ss, se, pid, alen
                in _blast_self(consensus, blastn, "blastn", 11, "minus")]
    out.update(_bracketing_pair(inverted, n, "inverted"))
    for qs, qe, ss, se, pid, alen in direct:
        if ss <= qe or qs > tol or se < n - tol or alen < LTR_MIN_LEN or pid < LTR_MIN_ID:
            continue
        if best is None or alen * pid > best[5] * best[4]:
            best = (qs, qe, ss, se, pid, alen)
    if best:
        out.update(ltr_len_5p=best[1] - best[0] + 1, ltr_len_3p=best[3] - best[2] + 1,
                   ltr_identity=best[4])
    arm = min(400, n // 2)
    head, tail_rc = consensus[:arm], revcomp(consensus[-arm:])
    best = None
    for qs, qe, ss, se, pid, alen in _blast_self(head, blastn, "blastn-short", 7, "plus",
                                                 subject=tail_rc):
        if qs > TIR_END_TOL + 1 or ss > TIR_END_TOL + 1:
            continue
        if alen < TIR_MIN_LEN or pid < TIR_MIN_ID:
            continue
        if best is None or alen * pid > best[5] * best[4]:
            best = (qs, qe, ss, se, pid, alen)
    if best:
        out.update(tir_len=best[5], tir_identity=best[4],
                   tir_offset_5p=best[0] - 1, tir_offset_3p=best[2] - 1)
    return out


# --------------------------------------------------------------------- flanks
def simple_flank(flank: str) -> bool:
    """True when a 30 bp flank's two commonest bases make up 85% of it or more.

    The test of EDTA's bin/flanking_filter.pl, `count_base` (Ou et al. 2019).
    """
    f = flank.upper()
    if len(f) < 30:
        return False
    top = sorted(Counter(f).values(), reverse=True)[:2]
    return sum(top) / len(f) >= 0.85


def family_flanks(copies: list[tuple[str, str, str]]) -> dict:
    """Share of copies with a simple 30 bp flank on either side."""
    if not copies:
        return dict(simple_flank_frac=np.nan)
    k = sum(simple_flank(lf[-30:]) or simple_flank(rf[:30]) for lf, _, rf in copies)
    return dict(simple_flank_frac=round(k / len(copies), 3))


# ---------------------------------------------------------------- copy profile
def end_support(sampled, model_bp: int) -> dict:
    """How many sampled copies reach each consensus end, and where 5' ends fall.

    For rows whose member consensus is within LEN_TOL of the model: the share
    that reach the 5' end, the share that reach the 3' end, and, among copies
    that reach the 3' end, the share that start more than END_TOL bp into the
    consensus and their median start. LINE copies are often 5'-truncated, so
    we expect the last two numbers to be high for a LINE.
    """
    s = sampled[sampled.cons_start.notna() & sampled.cons_end.notna()
                & ((sampled.cons_len - model_bp).abs() <= LEN_TOL * model_bp)]
    if not len(s):
        return dict(ends_n=0, reach_5p_frac=np.nan, reach_3p_frac=np.nan,
                    trunc_5p_frac=np.nan, trunc_5p_median_start=np.nan)
    r5 = s.cons_start <= END_TOL + 1
    r3 = s.cons_end >= s.cons_len - END_TOL
    t = s[r3 & ~r5]
    return dict(ends_n=len(s), reach_5p_frac=round(float(r5.mean()), 3),
                reach_3p_frac=round(float(r3.mean()), 3),
                trunc_5p_frac=round(len(t) / max(int(r3.sum()), 1), 3),
                trunc_5p_median_start=float(t.cons_start.median()) if len(t) else np.nan)


# ----------------------------------------------------------- non-autonomous
TRIM_MAX_BP = 2500        # MCHelper: TRIM at or below, LARD above
MITE_SCALE_BP = 600       # EDTA: a TIR element at or below this is called a MITE
MIN_FULL_COPIES = 2       # MCHelper: minFLNA
TSD_MIN_COPIES = 3        # passing copies needed before a family TSD counts
TSD_MIN_MARGIN = 0.25     # pass rate must exceed the swapped control by this much


def nonautonomous_call(row) -> dict:
    """Which non-autonomous class a model's structure fits, and how well.

    The rules are MCHelper's `decision_tree_rules` (Orozco-Arias et al. 2024):
    TRIM is a terminal direct repeat, no coding domain and at most TRIM_MAX_BP;
    LARD the same and longer; MITE a terminal inverted repeat and no coding
    domain; SINE no coding domain and a tail. Each asks for MIN_FULL_COPIES
    full-length copies. `mite_scale` reports EDTA's length rule (Ou et al.
    2019) beside it and decides nothing.

    `struct_score` counts the conditions met out of four: a terminal repeat
    or a SINE signal, no coding domain, enough full-length copies, and TSD
    support. TSD support means at least TSD_MIN_COPIES passing copies, a pass
    rate above the swapped control by TSD_MIN_MARGIN, and a modal length that
    half the passing copies share. The TSD condition is not MCHelper's, and
    its three thresholds have not been calibrated against curated families.
    """
    no_domain = int(row.get("n_dom", 0)) == 0
    copies = int(row.get("n_full", 0)) >= MIN_FULL_COPIES
    ltr = row.get("ltr_len_5p", 0) > 0
    tir = row.get("tir_len", 0) > 0
    tail = (row.get("tail_a_3p_frac", 0) or 0) >= 0.5 or \
           (row.get("tail_t_5p_frac", 0) or 0) >= 0.5 or row.get("cons_tail_len", 0) >= 10
    sine = bool(row.get("sine_pattern", "")) or (str(row.get("order", "")) == "SINE" and tail)
    swapped = row.get("tsd_frac_swapped", np.nan)
    tsd = (row.get("tsd_n_pass", 0) >= TSD_MIN_COPIES
           and row.get("tsd_frac_pass", 0) - (0 if np.isnan(swapped) else swapped)
           >= TSD_MIN_MARGIN
           and (row.get("tsd_frac_modal", 0) or 0) >= 0.5)
    if ltr:
        fit = "TRIM" if row["bp"] <= TRIM_MAX_BP else "LARD"
    elif tir:
        fit = "MITE"
    elif sine:
        fit = "SINE"
    else:
        fit = ""
    return dict(struct_fit=fit if no_domain else "",
                struct_score=int(bool(fit)) + int(no_domain) + int(copies) + int(tsd),
                struct_no_domain=no_domain, struct_copies=copies, struct_tsd=bool(tsd),
                mite_scale=bool(tir and row["bp"] <= MITE_SCALE_BP))
