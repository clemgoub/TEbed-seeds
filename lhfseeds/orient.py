"""Orient a rebuilt consensus and its seed by the strand of its coding domains.

Stage 2 writes a consensus on the strand the aligner happened to output. A
curator reads an element 5' to 3' along its coding strand, so a seed whose
protein domains sit on the minus strand is reverse-complemented here: the
Stockholm rows, the reference line, the row identifiers and the consensus
FASTA. Nothing is realigned.

A consensus with no domain hit is left as it is and reported as unoriented.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from . import domains as dom
from . import stockholm
from .fasta import revcomp

ONE_STRAND_SHARE = 0.9    # share of the summed bit score that makes a strand clear
# When hits fall on both strands, the strand of these profiles decides, in this
# order: the tyrosine recombinase, then any catalytic core domain.
GUIDE_PROFILES = ("Phage_integrase",)


def hit_strands(tbl: Path) -> pd.DataFrame:
    """BATH hits with their strand: seq, profile, score, hmm_cov, strand.

    BATH writes alignment coordinates on the query as from > to for a hit on
    the minus strand.
    """
    rows = []
    for line in open(tbl):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        try:
            hmm_len, hf, ht = int(f[5]), int(f[6]), int(f[7])
            a, b, score = int(f[9]), int(f[10]), float(f[12])
        except (ValueError, IndexError):
            continue
        rows.append(dict(seq=f[1], profile=f[3], score=score,
                         hmm_cov=(abs(ht - hf) + 1) / hmm_len if hmm_len else 0.0,
                         strand="+" if a <= b else "-"))
    return pd.DataFrame(rows, columns=["seq", "profile", "score", "hmm_cov", "strand"])


def decide(hits: pd.DataFrame) -> dict:
    """Coding strand of one consensus from its domain hits.

    Hits covering less than `domains.MIN_HMM_COV` of their profile are not
    used. If one strand holds ONE_STRAND_SHARE of the summed bit score, that
    is the strand. Otherwise the hits disagree, and the strand of a guide
    profile decides: the tyrosine recombinase if the element has one, else the
    best-scoring catalytic core domain, else the best-scoring hit.

    Returns `strand` ('+', '-' or '' when there is no usable hit), `basis`
    and `plus_share`.
    """
    h = hits[hits.hmm_cov >= dom.MIN_HMM_COV]
    if not len(h):
        return dict(strand="", basis="no domain hit", plus_share=float("nan"))
    plus = float(h[h.strand == "+"].score.sum())
    share = plus / float(h.score.sum())
    if share >= ONE_STRAND_SHARE:
        return dict(strand="+", basis="all domains", plus_share=round(share, 3))
    if share <= 1 - ONE_STRAND_SHARE:
        return dict(strand="-", basis="all domains", plus_share=round(share, 3))
    guide = h[h.profile.isin(GUIDE_PROFILES)]
    basis = "domains on both strands; tyrosine recombinase"
    if not len(guide):
        guide = h[h.profile.map(lambda p: dom.classify_domain(p) is not None
                                and not dom._matches(p, dom.ACCESSORY_CORE))]
        basis = "domains on both strands; best catalytic core domain"
    if not len(guide):
        guide, basis = h, "domains on both strands; best hit"
    best = guide.loc[guide.score.idxmax()]
    return dict(strand=best.strand, basis=f"{basis} ({best.profile})",
                plus_share=round(share, 3))


def flip_id(seq_id: str) -> str:
    """Smitten identifier of the same span on the other strand."""
    if seq_id.endswith("_+"):
        return seq_id[:-1] + "-"
    if seq_id.endswith("_-"):
        return seq_id[:-1] + "+"
    raise ValueError(f"no strand suffix on {seq_id!r}")


def _revcomp_row(row: str) -> str:
    """Reverse complement of an alignment row; gap characters stay gaps."""
    return revcomp(row.replace(stockholm.GAP, "-")).replace("-", stockholm.GAP)


def reverse_stockholm(text: str) -> str:
    """One Stockholm record with every row on the other strand.

    Rows and `#=GC` lines are reverse-complemented and each row's identifier
    takes the other strand suffix. The genomic span in an identifier does not
    change: the same bases, read from the other strand. `#=GF` lines are kept.
    """
    out = []
    for line in text.splitlines():
        if not line or line.startswith("#=GF") or line.startswith("# ") or line == "//":
            out.append(line)
        elif line.startswith("#=GC"):
            head, row = line[:line.rindex(" ") + 1], line[line.rindex(" ") + 1:]
            out.append(head + _revcomp_row(row))
        else:
            name, row = line.split()
            pad = len(line) - len(row)
            out.append(f"{flip_id(name):<{pad}s}{_revcomp_row(row)}")
    return "\n".join(out) + "\n"


def reorient_packet(pdir: Path, engine: str, decision: dict, stk_bin: Path,
                    genome: Path | None = None) -> dict:
    """Apply an orientation decision to one packet's files for one engine.

    A '-' decision rewrites `seed.<engine>.stk` and `consensus.<engine>.fa` on
    the other strand, refreshes the reference line with Dfam's consensus
    caller and lints the result. The decision is recorded in `packet.json`
    under the engine, so a second run does nothing. The alignment FASTA
    (`aln.<engine>.fa`) is not rewritten; it stays as the aligner wrote it.
    """
    pj = pdir / "packet.json"
    packet = json.loads(pj.read_text())
    rec = packet.get("engines", {}).get(engine)
    if rec is None:
        return dict(status="no such engine")
    if rec.get("orientation", {}).get("applied"):
        return dict(status="already oriented")
    result = dict(decision, flipped=False, applied=True)
    if decision["strand"] == "-":
        stk = pdir / f"seed.{engine}.stk"
        cons = pdir / f"consensus.{engine}.fa"
        stk.write_text(reverse_stockholm(stk.read_text()))
        tmp = pdir / f"seed.{engine}.rf.stk"
        if stockholm.update_consensus(stk, tmp, stk_bin):
            stk.unlink()
            tmp.rename(stk)
        lines = cons.read_text().splitlines()
        seq = revcomp("".join(ln for ln in lines if not ln.startswith(">")))
        cons.write_text(lines[0] + "\n" + "\n".join(
            seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
        lint = stockholm.lint(stk, stk_bin, genome=genome, no_network=True)
        result.update(flipped=True, lint_errors=lint["n_error"],
                      lint_coord_warnings=lint["n_coord_warnings"],
                      lint_io_failure=lint["io_failure"])
        (pdir / f"lint.{engine}.txt").write_text(lint["output"])
    rec["orientation"] = result
    pj.write_text(json.dumps(packet, indent=1))
    return dict(status="flipped" if result["flipped"] else "kept", **result)
