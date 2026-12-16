"""Orient a rebuilt consensus and its seed by the strand of its coding domains.

Stage 2 writes a consensus on the strand the aligner happened to output. A
curator reads an element 5' to 3' along its coding strand, so a seed whose
protein domains sit on the minus strand is reverse-complemented here: the
Stockholm rows, the reference line, the row identifiers and the consensus
FASTA. Nothing is realigned.

A consensus with no domain hit goes through two more tests, in this order: an
A-rich tail at the 3' end of its copies, then the strand of its best hit to a
known TE family. If neither decides, the seed is left as it is and reported
as unoriented.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from . import domains as dom
from . import stockholm
from . import structure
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


# ------------------------------------------------------------ 3' tail of copies
TAIL_MIN_ROWS = 5         # rows reaching an end before its tail share counts
TAIL_MIN_SHARE = 0.3      # share of those rows that must carry the tail
TAIL_MIN_RATIO = 2.0      # ... and how far it must exceed the other end's share
ROW_END_COLS = 20         # a row reaches an end if it has a base in this many columns
ROW_FLANK = 15            # flank read from the genome past each row end


def parse_stockholm(text: str) -> tuple[list[str], list[str]]:
    """(row identifiers, rows) of one Stockholm record."""
    ids, rows = [], []
    for line in text.splitlines():
        if not line or line.startswith("#") or line == "//":
            continue
        name, row = line.split()
        ids.append(name)
        rows.append(row)
    return ids, rows


def row_span(seq_id: str) -> tuple[str, int, int, str]:
    """(chrom, 0-based start, end, strand) of a Smitten identifier."""
    body, strand = seq_id[:-2], seq_id[-1]
    rest, span = body.rsplit(":", 1)
    start, end = span.split("-")
    return rest.split(":", 1)[1], int(start) - 1, int(end), strand


def tail_evidence(stk_text: str, fa) -> dict:
    """A tails at the 3' end and T tails at the 5' end of a seed's rows.

    Each row is a genomic copy on the strand of the consensus. For rows with
    a base in the last ROW_END_COLS alignment columns, the copy's 3' end and
    ROW_FLANK bp of genome past it are scanned for an A-rich tail with
    `structure.tail_for_copy` (the window rule of GraffiTE's add_polyA.py,
    Groza and Goubert, MIT). Rows with a base in the first ROW_END_COLS
    columns are scanned for a T-rich tail at the 5' end, which is what an A
    tail looks like when the consensus is on the other strand.
    """
    ids, rows = parse_stockholm(stk_text)
    a_hits = t_hits = n3 = n5 = 0
    for name, row in zip(ids, rows):
        chrom, start, end, strand = row_span(name)
        element = row.replace(stockholm.GAP, "").upper()
        up = fa.fetch(chrom, max(0, start - ROW_FLANK), start)
        down = fa.fetch(chrom, end, min(fa.length(chrom), end + ROW_FLANK))
        left, right = (up, down) if strand == "+" else (revcomp(down), revcomp(up))
        reaches5 = row[:ROW_END_COLS].replace(stockholm.GAP, "") != ""
        reaches3 = row[-ROW_END_COLS:].replace(stockholm.GAP, "") != ""
        if not (reaches5 or reaches3):
            continue
        tails = structure.tail_for_copy(left, element, right)
        if reaches3:
            n3 += 1
            a_hits += tails["tail_a_3p"] > 0
        if reaches5:
            n5 += 1
            t_hits += tails["tail_t_5p"] > 0
    return dict(rows_3p=n3, a_tail_share=a_hits / n3 if n3 else 0.0,
                rows_5p=n5, t_tail_share=t_hits / n5 if n5 else 0.0)


def decide_tail(ev: dict) -> dict:
    """Coding strand from the tails of the copies, or '' when they do not say.

    '+' when an A tail ends at least TAIL_MIN_SHARE of the rows that reach the
    3' end and that share is TAIL_MIN_RATIO times the share of rows with a T
    tail at the 5' end; '-' for the mirror case. Either needs TAIL_MIN_ROWS
    rows. The three thresholds are this pipeline's and are not calibrated.
    """
    a, t = ev["a_tail_share"], ev["t_tail_share"]
    if ev["rows_3p"] >= TAIL_MIN_ROWS and a >= TAIL_MIN_SHARE and a >= TAIL_MIN_RATIO * t:
        return dict(strand="+", basis=f"A tail at the 3' end of {a:.0%} of "
                                      f"{ev['rows_3p']} rows")
    if ev["rows_5p"] >= TAIL_MIN_ROWS and t >= TAIL_MIN_SHARE and t >= TAIL_MIN_RATIO * a:
        return dict(strand="-", basis=f"T tail at the 5' end of {t:.0%} of "
                                      f"{ev['rows_5p']} rows")
    return dict(strand="", basis="no domain hit; no tail")


def cascade(domain_decision: dict, tail: dict | None, known_te: dict | None) -> dict:
    """First test that decides: domains, then the 3' tail, then a known TE.

    `tail` is the result of `decide_tail` and `known_te` a dict with `strand`,
    `family` and `score` for the best hit to a known family, or None when the
    test was not run. With no decision the strand is '' and the seed stays as
    the aligner wrote it.
    """
    if domain_decision["strand"]:
        return dict(domain_decision, step="domains")
    out = dict(strand="", basis="no domain hit", plus_share=float("nan"), step="none")
    if tail and tail["strand"]:
        return dict(out, strand=tail["strand"], basis=tail["basis"], step="tail")
    if known_te and known_te.get("strand"):
        return dict(out, strand=known_te["strand"], step="known TE",
                    basis=f"best known-TE hit {known_te['family']} "
                          f"(score {known_te['score']:.0f})")
    tried = ["no domain hit", "no tail" if tail is not None else "tail not tested",
             "no known-TE hit" if known_te is not None else "known TE not tested"]
    return dict(out, basis="; ".join(tried))


CASCADE = 2               # version of the tests recorded in packet.json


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
    under the engine, so a second run does nothing. A packet that an earlier
    version left undecided is looked at again when CASCADE has grown. The alignment FASTA
    (`aln.<engine>.fa`) is not rewritten; it stays as the aligner wrote it.
    """
    pj = pdir / "packet.json"
    packet = json.loads(pj.read_text())
    rec = packet.get("engines", {}).get(engine)
    if rec is None:
        return dict(status="no such engine")
    done = rec.get("orientation", {})
    if done.get("applied") and (done.get("strand") or done.get("cascade", 1) >= CASCADE):
        return dict(status="already oriented")
    result = dict(decision, flipped=False, applied=True, cascade=CASCADE)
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


# ------------------------------------------------------------------ batch run
def _packet_dirs(work: Path, cluster_ids=None) -> list[Path]:
    """Every directory under `work` that holds a packet.json with engines."""
    wanted = None if cluster_ids is None else {int(c) for c in cluster_ids}
    out = []
    for pat in ("seed_packets/cluster_*/*/packet.json",
                "seed_packets/cluster_*/*/model*/packet.json"):
        for f in sorted(work.glob(pat)):
            if wanted is not None:
                cid = int(next(p for p in f.parts if p.startswith("cluster_"))[8:])
                if cid not in wanted:
                    continue
            out.append(f.parent)
    return out


def _read_consensus(path: Path) -> str:
    return "".join(ln.strip() for ln in open(path) if not ln.startswith(">"))


def _same_strand(a: str, b: str, k: int = 12) -> bool | None:
    """True when `a` shares more k-mers with `b` than with its reverse complement."""
    kmers = {a[i:i + k].upper() for i in range(0, max(len(a) - k, 0) + 1)}
    fwd, rev = b.upper(), revcomp(b).upper()
    same = sum(fwd[i:i + k] in kmers for i in range(0, max(len(fwd) - k, 0) + 1))
    other = sum(rev[i:i + k] in kmers for i in range(0, max(len(rev) - k, 0) + 1))
    return None if same == other else same > other


def orient_packets(work: Path, cfg: dict, cluster_ids=None, engines=None,
                   dry_run: bool = False, tag: str = "", log=print) -> pd.DataFrame:
    """Decide and apply the orientation of packets under `work`.

    The primary engine goes first, through the three tests: protein domains
    (BATH), the 3' tail of its rows, and the best known-TE hit. The known-TE
    test runs TE-Aid's search through `tools/dfam_strand.py` and is skipped
    when `orient.known_te_python` is not configured. The other engine uses the
    domain test on its own consensus; when that is silent it takes the strand
    of the primary engine's seed for the same packet, found by comparing the
    two consensi, so that both seeds of a packet end up on one strand.

    Returns one row per packet and engine. With `dry_run` no file changes.
    """
    import subprocess
    import tempfile
    from .fasta import IndexedFasta

    oc = cfg.get("orient") or {}
    bath, profiles = Path(oc["bath_bin"]).expanduser(), Path(oc["profiles"]).expanduser()
    stk_bin = Path(cfg.get("stk_bin", "vendor/dfam-curator/target/release/stk")).expanduser()
    genome = Path(cfg["assembly_fasta"]).expanduser() if cfg.get("assembly_fasta") else None
    primary = cfg.get("consensus_engine", "refiner")
    engines = engines or [primary] + [e for e in cfg.get("engines", []) if e != primary]
    pdirs = _packet_dirs(work, cluster_ids)
    fa = IndexedFasta(genome) if genome else None
    rows, primary_decision = [], {}
    with tempfile.TemporaryDirectory(prefix="lhf-orient-") as tmp:
        tmp = Path(tmp)
        for engine in engines:
            todo = []
            for d in pdirs:
                rec = json.loads((d / "packet.json").read_text()).get("engines", {}).get(engine)
                if not rec or "error" in rec or not (d / f"consensus.{engine}.fa").exists():
                    continue
                done = rec.get("orientation", {})
                if done.get("applied") and (done.get("strand") or done.get("cascade", 1) >= CASCADE):
                    if engine == primary:
                        primary_decision[d] = done
                    continue
                todo.append(d)
            if not todo:
                continue
            query = tmp / f"{engine}.fa"
            with open(query, "w") as fh:
                for i, d in enumerate(todo):
                    fh.write(f">p{i}\n{_read_consensus(d / f'consensus.{engine}.fa')}\n")
            info = dom.run_bath(query, tmp / f"{engine}.tbl", bath, profiles,
                                cpu=int(oc.get("cpu", 8)))
            if info["returncode"] != 0:
                raise RuntimeError(f"BATH failed: {info['stderr_tail'][:400]}")
            hits = hit_strands(tmp / f"{engine}.tbl")
            by_seq = dict(tuple(hits.groupby("seq")))
            decisions = {}
            for i, d in enumerate(todo):
                dd = decide(by_seq.get(f"p{i}", hits.iloc[0:0]))
                tail = None
                if not dd["strand"] and engine == primary and fa is not None:
                    tail = decide_tail(tail_evidence(
                        (d / f"seed.{engine}.stk").read_text(), fa))
                decisions[d] = [dd, tail, None]
            if engine == primary and oc.get("known_te_python"):
                left = [d for d, (dd, tail, _) in decisions.items()
                        if not dd["strand"] and not (tail and tail["strand"])]
                if left:
                    src, dst = tmp / "known.fa", tmp / "known.tsv"
                    with open(src, "w") as fh:
                        for i, d in enumerate(left):
                            fh.write(f">k{i}\n{_read_consensus(d / f'consensus.{engine}.fa')}\n")
                    script = Path(__file__).resolve().parents[1] / "tools" / "dfam_strand.py"
                    run = subprocess.run(
                        [str(Path(oc["known_te_python"]).expanduser()), str(script),
                         str(src), str(dst), str(int(oc.get("cpu", 8)))],
                        capture_output=True, text=True)
                    if run.returncode != 0:
                        log(f"[orient] known-TE test failed and was skipped: "
                            f"{run.stderr.strip()[-300:]}")
                    else:
                        known = pd.read_csv(dst, sep="\t", dtype=str).fillna("").set_index("sid")
                        for i, d in enumerate(left):
                            k = known.loc[f"k{i}"]
                            decisions[d][2] = dict(
                                strand=k.strand, family=k.family,
                                score=float(k.score) if k.score else 0.0)
            for d, (dd, tail, known) in decisions.items():
                final = cascade(dd, tail, known)
                if engine != primary and not final["strand"]:
                    lead = primary_decision.get(d)
                    lead_cons = d / f"consensus.{primary}.fa"
                    if lead and lead.get("strand") and lead_cons.exists():
                        same = _same_strand(_read_consensus(lead_cons),
                                            _read_consensus(d / f"consensus.{engine}.fa"))
                        if same is not None:
                            final = dict(final, strand="+" if same else "-",
                                         step=f"follows {primary}",
                                         basis=f"strand of the {primary} seed "
                                               f"({lead.get('basis', '')})")
                packet = json.loads((d / "packet.json").read_text())
                row = dict(sid=f"c{packet['cluster_id']:05d}_{packet['mode']}_"
                               + (d.name if d.name.startswith("model") else "single"),
                           engine=engine, cluster=packet["cluster_id"], mode=packet["mode"],
                           **final)
                if dry_run:
                    row["status"] = "dry run"
                else:
                    res = reorient_packet(d, engine, final, stk_bin, genome)
                    row.update({k: res.get(k) for k in
                                ("status", "lint_errors", "lint_coord_warnings")})
                if engine == primary:
                    # the primary seed is on its decided strand from here on
                    primary_decision[d] = final
                rows.append(row)
            log(f"[orient{tag}] {engine}: {len(todo)} packets looked at")
    if fa is not None:
        fa.close()
    return pd.DataFrame(rows)
