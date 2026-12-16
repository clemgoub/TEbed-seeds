"""Score every candidate consensus of each queue packet on the same copies.

    PYTHONPATH=. .venv/bin/python tools/score_candidates.py \
        --work-dir runs/norepet/GCA_951799975.1 --config config/pipeline.norepet.yaml

A packet has several candidate consensi for one family: the rebuilt seed and
the consensus of each tool that is a member of the cluster (oriented, from
tools/orient_sources.py). This script measures each candidate the same way:

  divergence   the packet's full-length copies are aligned to the candidate
               with blastn (dc-megablast). Per copy, divergence is 100 minus
               the length-weighted percent identity of its alignments, which
               counts gap columns as differences. The table gives the median
               over copies, and how many copies cover the candidate end to
               end (both ends within END_TOL bp).
  ORFs         stop-to-stop open reading frames of MIN_ORF_NT or more on
               both strands: how many, and the longest in amino acids.
  domains      BATH against TE-Aid's Pfam set: distinct core domains at half
               coverage or more, and their summed bit score.
  structure    terminal repeats (lhfseeds/structure.terminal_repeats).
  TSD          for the seed, the family search of structure_evidence.py; for
               a fastLTR consensus, the length, confidence and motif that
               fastLTR writes in the family name.

The copies are the same for all candidates of a packet: the loci stage 2
sampled as full length for the queue model. With fewer than MIN_FULL such
copies, all sampled copies are used and `copies_set` says so.

Output, in the --lhf directory: `candidate_scores.tsv`, one row per packet
and candidate, with the curator's verdict and accepted source beside it.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lhfseeds import domains as dom, structure as st             # noqa: E402
from lhfseeds.fasta import revcomp                                # noqa: E402
from lhfseeds.stage2 import read_fasta, seq_id, norm_strand      # noqa: E402

END_TOL = 20
MIN_FULL = 5
MIN_ORF_NT = 300
STOPS = {"TAA", "TAG", "TGA"}
FASTLTR_TSD = re.compile(r"_tsdl(\d+)_tsdc([\d.]+)_tsdm(\w+)$")


def orfs(seq: str) -> tuple[int, int]:
    """(number of stop-to-stop ORFs of MIN_ORF_NT or more, longest in aa), both strands."""
    n, longest = 0, 0
    for s in (seq.upper(), revcomp(seq).upper()):
        for frame in range(3):
            run = 0
            for i in range(frame, len(s) - 2, 3):
                if s[i:i + 3] in STOPS:
                    if run * 3 >= MIN_ORF_NT:
                        n += 1
                    longest = max(longest, run)
                    run = 0
                else:
                    run += 1
            if run * 3 >= MIN_ORF_NT:
                n += 1
            longest = max(longest, run)
    return n, longest


def copy_divergence(copies_fa: Path, candidate: str, blastn: str, tmp: Path) -> dict:
    """Divergence and end-to-end coverage of each copy against one candidate."""
    subj = tmp / "cand.fa"
    subj.write_text(f">cand\n{candidate}\n")
    r = subprocess.run(
        [blastn, "-task", "dc-megablast", "-query", str(copies_fa), "-subject", str(subj),
         "-dust", "no", "-evalue", "1e-10", "-strand", "both",
         "-outfmt", "6 qseqid qstart qend sstart send pident length"],
        capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(f"blastn failed: {r.stderr.strip()[:300]}")
    n = len(candidate)
    per = {}
    for line in r.stdout.splitlines():
        q, qs, qe, ss, se, pid, alen = line.split("\t")
        per.setdefault(q, []).append((int(qs), int(qe), min(int(ss), int(se)),
                                      max(int(ss), int(se)), float(pid), int(alen)))
    div, full = [], 0
    for q, hsps in per.items():
        # keep alignments that do not overlap on the copy, best first
        hsps.sort(key=lambda h: -h[5] * h[4])
        kept = []
        for h in hsps:
            if all(h[1] < k[0] or h[0] > k[1] for k in kept):
                kept.append(h)
        total = sum(h[5] for h in kept)
        div.append(100 - sum(h[4] * h[5] for h in kept) / total)
        if min(h[2] for h in kept) <= END_TOL + 1 and max(h[3] for h in kept) >= n - END_TOL:
            full += 1
    return dict(copies_aligned=len(div),
                div_median=round(float(np.median(div)), 2) if div else np.nan,
                div_q1=round(float(np.percentile(div, 25)), 2) if div else np.nan,
                copies_end_to_end=full)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--linkage", default="strict")
    ap.add_argument("--blastn", default="blastn")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    oc = cfg["orient"]
    work = Path(args.work_dir)
    lhf = Path(args.lhf or work / "lhf")
    queue = pd.read_csv(lhf / "lhf_queue.tsv", sep="\t")
    cand_tbl = pd.read_csv(work / f"candidates_{args.linkage}.tsv", sep="\t").set_index("cluster_id")
    src = pd.read_csv(lhf / "source_orientation.tsv", sep="\t").fillna("")
    structure = pd.read_csv(lhf / "structure.tsv", sep="\t").set_index("sid")
    sources = {}
    for f in sorted((work / "sources").glob("*.oriented.fa")):
        tool = f.name.split(".")[0]
        for header, seq in read_fasta(f):
            sources[(tool, header.split()[0].split("#")[0])] = seq
    dec_file = work / "curation_decisions.tsv"
    decisions = (pd.read_csv(dec_file, sep="\t", dtype=str, keep_default_na=False)
                 .set_index("sid") if dec_file.exists() else pd.DataFrame())

    rows, fasta = [], []
    with tempfile.TemporaryDirectory(prefix="lhf-score-") as tmp:
        tmp = Path(tmp)
        for qi, q in enumerate(queue.itertuples(), 1):
            pdir = Path(q.fasta).parent
            sampled = pd.read_csv(pdir / "sampled.tsv", sep="\t")
            sampled["sid"] = [seq_id(cfg["assembly"], r.chrom, int(r.start), int(r.end),
                                     norm_strand(r.strand)) for r in sampled.itertuples()]
            full = sampled[sampled.sampled_as == "full"]
            copies_set = "full-length"
            if len(full) < MIN_FULL:
                full, copies_set = sampled, "all sampled (fewer than 5 full-length)"
            wanted = set(full.sid)
            recs = [(i, s) for i, s in read_fasta(pdir / "copies.fa") if i in wanted]
            copies_fa = tmp / "copies.fa"
            copies_fa.write_text("".join(f">{i}\n{s}\n" for i, s in recs))
            seed = "".join(s for _, s in read_fasta(Path(q.fasta)))
            cands = [("LHF seed", "lhf", q.sid, seed)]
            for m in cand_tbl.loc[q.cluster, "members"].split(";"):
                tool, name = m.split(":", 1)
                if (tool, name) in sources:
                    cands.append((m, tool, name, sources[(tool, name)]))
            d = decisions.loc[q.sid] if q.sid in getattr(decisions, "index", []) else None
            for label, tool, name, seq in cands:
                n_orf, longest = orfs(seq)
                row = dict(queue_rank=q.queue_rank, cluster=q.cluster, sid=q.sid, tp=q.tp,
                           candidate=label, tool=tool, bp=len(seq),
                           bp_vs_seed=round(len(seq) / len(seed), 3),
                           copies_set=copies_set, copies_n=len(recs),
                           **copy_divergence(copies_fa, seq, args.blastn, tmp),
                           orfs_300nt=n_orf, longest_orf_aa=longest)
                tr = st.terminal_repeats(seq, args.blastn)
                row.update({k: tr[k] for k in ("ltr_len_5p", "ltr_identity", "tir_len",
                                               "tir_identity", "direct_pair_len",
                                               "direct_pair_identity")})
                if tool == "lhf" and q.sid in structure.index:
                    s = structure.loc[q.sid]
                    row.update(tsd_source="LHF search", tsd_len=s.tsd_modal_len,
                               tsd_support=s.tsd_frac_pass, tsd_control=s.tsd_frac_swapped,
                               tsd_motif=s.tsd_motif if isinstance(s.tsd_motif, str) else "")
                elif tool == "fastltr" and FASTLTR_TSD.search(name):
                    length, conf, motif = FASTLTR_TSD.search(name).groups()
                    row.update(tsd_source="fastLTR name", tsd_len=int(length),
                               tsd_support=float(conf), tsd_motif="" if motif == "none" else motif)
                row["verdict"] = d.verdict if d is not None else ""
                row["accepted_source"] = d.accepted_source if d is not None else ""
                row["is_accepted_source"] = bool(
                    d is not None and d.verdict == "accept" and d.accepted_source == label)
                fasta.append((f"x{len(rows)}", seq))
                rows.append(row)
            if qi % 10 == 0:
                print(f"  {qi}/{len(queue)} packets", file=sys.stderr)
        allfa = tmp / "all.fa"
        allfa.write_text("".join(f">{i}\n{s}\n" for i, s in fasta))
        info = dom.run_bath(allfa, tmp / "all.tbl", Path(oc["bath_bin"]).expanduser(),
                            Path(oc["profiles"]).expanduser(), cpu=int(oc.get("cpu", 8)))
        if info["returncode"] != 0:
            raise SystemExit(f"BATH failed: {info['stderr_tail'][:400]}")
        hits = dom.parse_bath_tbl(tmp / "all.tbl")
    out = pd.DataFrame(rows)
    strong = hits[hits.hmm_cov >= dom.MIN_HMM_COV].copy() if len(hits) else hits
    if len(strong):
        strong["core"] = strong.profile.map(lambda p: dom.classify_domain(p) is not None)
        core = strong[strong.core]
        best = core.groupby(["seq", "profile"]).score.max().groupby("seq")
        out["n_core"] = [int(best.count().get(f"x{i}", 0)) for i in range(len(out))]
        out["core_bits"] = [round(float(best.sum().get(f"x{i}", 0.0)), 1) for i in range(len(out))]
    out.to_csv(lhf / "candidate_scores.tsv", sep="\t", index=False)
    print(f"{len(out)} candidates for {out.sid.nunique()} packets -> {lhf / 'candidate_scores.tsv'}")


if __name__ == "__main__":
    main()
