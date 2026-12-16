"""Put the tools' own consensi on their coding strand, with their annotation.

    PYTHONPATH=. .venv/bin/python tools/orient_sources.py \
        --work-dir runs/norepet/GCA_951799975.1 --config config/pipeline.norepet.yaml

A curator compares the rebuilt seed with each member consensus of its cluster.
A tool writes its consensus on either strand, so a good source can read
backwards. This script runs the tests of lhfseeds/orient.py on every member
consensus of the queue's clusters: protein domains, then an A tail at the 3'
end of the member's copies, then the strand of the best known-TE hit.

Nothing is edited in place. For each tool it writes, under <work-dir>/sources:

  <tool>.oriented.fa    the member consensi, reverse-complemented where the
                        tests say minus
  <tool>.oriented.bed   the BED16 rows of those families; for a flipped family
                        the strand is swapped and the consensus coordinates
                        (columns 13 to 15) are mirrored

and `source_orientation.tsv` in the --lhf directory, one row per member.
tools/run_teaid_queue.py --sources draws the member sheets from these files.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lhfseeds import domains as dom, orient, structure as st     # noqa: E402
from lhfseeds.fasta import revcomp                                # noqa: E402
import run_teaid_queue as rtq                                     # noqa: E402
import structure_evidence as sev                                  # noqa: E402

BED_COLS = ["chrom", "chromStart", "chromEnd", "name", "score", "strand", "SW_score",
            "perc_div", "perc_del", "perc_ins", "query_left", "repeat_class_family",
            "repeat_start", "repeat_end", "repeat_left", "hit_id"]


def read_library(path: Path) -> dict:
    """bare name -> (header line without '>', sequence)."""
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0].split("#")[0]
            out[name] = [line[1:].strip(), []]
        elif name:
            out[name][1].append(line.strip())
    return {k: (h, "".join(s)) for k, (h, s) in out.items()}


def mirror_bed(rows: pd.DataFrame, flipped: set) -> pd.DataFrame:
    """BED16 rows with strand and consensus coordinates mirrored for `flipped` families.

    For a hit on a consensus of length L = repeat_end + repeat_left, the same
    hit on the reverse-complemented consensus starts at repeat_left + 1, ends
    at L - repeat_start + 1 and leaves repeat_start - 1 bases. Rows without
    consensus coordinates (EDTA) only change strand.
    """
    r = rows.copy()
    m = r.name.isin(flipped)
    r.loc[m, "strand"] = r.loc[m, "strand"].map({"+": "-", "-": "+"}).fillna(r.loc[m, "strand"])
    s = pd.to_numeric(r.repeat_start, errors="coerce")
    e = pd.to_numeric(r.repeat_end, errors="coerce")
    left = pd.to_numeric(r.repeat_left, errors="coerce")
    ok = m & s.notna() & e.notna() & left.notna()
    r.loc[ok, "repeat_start"] = (left[ok] + 1).astype(int).astype(str)
    r.loc[ok, "repeat_end"] = (e[ok] + left[ok] - s[ok] + 1).astype(int).astype(str)
    r.loc[ok, "repeat_left"] = (s[ok] - 1).astype(int).astype(str)
    return r


def member_tail(work: Path, assembly: str, cluster: int, member: str) -> dict | None:
    """Tail evidence for one member from the copies its packets sampled."""
    a = t = n3 = n5 = 0
    for pj in sorted((work / "seed_packets" / f"cluster_{cluster:05d}" / "gap_aware")
                     .glob("**/packet.json")):
        if not (pj.parent / "sampled.tsv").exists():     # parent of a multi-model packet
            continue
        sampled, triples = sev.packet_copies(pj.parent, assembly)
        s = sampled[(sampled.member == member) & sampled.cons_start.notna()
                    & sampled.cons_end.notna()]
        for r in s.itertuples():
            if r.sid not in triples:
                continue
            tails = st.tail_for_copy(*triples[r.sid])
            if r.cons_end >= r.cons_len - st.END_TOL:
                n3 += 1
                a += tails["tail_a_3p"] > 0
            if r.cons_start <= st.END_TOL + 1:
                n5 += 1
                t += tails["tail_t_5p"] > 0
    if not (n3 or n5):
        return None
    return orient.decide_tail(dict(rows_3p=n3, a_tail_share=a / n3 if n3 else 0.0,
                                   rows_5p=n5, t_tail_share=t / n5 if n5 else 0.0))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    ap.add_argument("--queue", default=None, help="default <lhf>/lhf_queue.tsv")
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--linkage", default="strict")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    oc = cfg["orient"]
    work = Path(args.work_dir)
    lhf = Path(args.lhf or work / "lhf")
    out_dir = work / "sources"
    out_dir.mkdir(parents=True, exist_ok=True)
    queue = pd.read_csv(args.queue or lhf / "lhf_queue.tsv", sep="\t")
    cand = pd.read_csv(work / f"candidates_{args.linkage}.tsv", sep="\t").set_index("cluster_id")
    members = pd.DataFrame(
        [(int(c), *m.split(":", 1)) for c in dict.fromkeys(queue.cluster)
         for m in cand.loc[c, "members"].split(";")], columns=["cluster", "tool", "name"])
    members = members.drop_duplicates(["tool", "name"]).reset_index(drop=True)

    libs = {t: read_library(Path(p)) for t, p in rtq.LIBRARIES.items()
            if t in set(members.tool)}
    members["in_library"] = [n in libs.get(t, {}) for t, n in zip(members.tool, members.name)]
    todo = members[members.in_library].reset_index(drop=True)
    rows = []
    with tempfile.TemporaryDirectory(prefix="lhf-sources-") as tmp:
        tmp = Path(tmp)
        q = tmp / "members.fa"
        with open(q, "w") as fh:
            for i, r in enumerate(todo.itertuples()):
                fh.write(f">s{i}\n{libs[r.tool][r.name][1]}\n")
        info = dom.run_bath(q, tmp / "members.tbl", Path(oc["bath_bin"]).expanduser(),
                            Path(oc["profiles"]).expanduser(), cpu=int(oc.get("cpu", 8)))
        if info["returncode"] != 0:
            raise SystemExit(f"BATH failed: {info['stderr_tail'][:400]}")
        hits = orient.hit_strands(tmp / "members.tbl")
        by_seq = dict(tuple(hits.groupby("seq")))
        decided = []
        for i, r in enumerate(todo.itertuples()):
            d = orient.decide(by_seq.get(f"s{i}", hits.iloc[0:0]))
            tail = None if d["strand"] else member_tail(
                work, cfg["assembly"], r.cluster, f"{r.tool}:{r.name}")
            decided.append([d, tail, None])
        left = [i for i, (d, tail, _) in enumerate(decided)
                if not d["strand"] and not (tail and tail["strand"])]
        if left and oc.get("known_te_python"):
            src, dst = tmp / "known.fa", tmp / "known.tsv"
            with open(src, "w") as fh:
                for i in left:
                    r = todo.iloc[i]
                    fh.write(f">k{i}\n{libs[r.tool][r['name']][1]}\n")
            script = Path(__file__).resolve().parent / "dfam_strand.py"
            run = subprocess.run([str(Path(oc["known_te_python"]).expanduser()), str(script),
                                  str(src), str(dst), str(int(oc.get("cpu", 8)))],
                                 capture_output=True, text=True)
            if run.returncode != 0:
                print(f"known-TE test failed and was skipped: {run.stderr.strip()[-300:]}",
                      file=sys.stderr)
            else:
                known = pd.read_csv(dst, sep="\t", dtype=str).fillna("").set_index("sid")
                for i in left:
                    k = known.loc[f"k{i}"]
                    decided[i][2] = dict(strand=k.strand, family=k.family,
                                         score=float(k.score) if k.score else 0.0)
        for r, (d, tail, known) in zip(todo.itertuples(), decided):
            final = orient.cascade(d, tail, known)
            rows.append(dict(cluster=r.cluster, tool=r.tool, name=r.name,
                             bp=len(libs[r.tool][r.name][1]), strand=final["strand"],
                             step=final["step"], basis=final["basis"],
                             flipped=final["strand"] == "-"))
    for r in members[~members.in_library].itertuples():
        rows.append(dict(cluster=r.cluster, tool=r.tool, name=r.name, bp=None, strand="",
                         step="none", basis="not in the tool's library", flipped=False))
    res = pd.DataFrame(rows)
    res.to_csv(lhf / "source_orientation.tsv", sep="\t", index=False)

    for tool, g in res[res.bp.notna()].groupby("tool"):
        flipped = set(g[g.flipped].name)
        with open(out_dir / f"{tool}.oriented.fa", "w") as fh:
            for n in g.name:
                header, seq = libs[tool][n]
                if n in flipped:
                    seq = revcomp(seq)
                fh.write(f">{header}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        bed = pd.read_csv(rtq.INPUTS / f"{tool}.bed", sep="\t", comment="#", header=None,
                          names=BED_COLS, dtype=str, keep_default_na=False)
        bed = bed[bed.name.isin(set(g.name))]
        mirror_bed(bed, flipped).to_csv(out_dir / f"{tool}.oriented.bed", sep="\t",
                                        header=False, index=False)
        print(f"{tool}: {len(g)} consensi, {len(flipped)} reverse-complemented, "
              f"{len(bed):,} annotation rows", file=sys.stderr)
    print(pd.crosstab([res.tool, res.step], res.strand.replace("", "undecided")).to_string())
    print(f"written to {lhf / 'source_orientation.tsv'} and {out_dir}/")


if __name__ == "__main__":
    main()
