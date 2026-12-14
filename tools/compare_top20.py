"""Set each packet of an old top-20 queue beside its counterpart in a new run.

    PYTHONPATH=. .venv/bin/python tools/compare_top20.py \
        --old-queue lhf_queue20.tsv --new-lhf runs/norepet/GCA_951799975.1/lhf \
        --fate runs/norepet/GCA_951799975.1/cluster_fate_vs_with_repet.tsv \
        --old-candidates runs/GCA_951799975.1/candidates_strict.tsv \
        --new-candidates runs/norepet/GCA_951799975.1/candidates_strict.tsv \
        --out runs/norepet/GCA_951799975.1/lhf/top20_old_vs_new.tsv

A cluster can split, so one old packet may have several rows. Within each new
cluster the counterpart is the model of the same pooling mode whose consensus
length is closest to the old one.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def tools_of(members: str) -> str:
    return ",".join(sorted({m.split(":")[0] for m in members.split(";")}))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-queue", required=True)
    ap.add_argument("--new-lhf", required=True)
    ap.add_argument("--fate", required=True)
    ap.add_argument("--old-candidates", required=True)
    ap.add_argument("--new-candidates", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    old = pd.read_csv(args.old_queue, sep="\t")
    tiers = pd.read_csv(Path(args.new_lhf) / "lhf_tiers.tsv", sep="\t")
    queue = pd.read_csv(Path(args.new_lhf) / "lhf_queue.tsv", sep="\t")
    head = pd.read_csv(Path(args.new_lhf) / "lhf_queue20.tsv", sep="\t")
    fate = pd.read_csv(args.fate, sep="\t").set_index("cluster_id")
    oc = pd.read_csv(args.old_candidates, sep="\t").set_index("cluster_id")
    nc = pd.read_csv(args.new_candidates, sep="\t").set_index("cluster_id")
    rank_all = dict(zip(queue.sid, queue.queue_rank))
    rank_head = dict(zip(head.sid, head.queue_rank))

    rows = []
    for o in old.itertuples():
        f = fate.loc[o.cluster]
        base = dict(old_rank=o.queue_rank, old_cluster=o.cluster, old_sid=o.sid,
                    old_class=o.tp, old_bp=o.bp, old_aln_rows=o.aln_rows,
                    old_tier=o.tier[0], old_tools=tools_of(oc.loc[o.cluster, "members"]),
                    fate=f.fate)
        new_ids = [int(x) for x in str(f.new_clusters).split(";")
                   if x and x != "nan"]
        if not new_ids:
            rows.append(base | dict(note="no new cluster"))
            continue
        for cid in new_ids:
            t = tiers[(tiers.cluster == cid) & (tiers["mode"] == o.mode)]
            if not len(t):
                rows.append(base | dict(new_cluster=cid,
                                        new_tools=tools_of(nc.loc[cid, "members"]),
                                        note="not a candidate" if not nc.loc[cid, "candidate"]
                                        else "no model built"))
                continue
            n = t.iloc[(t.bp - o.bp).abs().argsort().iloc[0]]
            rows.append(base | dict(
                new_cluster=cid, new_sid=n.sid, new_class=n.tp, new_bp=int(n.bp),
                new_aln_rows=int(n.aln_rows), new_tier=n.tier[0],
                new_tools=tools_of(nc.loc[cid, "members"]),
                new_lhf_pass=bool(n.lhf_pass),
                new_rank_uncapped=rank_all.get(n.sid),
                new_rank_top20=rank_head.get(n.sid),
                bp_diff=int(n.bp) - int(o.bp),
                aln_rows_diff=int(n.aln_rows) - int(o.aln_rows)))
    d = pd.DataFrame(rows)
    for c in ("new_cluster", "new_bp", "new_aln_rows", "new_rank_uncapped",
              "new_rank_top20", "bp_diff", "aln_rows_diff"):
        if c in d:
            d[c] = d[c].astype("Int64")
    d.to_csv(args.out, sep="\t", index=False)
    print(d.to_string(index=False))


if __name__ == "__main__":
    main()
