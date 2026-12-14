"""RM2-only baseline: the domain gate on RepeatModeler2's own consensi.

    PYTHONPATH=. .venv/bin/python tools/rm2_baseline.py \
        --work-dir runs/GCA_951799975.1 --lhf runs/GCA_951799975.1/lhf \
        --out runs/norepet/GCA_951799975.1/rm2_baseline/with_repet

Takes every cluster with a tier A model, pulls its `rm2:` members from the
RepeatModeler2 library, and runs the same BATH scan and tier rule on them.
The output table has one row per RM2 consensus, with the LHF seed built for
its cluster in the same row.

The tier rule's alignment-support test (rows and depth) is not applied to the
RM2 rows: the library gives a seed size in the header and no depth. The
`rm2_tier` column is therefore the size and domain rule alone, and
`rm2_seed_rows` carries the header's "Final Multiple Alignment Size".
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lhfseeds import domains as dom          # noqa: E402

BATH = Path("/Users/clementgoubert/Documents/BATH/opt/bin/bathsearch")
PFAM = Path("/Users/clementgoubert/Documents/TE-Aid/dev-data/protein-cache/"
            "07532cf00f976128/pfam.bhmm")
LIBRARY = Path("libs/GCA_951799975.1-families.fa")


def read_library(path: Path) -> dict:
    """name -> (class, seed rows, sequence) from a RepeatModeler2 library."""
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            head = line[1:].strip()
            name, _, cls = head.split()[0].partition("#")
            m = re.search(r"Final Multiple Alignment Size = (\d+)", head)
            out[name] = [cls, int(m.group(1)) if m else None, []]
        elif name:
            out[name][2].append(line.strip())
    return {k: (c, n, "".join(s)) for k, (c, n, s) in out.items()}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", required=True, help="directory with lhf_tiers.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--library", default=str(LIBRARY))
    ap.add_argument("--linkage", default="strict")
    ap.add_argument("--mode", default="gap_aware")
    ap.add_argument("--bath", default=str(BATH))
    ap.add_argument("--profiles", default=str(PFAM))
    ap.add_argument("--cpu", type=int, default=8)
    args = ap.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tiers = pd.read_csv(Path(args.lhf) / "lhf_tiers.tsv", sep="\t")
    tier_a = tiers[tiers.tier.str.startswith("A")]
    cand = pd.read_csv(Path(args.work_dir) / f"candidates_{args.linkage}.tsv",
                       sep="\t").set_index("cluster_id")
    lib = read_library(Path(args.library))

    rows, missing = [], []
    for cid in sorted(tier_a.cluster.unique()):
        # the LHF seed to compare with: the longest tier A model of the cluster
        # in the queue's pooling mode, else in the other mode
        mine = tier_a[tier_a.cluster == cid]
        pick = mine[mine["mode"] == args.mode]
        seed = (pick if len(pick) else mine).sort_values("bp").iloc[-1]
        for member in cand.loc[cid, "members"].split(";"):
            tool, fam = member.split(":", 1)
            if tool != "rm2":
                continue
            if fam not in lib:
                missing.append(member)
                continue
            cls, seed_rows, seq = lib[fam]
            rows.append(dict(cluster=cid, rm2_family=fam, rm2_class=cls,
                             rm2_bp=len(seq), rm2_seed_rows=seed_rows,
                             sid=f"c{cid:05d}__{fam}", seq=seq,
                             lhf_sid=seed.sid, lhf_bp=int(seed.bp),
                             lhf_order=seed.order,
                             lhf_n_core=int(seed.n_core),
                             lhf_pass=bool(seed.get("lhf_pass", False))))
    d = pd.DataFrame(rows)
    if missing:
        print(f"not in the library: {missing}")
    fa = out / "rm2_members.fa"
    with open(fa, "w") as fh:
        for r in d.itertuples():
            fh.write(f">{r.sid}\n{r.seq}\n")
    info = dom.run_bath(fa, out / "domains.tbl", Path(args.bath),
                        Path(args.profiles), cpu=args.cpu)
    if info["returncode"] != 0:
        raise SystemExit(f"BATH failed: {info['stderr_tail'][:400]}")
    summ = dom.summarise_domains(dom.parse_bath_tbl(out / "domains.tbl"))
    d = d.drop(columns="seq").merge(summ, left_on="sid", right_on="seq",
                                    how="left").drop(columns="seq")
    for c in ("n_dom", "n_core"):
        d[c] = d[c].fillna(0).astype(int)
    d["core_domains"] = d.core_domains.fillna("")
    d["catalytic"] = d.catalytic.eq(True)
    d["order"] = [dom.order_of(None, c) for c in d.rm2_class]
    d["bp"] = d.rm2_bp
    # a library entry has no alignment depth: give it the minimum that passes
    # the support test, so the tier reflects size and domains only
    d["aln_rows"], d["median_depth"] = dom.MIN_ALN_ROWS, dom.MIN_DEPTH
    d["rm2_tier"] = [dom.assign_tier(r) for _, r in d.iterrows()]
    d["rm2_strength_cut"] = (d.rm2_tier.str.startswith("A") & d.catalytic
                             & (d.best_core_score.fillna(0) >= dom.MIN_CORE_BITS))
    d["bp_ratio_rm2_over_lhf"] = (d.rm2_bp / d.lhf_bp).round(3)
    keep = ["cluster", "rm2_family", "rm2_class", "order", "rm2_bp",
            "rm2_seed_rows", "n_core", "core_domains", "catalytic",
            "best_core_score", "rm2_tier", "rm2_strength_cut", "lhf_sid",
            "lhf_order", "lhf_bp", "lhf_n_core", "lhf_pass",
            "bp_ratio_rm2_over_lhf"]
    d[keep].to_csv(out / "rm2_baseline.tsv", sep="\t", index=False)

    best = d.sort_values("rm2_tier").groupby("cluster").first()
    n_clusters = tier_a.cluster.nunique()
    print(f"tier A clusters: {n_clusters}; with an rm2 member: {d.cluster.nunique()}; "
          f"rm2 consensi scored: {len(d)}")
    print(f"rm2 consensi in tier A (size + domain): {d.rm2_tier.str.startswith('A').sum()}; "
          f"also past the strength cut: {int(d.rm2_strength_cut.sum())}")
    print(f"clusters where at least one rm2 member is tier A: "
          f"{best.rm2_tier.str.startswith('A').sum()}; past the strength cut: "
          f"{d.groupby('cluster').rm2_strength_cut.any().sum()}")
    print("rm2 tier counts:\n" + d.rm2_tier.str[0].value_counts().sort_index().to_string())
    print(f"written to {out}/rm2_baseline.tsv")


if __name__ == "__main__":
    main()
