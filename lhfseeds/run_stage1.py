"""Run stage 1 on the top-N candidate clusters.

    python -m lhfseeds.run_stage1 [--config ...] [--top 5] [--linkage strict]

Coordinate-only prototype: emits copies.tsv per cluster (Smitten ids,
per-member boundary claims, both merge modes side by side) and a
merge-mode comparison table. Sequence extraction waits on assembly_fasta.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from . import stage1
from .config import drop_excluded


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--work-dir", default=None)
    ap.add_argument("--linkage", default="strict")
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--cluster", type=int, action="append", default=None,
                    help="explicit cluster id(s); repeatable, overrides --top")
    ap.add_argument("--clusters-file", default=None,
                    help="TSV with a cluster_id column (tools/select_batch.py)")
    ap.add_argument("--workers", type=int, default=1,
                    help="clusters processed in parallel; each holds ~1.5 GB "
                         "for the genome-wide foreign-coverage paint")
    ap.add_argument("--shard", default=None, metavar="I/N",
                    help="internal: process only clusters where index %% N == I")
    ap.add_argument("--skip-existing", action="store_true",
                    help="skip clusters whose copies.tsv already exists")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    repo = Path(cfg["vgp_tebed_repo"]).expanduser()
    work = Path(args.work_dir or cfg["work_dir"]).expanduser() / cfg["assembly"]
    cand = pd.read_csv(work / f"candidates_{args.linkage}.tsv", sep="\t")
    cand = cand[cand.candidate].sort_values("pooled_full_len", ascending=False)
    if args.clusters_file:
        want = pd.read_csv(args.clusters_file, sep="\t").cluster_id.tolist()
    elif args.cluster:
        want = list(args.cluster)
    else:
        want = cand.head(args.top).cluster_id.tolist()
    sel = cand[cand.cluster_id.isin(want)].reset_index(drop=True)
    if args.skip_existing:
        done = {int(p.parent.name.split("_")[1])
                for p in (work / "seed_packets").glob("cluster_*/copies.tsv")}
        before = len(sel)
        sel = sel[~sel.cluster_id.isin(done)].reset_index(drop=True)
        print(f"[stage1] --skip-existing: {before - len(sel)} already built",
              file=sys.stderr)

    # Parallelism is by SHARD, not by thread: each cluster paints a
    # genome-wide coverage array, so workers are independent processes writing
    # to disjoint cluster directories. No shared state, nothing to pickle.
    if args.workers > 1 and args.shard is None:
        import subprocess
        base = [sys.executable, "-m", "lhfseeds.run_stage1",
                "--config", args.config, "--linkage", args.linkage]
        if args.work_dir:
            base += ["--work-dir", args.work_dir]
        if args.clusters_file:
            base += ["--clusters-file", args.clusters_file]
        elif args.cluster:
            for c in args.cluster:
                base += ["--cluster", str(c)]
        else:
            base += ["--top", str(args.top)]
        if args.skip_existing:
            base += ["--skip-existing"]
        procs = [subprocess.Popen(base + ["--shard", f"{i}/{args.workers}"])
                 for i in range(args.workers)]
        codes = [p.wait() for p in procs]
        bad = [i for i, c in enumerate(codes) if c != 0]
        if bad:
            sys.exit(f"[stage1] shard(s) {bad} failed with {codes}")
        print(f"[stage1] {args.workers} shards complete", file=sys.stderr)
        return

    if args.shard:
        i, n = (int(x) for x in args.shard.split("/"))
        sel = sel.iloc[i::n].reset_index(drop=True)
        tag = f"[shard {i}/{n}] "
    else:
        tag = ""
    print(f"{tag}[stage1] {int(cand.shape[0])} candidates; processing "
          f"{len(sel)} cluster(s)", file=sys.stderr)

    sz = pd.read_csv(repo / "data" / f"{cfg['assembly']}.chrom.sizes", sep="\t",
                     names=["chrom", "size"])
    chrom_sizes = dict(zip(sz.chrom, sz["size"]))
    CLUSTER_TOOLS = drop_excluded(
        ["rm2", "edta", "pantera", "fastltr", "repet"], cfg)

    comp_rows = []
    for _, crow in sel.iterrows():
        cid = int(crow.cluster_id)
        members = crow.members.split(";")
        cdir = work / "seed_packets" / f"cluster_{cid:05d}"
        cdir.mkdir(parents=True, exist_ok=True)
        cluster_fams = {tuple(m.split(":", 1)) for m in members}

        # one paint per cluster, reused for every gap check (was: per-gap rescan)
        t_probe = time.time()
        _, foreign_cov = stage1.build_foreign_probe(
            repo, CLUSTER_TOOLS, chrom_sizes, cluster_fams)
        print(f"[stage1] cluster {cid}: foreign probe painted in "
              f"{time.time()-t_probe:.0f}s", file=sys.stderr)

        # pass 1: own consensus lengths (modal), so mates can be inherited from
        hits_by_member, conslen = {}, {}
        for m in members:
            tool, fam = m.split(":", 1)
            h = stage1.member_hits(repo, tool, fam)
            if not len(h):
                continue
            hits_by_member[m] = h
            conslen[m] = stage1.consensus_length(h)
        # --- over-assembly deconvolution (PIPELINE_FINDINGS F4) ---------------
        # A member's library consensus can be several tandem units of the real
        # element collapsed into one entry: cluster 62's REPET entries are
        # 764/765 bp where rm2, pantera and edta all say 264-269. Judging those
        # copies against their own consensus makes real copies look 71%
        # truncated -- measured, 0.74% near-full-length against a cross-tool
        # ground truth of 49.5%, an under-count of ~67x.
        #
        # The discriminator is the CROSS-TOOL ratio, not the shape of the
        # coordinates. A coordinate-only detector (length commensurability plus
        # block structure) was built and calibrated against a half-integer-k
        # decoy null, which no tandem over-assembly can produce: real 70 vs
        # decoy 74.7, ratio 0.94, p = 0.72 -- no measurable specificity. So the
        # rule here uses only what the cluster provides, which is exactly what
        # the cluster is for.
        #
        # Inherit the mate length; do NOT divide by a detected k. k is not
        # identified by coordinates, and of 18 flagged families with
        # length-carrying mates only 4 had L/mate ~ k -- for the other 14 the
        # consensus was already SHORTER than their mates', so dividing would
        # have compounded the error up to 5x.
        # The rule abstains unless the reference length is SUPPORTED BY A
        # MAJORITY of the mates. Inheriting from cluster-mates can otherwise
        # inherit an over-assembly: a cluster with only two length-carrying
        # members, one of them collapsed, has a median that is already a single
        # opinion (measured counter-example: rm2 rnd-4_family-1503, a
        # sequence-verified 2,533 bp dimer with exactly one length-carrying
        # mate).
        #
        # Support is counted as "how many mates sit within mate_spread_max of
        # the median", NOT as the spread of all mates. The spread test was
        # tried first and abstained on the very cases it was meant to allow:
        # cluster 62 contains TWO over-assembled REPET entries, so each one
        # sees the other among its mates and the max/min spread is 2.9x even
        # though 3 of the 4 mates agree on ~265 bp.
        # A member is only an over-assembly if its OWN length lacks cross-tool
        # support. Grouping the measured lengths into modes and asking whether
        # the member's mode is credible (>=2 distinct tools) is the same test
        # stage 2 uses for the F13 length modes, and running a cruder rule here
        # corrupted real data: cluster 1193 is TIR:Tc1Mariner with
        # rm2:rnd-1_family-254 at 1,633 bp (3,845 of 3,879 hits agree) and
        # pantera:TcMar-Tc1_4 at 1,627 bp -- two independent tools on the same
        # length -- and both were deconvolved to 634 bp because the median of
        # their shorter mates is 634. The cluster is bimodal and the mode that
        # was destroyed was the only credible one. That family was selected,
        # built and shipped in the demo queue at 39% of its true length.
        from .stage2 import length_modes
        deconvolved, abstained = {}, {}
        ratio_min = float(cfg.get("overassembly_min_ratio", 1.8))
        spread_max = float(cfg.get("overassembly_mate_spread_max", 1.3))
        min_mode_tools = int(cfg.get("min_tools_per_mode", 2))
        lens = {m: v for m, v in conslen.items() if not np.isnan(v)}
        modes = length_modes(lens, split_ratio=2.0, min_tools=min_mode_tools)
        credible_members = {m for md in modes if md["credible"]
                            for m in md["members"]}
        for m, own in lens.items():
            others = [v for k, v in lens.items() if k != m]
            if len(others) < 2:
                continue
            mate = float(np.median(others))
            if mate <= 0 or own / mate < ratio_min:
                continue
            if m in credible_members:
                abstained[m] = dict(own=own, mate=mate, n_mates=len(others),
                                    n_agreeing=0,
                                    reason="this member's own length is a "
                                           "cross-tool supported length mode")
                print(f"[stage1] cluster {cid}: {m} is {own/mate:.2f}x its "
                      f"mates but its length is shared by >= "
                      f"{min_mode_tools} tools -- NOT an over-assembly",
                      file=sys.stderr)
                continue
            agree = [v for v in others
                     if 1 / spread_max <= v / mate <= spread_max]
            if len(agree) < 2 or len(agree) < 0.5 * len(others):
                abstained[m] = dict(own=own, mate=mate,
                                    n_mates=len(others), n_agreeing=len(agree),
                                    reason="no majority of cluster-mates agrees "
                                           "on a reference length")
                print(f"[stage1] cluster {cid}: {m} is {own/mate:.2f}x its "
                      f"mates but only {len(agree)}/{len(others)} mates agree "
                      f"on a reference -- ABSTAINING", file=sys.stderr)
                continue
            mate = float(np.median(agree))
            if own / mate >= ratio_min:
                deconvolved[m] = dict(own=own, mate=mate,
                                      n_agreeing=len(agree),
                                      ratio=round(own / mate, 3),
                                      k_implied=round(own / mate, 1))
                conslen[m] = mate
                print(f"[stage1] cluster {cid}: {m} consensus {own:.0f} bp is "
                      f"{own/mate:.2f}x its cluster-mates ({mate:.0f} bp) -- "
                      f"treating as over-assembled, using the mate length",
                      file=sys.stderr)

        mate_lookup = stage1.build_clustermate_conslen(
            repo, cluster_fams, chrom_sizes, conslen,
            weight_by_member={m: float(len(h))
                              for m, h in hits_by_member.items()})

        all_copies = []
        for m, hits in hits_by_member.items():
            tool = m.split(":", 1)[0]
            own_len = conslen[m]   # deconvolved above if over-assembled
            use_hitid = tool == "repet" and hits.hit_id.notna().any()
            for mode in (["hit_id"] if use_hitid else ["merge_always", "gap_aware"]):
                cp = stage1.merge_copies(
                    hits, mode, foreign_cov if mode == "gap_aware" else None,
                    cons_len=own_len)
                cp["member"] = m
                cp["merge_mode"] = mode
                if np.isnan(own_len):
                    # inherit per LOCUS from whichever cluster-mate covers it
                    cp["cons_len"] = [mate_lookup(r.chrom, r.start, r.end)
                                      for r in cp.itertuples()]
                    cp["cons_len_source"] = np.where(cp.cons_len.notna(),
                                                     "clustermate", "none")
                    # the runaway-chain cap could not run inside merge_copies
                    # (no length was known then); re-split now that it is
                    over = (cp.end - cp.start) > (
                        stage1.MAX_COPY_X_CONSENSUS * cp.cons_len)
                    if over.any():
                        kept, split = cp[~over.fillna(True)], cp[over.fillna(False)]
                        pieces = [kept]
                        for r in split.itertuples():
                            fs = [int(x) for x in str(r.frag_starts).split(";")]
                            fe = [int(x) for x in str(r.frag_ends).split(";")]
                            cap = stage1.MAX_COPY_X_CONSENSUS * r.cons_len
                            cur_s, cur_e, sub = [fs[0]], [fe[0]], []
                            for s, e in zip(fs[1:], fe[1:]):
                                if e - cur_s[0] > cap:
                                    sub.append((cur_s[:], cur_e[:]))
                                    cur_s, cur_e = [s], [e]
                                else:
                                    cur_s.append(s); cur_e.append(e)
                            sub.append((cur_s, cur_e))
                            for ss, ee in sub:
                                pieces.append(pd.DataFrame([dict(
                                    chrom=r.chrom, start=min(ss), end=max(ee),
                                    strand=r.strand, n_fragments=len(ss),
                                    frag_starts=";".join(map(str, ss)),
                                    frag_ends=";".join(map(str, ee)),
                                    div=r.div, cons_start=r.cons_start,
                                    cons_end=r.cons_end, member=m,
                                    merge_mode=mode, cons_len=r.cons_len,
                                    cons_len_source=r.cons_len_source)]))
                        cp = pd.concat(pieces, ignore_index=True)
                else:
                    cp["cons_len"] = own_len
                    cp["cons_len_source"] = ("deconvolved" if m in deconvolved
                                             else "bed16")
                # full-length needs per-copy consensus coords, which an
                # inheriting member does not have -- flag, do not fake
                cp["is_full"] = (
                    stage1.near_full_length(cp, own_len,
                                            span_only=m in deconvolved)
                    if not np.isnan(own_len)
                    else pd.Series(False, index=cp.index))
                cp["smitten_id"] = [stage1.smitten(cfg["assembly"], r)
                                    for r in cp.itertuples()]
                all_copies.append(cp)

        copies = pd.concat(all_copies, ignore_index=True)
        copies.to_csv(cdir / "copies.tsv", sep="\t", index=False)
        if deconvolved or abstained:
            pd.DataFrame(
                [dict(member=m, action="deconvolved", **v)
                 for m, v in deconvolved.items()]
                + [dict(member=m, action="abstained", **v)
                   for m, v in abstained.items()]
            ).to_csv(cdir / "deconvolved.tsv", sep="\t", index=False)
        for mode in ["merge_always", "gap_aware", "hit_id"]:
            sub = copies[copies.merge_mode == mode]
            if not len(sub):
                continue
            ln = sub.end - sub.start
            cl = sub.cons_len.replace(0, np.nan)
            comp_rows.append(dict(
                cluster_id=cid, mode=mode, n_copies=len(sub),
                n_full=int(sub.is_full.sum()),
                med_len=int(ln.median()), max_len=int(ln.max()),
                max_x_consensus=round(float((ln / cl).max()), 1),
                frac_over_1p5x=round(float(((ln / cl) > 1.5).mean()), 3),
                multi_frag=int((sub.n_fragments > 1).sum()),
            ))
        print(f"[stage1] cluster {cid}: {len(copies)} copy rows -> {cdir}", file=sys.stderr)

    comp = pd.DataFrame(comp_rows)
    suffix = f".shard{args.shard.replace('/', '_')}" if args.shard else ""
    comp.to_csv(work / f"merge_mode_comparison{suffix}.tsv", sep="\t", index=False)
    print(comp.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
