"""Put every built seed on the strand of its coding domains.

    PYTHONPATH=. .venv/bin/python tools/orient_packets.py \
        --work-dir runs/norepet/GCA_951799975.1 [--dry-run]

For each consensus engine, scans every packet's consensus with BATH, decides
the coding strand (lhfseeds/orient.py) and reverse-complements the seed and
the consensus of packets found on the minus strand. A packet already
processed is skipped, so the script can be run again after new packets are
built. `orientation.tsv` in the --lhf directory lists every model and engine
with the decision and what was done.

Rerun tools/lhf_queue.py, tools/structure_evidence.py and the TE-Aid sheets
afterwards: they read the consensus and the seed.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lhfseeds import domains as dom, orient              # noqa: E402
import lhf_queue                                          # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--engines", default="refiner,mafft")
    ap.add_argument("--bath", default=str(lhf_queue.BATH))
    ap.add_argument("--profiles", default=str(lhf_queue.PFAM))
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--dry-run", action="store_true",
                    help="decide and report; change no file")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    work = Path(args.work_dir)
    lhf = Path(args.lhf or work / "lhf")
    stk_bin = Path(cfg.get("stk_bin", "vendor/dfam-curator/target/release/stk")).expanduser()
    genome = Path(cfg["assembly_fasta"]).expanduser() if cfg.get("assembly_fasta") else None
    rows = []
    for engine in args.engines.split(","):
        models = lhf_queue.collect_models(work, engine)
        if not len(models):
            continue
        fa = lhf / f"orient.{engine}.fa"
        lhf_queue.write_all_consensi(models, fa)
        info = dom.run_bath(fa, lhf / f"orient.{engine}.tbl", Path(args.bath),
                            Path(args.profiles), cpu=args.cpu)
        if info["returncode"] != 0:
            raise SystemExit(f"BATH failed: {info['stderr_tail'][:400]}")
        hits = orient.hit_strands(lhf / f"orient.{engine}.tbl")
        by_seq = dict(tuple(hits.groupby("seq")))
        for i, m in enumerate(models.itertuples(), 1):
            d = orient.decide(by_seq.get(m.sid, hits.iloc[0:0]))
            row = dict(sid=m.sid, engine=engine, cluster=m.cluster, mode=m.mode,
                       order=m.order, **d)
            if args.dry_run:
                row["status"] = "dry run"
            else:
                done = orient.reorient_packet(Path(m.fasta).parent, engine, d,
                                              stk_bin, genome)
                row.update({k: done.get(k) for k in
                            ("status", "lint_errors", "lint_coord_warnings")})
            rows.append(row)
            if i % 200 == 0:
                print(f"  {engine}: {i}/{len(models)}", file=sys.stderr)
    out = pd.DataFrame(rows)
    out.to_csv(lhf / ("orientation.dry_run.tsv" if args.dry_run else "orientation.tsv"),
               sep="\t", index=False)
    print(pd.crosstab([out.engine, out.strand.replace("", "none")], out.status).to_string())
    mixed = out[out.basis.str.startswith("domains on both")]
    print(f"domains on both strands: {len(mixed)} model-engine pairs")
    if "lint_errors" in out:
        bad = out[(out.lint_errors.fillna(0) > 0) | (out.lint_coord_warnings.fillna(0) > 0)]
        print(f"flipped seeds with a lint error or coordinate warning: {len(bad)}")


if __name__ == "__main__":
    main()
