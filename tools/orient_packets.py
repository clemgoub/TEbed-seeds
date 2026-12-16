"""Put built seeds on their coding strand, for a whole run directory.

    PYTHONPATH=. .venv/bin/python tools/orient_packets.py \
        --work-dir runs/norepet/GCA_951799975.1 --config config/pipeline.norepet.yaml

Stage 2 does this for the packets it builds when `orient.enabled` is set in
the config. This script applies the same step to packets built before that,
or again after the tests in lhfseeds/orient.py have changed. A packet already
decided is skipped. `orientation.tsv` in the --lhf directory lists what was
looked at in this run; `packet.json` holds each packet's decision.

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
from lhfseeds import orient                               # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--dry-run", action="store_true",
                    help="decide and report; change no file")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    if not (cfg.get("orient") or {}).get("bath_bin"):
        raise SystemExit("the config has no `orient` section with bath_bin and profiles")
    work = Path(args.work_dir)
    lhf = Path(args.lhf or work / "lhf")
    out = orient.orient_packets(work, cfg, dry_run=args.dry_run,
                                log=lambda m: print(m, file=sys.stderr))
    name = "orientation.dry_run.tsv" if args.dry_run else "orientation.tsv"
    if not len(out):
        print("nothing to look at: every packet is already decided")
        return
    old = lhf / name
    if old.exists() and not args.dry_run:
        prev = pd.read_csv(old, sep="\t")
        keys = set(zip(out.sid, out.engine))
        prev = prev[[k not in keys for k in zip(prev.sid, prev.engine)]]
        out = pd.concat([prev, out], ignore_index=True)
    out.to_csv(lhf / name, sep="\t", index=False)
    new = out.tail(len(out))
    print(pd.crosstab([new.engine, new.step.fillna("domains")],
                      new.strand.fillna("").replace("", "undecided")).to_string())
    if "lint_errors" in out:
        bad = out[(out.lint_errors.fillna(0) > 0) | (out.lint_coord_warnings.fillna(0) > 0)]
        print(f"flipped seeds with a lint error or coordinate warning: {len(bad)}")
    print(f"written to {lhf / name}")


if __name__ == "__main__":
    main()
