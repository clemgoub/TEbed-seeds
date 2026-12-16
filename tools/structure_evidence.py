"""Structural evidence columns for every built model, and the non-autonomous queue.

    PYTHONPATH=. .venv/bin/python tools/structure_evidence.py \
        --work-dir runs/norepet/GCA_951799975.1 --lhf runs/norepet/GCA_951799975.1/lhf

Reads `lhf_tiers.tsv` (tools/lhf_queue.py) and each model's packet files.
Writes, in the --lhf directory:

  structure.tsv            one row per model of the chosen pooling mode: TSD,
                           tail, terminal-repeat, flank and copy-end columns
  nonautonomous_queue.tsv  tier E and F models ranked on that evidence; the
                           models keep their tier

The rules and their sources are in lhfseeds/structure.py and docs/CREDITS.md.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lhfseeds import structure as st                      # noqa: E402
from lhfseeds.stage2 import read_fasta, seq_id, norm_strand  # noqa: E402


def packet_copies(pdir: Path, assembly: str):
    """(sampled table with a `sid` column, {sid: (left flank, element, right flank)})."""
    sampled = pd.read_csv(pdir / "sampled.tsv", sep="\t")
    sampled["sid"] = [seq_id(assembly, r.chrom, int(r.start), int(r.end),
                             norm_strand(r.strand)) for r in sampled.itertuples()]
    plain = dict(read_fasta(pdir / "copies.fa"))
    flanked = dict(read_fasta(pdir / "copies.flanked.fa"))
    triples = {}
    for sid, element in plain.items():
        if sid not in flanked:
            continue
        flanks = st.split_flanks(element, flanked[sid])
        if flanks:
            triples[sid] = (flanks[0], element.upper(), flanks[1])
    return sampled, triples


def model_evidence(row, assembly: str, blastn: str) -> dict:
    pdir = Path(row.fasta).parent
    consensus = "".join(s for _, s in read_fasta(Path(row.fasta)))
    out = dict(sid=row.sid)
    sampled, triples = packet_copies(pdir, assembly)
    bp = int(row.bp)

    def pick(rows):
        return [triples[s] for s in dict.fromkeys(rows.sid) if s in triples]

    near = sampled[sampled.cons_start.notna() & sampled.cons_end.notna()
                   & ((sampled.cons_len - bp).abs() <= st.LEN_TOL * bp)]
    both = pick(st.junction_copies(sampled, bp))
    three = pick(near[near.cons_end >= near.cons_len - st.END_TOL])
    five = pick(near[near.cons_start <= st.END_TOL + 1])
    out.update(st.family_tsd(both))
    out.update(st.family_tail(three, five))
    out.update(st.family_flanks(both))
    out.update(st.end_support(sampled, bp))
    out.update(st.terminal_repeats(consensus, blastn))
    out["cons_tail_len"] = st.consensus_tail(consensus)
    out["sine_pattern"] = st.sine_pattern(consensus)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", required=True)
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--mode", default="gap_aware")
    ap.add_argument("--blastn", default="blastn")
    args = ap.parse_args(argv)

    assembly = yaml.safe_load(open(args.config))["assembly"]
    lhf = Path(args.lhf)
    tiers = pd.read_csv(lhf / "lhf_tiers.tsv", sep="\t")
    models = tiers[tiers["mode"] == args.mode].reset_index(drop=True)
    rows, failed = [], []
    for i, r in enumerate(models.itertuples(), 1):
        try:
            rows.append(model_evidence(r, assembly, args.blastn))
        except Exception as exc:                         # one bad packet must not stop the run
            failed.append((r.sid, repr(exc)[:200]))
        if i % 25 == 0:
            print(f"  {i}/{len(models)}", file=sys.stderr)
    ev = pd.DataFrame(rows)
    d = models.merge(ev, on="sid", how="left")
    calls = pd.DataFrame([st.nonautonomous_call(r) for _, r in d.fillna(
        {"ltr_len_5p": 0, "tir_len": 0, "tsd_n_pass": 0, "tsd_frac_pass": 0,
         "cons_tail_len": 0, "sine_pattern": ""}).iterrows()])
    d = pd.concat([d, calls], axis=1)
    d.to_csv(lhf / "structure.tsv", sep="\t", index=False)

    na = d[d.tier.str[0].isin(["E", "F"])].sort_values(
        ["struct_score", "n_full", "bp"], ascending=[False, False, False]).copy()
    na.insert(0, "na_rank", range(1, len(na) + 1))
    na.to_csv(lhf / "nonautonomous_queue.tsv", sep="\t", index=False)

    print(f"models: {len(d)}  failed: {len(failed)}")
    for sid, why in failed:
        print(f"  FAILED {sid}: {why}")
    print(f"written to {lhf}/structure.tsv and nonautonomous_queue.tsv ({len(na)} models)")


if __name__ == "__main__":
    main()
