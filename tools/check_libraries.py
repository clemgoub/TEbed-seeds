"""Check that each library consensus matches the copies annotated under its name.

    PYTHONPATH=. .venv/bin/python tools/check_libraries.py \
        --work-dir runs/norepet/GCA_951799975.1

A tool's library and its annotation are two files joined by family name. If
the names were renumbered between them, a consensus is shown and scored with
the copies of another family. EDTA's files for this assembly have that
problem (HANDOFF_edta_library_mismatch.md). This script tests every member
consensus of the queue's clusters: the TEST_HITS longest annotated intervals
carrying the family's name are fetched from the genome and aligned to the
library entry of that name with blastn (dc-megablast, E-value 1e-10).

Output: `library_vs_annotation.tsv` in the --lhf directory, one row per
member, with how many of the tested intervals align and the mean fraction of
each interval that aligns. `library_ok` is True when at least one aligns.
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
from lhfseeds.fasta import IndexedFasta                    # noqa: E402
import orient_sources as osrc                              # noqa: E402
import run_teaid_queue as rtq                              # noqa: E402

TEST_HITS = 5


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--lhf", default=None)
    ap.add_argument("--config", default="config/pipeline.yaml")
    ap.add_argument("--blastn", default="blastn")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(open(args.config))
    work = Path(args.work_dir)
    lhf = Path(args.lhf or work / "lhf")
    src = pd.read_csv(lhf / "source_orientation.tsv", sep="\t")
    src = src[src.bp.notna()]
    fa = IndexedFasta(Path(cfg["assembly_fasta"]).expanduser())
    rows = []
    with tempfile.TemporaryDirectory(prefix="lhf-libcheck-") as tmp:
        tmp = Path(tmp)
        for tool, members in src.groupby("tool"):
            lib = osrc.read_library(Path(rtq.LIBRARIES[tool]))
            bed = pd.read_csv(rtq.INPUTS / f"{tool}.bed", sep="\t", comment="#", header=None,
                              names=osrc.BED_COLS, dtype=str, keep_default_na=False)
            bed = bed[bed.name.isin(set(members.name))].copy()
            bed["len"] = bed.chromEnd.astype(int) - bed.chromStart.astype(int)
            for name, g in bed.groupby("name"):
                top = g.sort_values("len", ascending=False).head(TEST_HITS)
                q, s = tmp / "q.fa", tmp / "s.fa"
                q.write_text("".join(
                    f">h{i}\n{fa.fetch(r.chrom, int(r.chromStart), int(r.chromEnd))}\n"
                    for i, r in enumerate(top.itertuples())))
                s.write_text(f">c\n{lib[name][1]}\n")
                out = subprocess.run(
                    [args.blastn, "-task", "dc-megablast", "-query", str(q), "-subject", str(s),
                     "-dust", "no", "-evalue", "1e-10", "-outfmt", "6 qseqid length"],
                    capture_output=True, text=True).stdout
                aligned = {}
                for line in out.splitlines():
                    h, n = line.split("\t")
                    aligned[h] = aligned.get(h, 0) + int(n)
                cov = [min(1.0, aligned.get(f"h{i}", 0) / r.len)
                       for i, r in enumerate(top.itertuples())]
                rows.append(dict(tool=tool, name=name, annotated_intervals=len(g),
                                 tested=len(top), aligned=sum(c > 0 for c in cov),
                                 mean_fraction_aligned=round(sum(cov) / len(cov), 2),
                                 library_ok=any(c > 0 for c in cov)))
    fa.close()
    out = pd.DataFrame(rows)
    out.to_csv(lhf / "library_vs_annotation.tsv", sep="\t", index=False)
    state = out.apply(lambda r: "none align" if r.aligned == 0 else
                      ("all align" if r.aligned == r.tested else "some align"), axis=1)
    print(pd.crosstab(out.tool, state, margins=True).to_string())
    print(f"written to {lhf / 'library_vs_annotation.tsv'}")


if __name__ == "__main__":
    main()
