"""Best known-TE hit for each queue consensus, with TE-Aid's own search.

    ~/Documents/TE-Aid/.venv-teaid/bin/python tools/dfam_hits.py \
        --queue runs/norepet/GCA_951799975.1/lhf/lhf_queue.tsv \
        --out runs/norepet/GCA_951799975.1/lhf/dfam_hits.tsv

Run it with TE-Aid's interpreter: it calls `teaid.knowntes.search`, the
function behind the known-TE rows of a sheet, so the table and the sheets come
from the same rmblastn settings and the same library (Dfam's curated families
unless --known-tes names a FASTA). TE-Aid draws these hits on the sheet and
writes them to no file, so this script runs the search again.

The best hit is the highest-scoring alignment. `dfam_identity` is 100 minus
its percent substitutions. `dfam_cov_best_hit` is the fraction of the
consensus inside that alignment, and `dfam_cov_family` the fraction covered by
all alignments to the same family. The queue reports these columns and
filters nothing on them.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from teaid import knowntes, rmblast


def read_fasta(path: str) -> str:
    return "".join(ln.strip() for ln in open(path) if not ln.startswith(">"))


def union_bp(spans) -> int:
    total, end = 0, -1
    for s, e in sorted(spans):
        if e > end:
            total += e - max(s, end)
            end = e
    return total


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--queue", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--known-tes", default=None)
    ap.add_argument("--cpus", type=int, default=8)
    args = ap.parse_args(argv)

    log = lambda m: print(f"teaid: {m}", file=sys.stderr)  # noqa: E731
    programs = rmblast.ensure(log=log)
    library = knowntes.build(programs=programs, fasta=args.known_tes, log=log)
    print(f"library: {library.label} ({library.families:,} families)", file=sys.stderr)

    cols = ["sid", "dfam_family", "dfam_class", "dfam_identity", "dfam_cov_best_hit",
            "dfam_cov_family", "dfam_family_cov_of_itself", "dfam_n_hits",
            "dfam_n_families", "dfam_library"]
    with open(args.queue) as fh, open(args.out, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in csv.DictReader(fh, delimiter="\t"):
            seq = read_fasta(r["fasta"])
            hits = knowntes.search(seq, library, programs, cpus=args.cpus)
            row = dict(sid=r["sid"], dfam_family="none", dfam_n_hits=len(hits),
                       dfam_n_families=len({h.name for h in hits}),
                       dfam_library=library.label)
            if hits:
                best = hits[0]
                same = [h for h in hits if h.name == best.name]
                row.update(
                    dfam_family=best.name, dfam_class=best.class_label,
                    dfam_identity=round(100 - best.divergence, 1),
                    dfam_cov_best_hit=round((best.end - best.start) / len(seq), 3),
                    dfam_cov_family=round(
                        union_bp((h.start, h.end) for h in same) / len(seq), 3),
                    dfam_family_cov_of_itself=round(
                        union_bp((h.te_start - 1, h.te_end) for h in same)
                        / best.te_length, 3))
            w.writerow(row)
            print(f"{r['sid']}: {row['dfam_family']}", file=sys.stderr)


if __name__ == "__main__":
    main()
