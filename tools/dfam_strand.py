"""Strand of the best known-TE hit for each sequence of a FASTA.

    ~/Documents/TE-Aid/.venv-teaid/bin/python tools/dfam_strand.py in.fa out.tsv

Run it with TE-Aid's interpreter. It calls `teaid.knowntes.search`, the search
behind the known-TE rows of a TE-Aid sheet, against Dfam's curated families.
The output has one row per sequence: `sid`, `strand` ('+', '-' or '' with no
hit), `family`, `class`, `score`. tools/orient_packets.py uses it as the last
test when a consensus has no protein domain and no 3' tail.
"""
from __future__ import annotations

import csv
import sys

from teaid import knowntes, rmblast


def main(argv):
    src, dst = argv[1], argv[2]
    cpus = int(argv[3]) if len(argv) > 3 else 8
    log = lambda m: print(f"teaid: {m}", file=sys.stderr)  # noqa: E731
    programs = rmblast.ensure(log=log)
    library = knowntes.build(programs=programs, fasta=None, log=log)
    records, name = [], None
    for line in open(src):
        if line.startswith(">"):
            name = line[1:].split()[0]
            records.append([name, []])
        elif name:
            records[-1][1].append(line.strip())
    with open(dst, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sid", "strand", "family", "class", "score"])
        for i, (sid, parts) in enumerate(records, 1):
            hits = knowntes.search("".join(parts), library, programs, cpus=cpus)
            best = hits[0] if hits else None
            w.writerow([sid, best.strand if best else "", best.name if best else "",
                        best.class_label if best else "", best.score if best else ""])
            if i % 100 == 0:
                print(f"  {i}/{len(records)}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
