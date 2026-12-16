"""Draw the TE-Aid sheets for a curation queue: one per seed, one per member.

    PYTHONPATH=. .venv/bin/python tools/run_teaid_queue.py \
        --work-dir runs/norepet/GCA_951799975.1 \
        --queue runs/norepet/GCA_951799975.1/lhf/lhf_queue20.tsv

The script draws each seed from its packet's Stockholm file with
`--pipeline --seed-qc`, and the member consensi in one TE-Aid batch per tool,
from the tool's BED16 annotation and its library. Output goes to <work-dir>/teaid/seeds and
<work-dir>/teaid/members/<tool>, and `teaid_runs.tsv` lists every sheet
asked for, with the file TE-Aid wrote or the reason it wrote none.

BATH must be on PATH for the protein row. TE-Aid is called as a program; this
script imports nothing from it.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

TEAID = Path("~/Documents/TE-Aid/.venv-teaid/bin/teaid").expanduser()
INPUTS = Path("~/Documents/VGP_TEbed/inputs").expanduser()
# tool id -> library that holds its consensi
LIBRARIES = {
    "rm2": "libs/GCA_951799975.1-families.fa",
    "edta": "libs/GCA_951799975.1.fa.mod.EDTA.TElib.genomeark-v2.3.2.fa",
    "pantera": "libs/GCA_951799975.1.fGobNig-pantera-pass.fa",
    "fastltr": "libs/fGobNig_all_rounds_classified.fasta",
}


def run(cmd: list[str], log: Path) -> int:
    with open(log, "w") as fh:
        fh.write(" ".join(cmd) + "\n")
        fh.flush()
        return subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT).returncode


def library_names(path: Path) -> set[str]:
    return {line[1:].split()[0].split("#")[0]
            for line in open(path) if line.startswith(">")}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--queue", required=True)
    ap.add_argument("--linkage", default="strict")
    ap.add_argument("--engine", default="refiner")
    ap.add_argument("--teaid", default=str(TEAID))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--skip-seeds", action="store_true")
    ap.add_argument("--skip-members", action="store_true")
    ap.add_argument("--sources", default=None,
                    help="directory written by tools/orient_sources.py; member sheets "
                         "are then drawn from <tool>.oriented.fa and .oriented.bed")
    args = ap.parse_args(argv)

    work = Path(args.work_dir)
    out = work / "teaid"
    queue = pd.read_csv(args.queue, sep="\t")
    cand = pd.read_csv(work / f"candidates_{args.linkage}.tsv",
                       sep="\t").set_index("cluster_id")
    env_note = "bathsearch on PATH" if any(
        (Path(p) / "bathsearch").exists()
        for p in os.environ.get("PATH", "").split(":")) else "NO bathsearch on PATH"
    print(f"[teaid] {env_note}", file=sys.stderr)
    rows = []

    # ---- seeds: one Stockholm file each
    seed_dir = out / "seeds"
    seed_dir.mkdir(parents=True, exist_ok=True)

    def seed_job(r):
        stk = Path(r.fasta).with_name(f"seed.{args.engine}.stk")
        log = seed_dir / f"{r.sid}.log"
        code = 0 if args.skip_seeds else run(
            [args.teaid, "--stk", str(stk), "--pipeline", "--seed-qc",
             "-o", str(seed_dir)], log)
        ident = next((ln.split()[2] for ln in open(stk)
                      if ln.startswith("#=GF ID")), r.sid)
        sheet = seed_dir / f"{ident}.teaid.html"
        return dict(queue_rank=r.queue_rank, cluster=r.cluster, kind="seed",
                    tool="lhf", name=r.sid, exit=code,
                    sheet=str(sheet.relative_to(out)) if sheet.exists() else "",
                    note="" if sheet.exists() else f"no sheet, see {log.name}")

    with ThreadPoolExecutor(args.jobs) as pool:
        rows += list(pool.map(seed_job, queue.itertuples()))

    # ---- members: one batch per tool
    members = [(r.queue_rank, r.cluster, *m.split(":", 1))
               for r in queue.itertuples()
               for m in cand.loc[r.cluster, "members"].split(";")]
    mem = pd.DataFrame(members, columns=["queue_rank", "cluster", "tool", "name"])
    for tool, g in mem.groupby("tool"):
        tdir = out / "members" / tool
        tdir.mkdir(parents=True, exist_ok=True)
        lib = LIBRARIES.get(tool)
        annot = INPUTS / f"{tool}.bed"
        if args.sources and (Path(args.sources) / f"{tool}.oriented.fa").exists():
            lib = str(Path(args.sources) / f"{tool}.oriented.fa")
            annot = Path(args.sources) / f"{tool}.oriented.bed"
        if lib is None:
            for m in g.itertuples():
                rows.append(dict(queue_rank=m.queue_rank, cluster=m.cluster,
                                 kind="member", tool=tool, name=m.name, exit="",
                                 sheet="", note="no library configured"))
            continue
        known = library_names(Path(lib))
        wanted = [n for n in dict.fromkeys(g.name) if n in known]
        (tdir / "families.txt").write_text("\n".join(wanted) + "\n")
        code = 0
        if wanted and not args.skip_members:
            code = run([args.teaid, "--annot", str(annot),
                        "--annot-format", "bed16", "-c", lib,
                        "--families", str(tdir / "families.txt"),
                        "-j", str(args.jobs), "-o", str(tdir)], tdir / "batch.log")
        res = {}
        if (tdir / "results.tsv").exists():
            t = pd.read_csv(tdir / "results.tsv", sep="\t", dtype=str).fillna("")
            res = {r.family: r for r in t.itertuples()}
        for m in g.itertuples():
            r = res.get(m.name)
            sheet = tdir / f"{r.stem}.teaid.html" if r is not None else None
            ok = sheet is not None and sheet.exists()
            if m.name not in known:
                note = f"not in {Path(lib).name}"
            elif ok:
                note = ""
            else:
                note = (r.slug or r.error) if r is not None else "not drawn"
            rows.append(dict(queue_rank=m.queue_rank, cluster=m.cluster,
                             kind="member", tool=tool, name=m.name,
                             exit=r.exit if r is not None else code,
                             sheet=str(sheet.relative_to(out)) if ok else "",
                             note=note))

    d = pd.DataFrame(rows).sort_values(["queue_rank", "kind", "tool", "name"],
                                       ascending=[True, False, True, True])
    d.to_csv(out / "teaid_runs.tsv", sep="\t", index=False)
    drawn = (d.sheet != "").groupby(d.kind).agg(["sum", "count"])
    print(drawn.to_string())
    print(f"written to {out}/teaid_runs.tsv")


if __name__ == "__main__":
    main()
