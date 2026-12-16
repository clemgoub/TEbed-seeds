"""Build the curation index page and the empty decisions file for a queue.

    PYTHONPATH=. .venv/bin/python tools/build_curation_index.py \
        --work-dir runs/norepet/GCA_951799975.1 \
        --queue runs/norepet/GCA_951799975.1/lhf/lhf_queue20.tsv

Reads the queue, `lhf/dfam_hits.tsv` (tools/dfam_hits.py) and
`teaid/teaid_runs.tsv` (tools/run_teaid_queue.py). Writes, in <work-dir>:

  curation_queue.tsv      the queue with the Dfam columns and the tool list
  curation_index.html     one row per packet, linking the TE-Aid sheets
  curation_decisions.tsv  one row per packet with empty columns for the
                          curator. A rebuild keeps every existing row as it
                          is and appends rows for packets that are new

The page is static: it links sheets and shows the table, and has no editor.
"""
from __future__ import annotations

import argparse
import html
from pathlib import Path

import pandas as pd

DECISION_COLS = ["verdict", "curator_class", "accepted_source", "minutes",
                 "rejection_reason", "notes"]

STYLE = """
:root { --ink:#14140f; --ink2:#55544c; --bg:#faf9f5; --card:#fff; --rule:#e3e1d7; --link:#1a5fb4; }
@media (prefers-color-scheme: dark) { :root {
  --ink:#f2f1ea; --ink2:#b6b4a8; --bg:#14140f; --card:#1c1c16; --rule:#33322a; --link:#8ab4f8; } }
body { margin:0; background:var(--bg); color:var(--ink);
  font:14px/1.5 ui-sans-serif, system-ui, -apple-system, "Segoe UI", sans-serif; }
.wrap { max-width:1500px; margin:0 auto; padding:28px 16px 60px; }
h1 { font-size:22px; margin:0 0 4px; }
p.sub { color:var(--ink2); margin:0 0 18px; max-width:100ch; }
.scroll { overflow-x:auto; border:1px solid var(--rule); border-radius:8px; background:var(--card); }
table { border-collapse:collapse; width:100%; font-variant-numeric:tabular-nums; }
th, td { padding:7px 10px; border-bottom:1px solid var(--rule); text-align:left; vertical-align:top; }
th { font-size:12px; color:var(--ink2); white-space:nowrap; position:sticky; top:0; background:var(--card); }
td.num { text-align:right; white-space:nowrap; }
a { color:var(--link); text-decoration:none; } a:hover { text-decoration:underline; }
.members a, .members span { display:block; white-space:nowrap; }
.tool { color:var(--ink2); font-size:12px; }
.none { color:var(--ink2); }
.small { font-size:12px; color:var(--ink2); }
"""


def esc(x) -> str:
    return html.escape("" if pd.isna(x) else str(x))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--queue", required=True)
    ap.add_argument("--linkage", default="strict")
    ap.add_argument("--title", default=None)
    args = ap.parse_args(argv)

    work = Path(args.work_dir)
    q = pd.read_csv(args.queue, sep="\t")
    cand = pd.read_csv(work / f"candidates_{args.linkage}.tsv",
                       sep="\t").set_index("cluster_id")
    q["tools"] = [",".join(sorted({m.split(":")[0] for m in
                                   cand.loc[c, "members"].split(";")}))
                  for c in q.cluster]
    dfam_file = work / "lhf" / "dfam_hits.tsv"
    if dfam_file.exists():
        q = q.merge(pd.read_csv(dfam_file, sep="\t"), on="sid", how="left")
    else:
        q["dfam_family"] = "not run"
    struct_file = work / "lhf" / "structure.tsv"
    has_struct = struct_file.exists()
    if has_struct:
        keep = ["sid", "tsd_n_tested", "tsd_n_pass", "tsd_frac_pass",
                "tsd_frac_swapped", "tsd_modal_len", "tsd_frac_modal",
                "tsd_similarity", "tsd_example", "ta_flank_frac", "ltr_len_5p",
                "ltr_len_3p", "ltr_identity", "tir_len", "tir_identity",
                "tsd_motif", "direct_pair_len", "direct_pair_identity",
                "direct_pair_offset_5p", "direct_pair_offset_3p",
                "inverted_pair_len", "inverted_pair_identity",
                "inverted_pair_offset_5p", "inverted_pair_offset_3p",
                "tail_n_3p", "tail_a_3p_frac", "tail_t_5p_frac", "cons_tail_len",
                "sine_pattern", "reach_5p_frac", "reach_3p_frac", "trunc_5p_frac",
                "simple_flank_frac"]
        q = q.merge(pd.read_csv(struct_file, sep="\t")[keep], on="sid", how="left")
    orient_file = work / "lhf" / "orientation.tsv"
    q["orientation_note"] = ""
    if orient_file.exists():
        o = pd.read_csv(orient_file, sep="\t", dtype=str).fillna("")
        o = o[o.engine == "refiner"].set_index("sid")
        q["orientation_note"] = [
            "" if s not in o.index else
            "no domain hit: strand not checked" if o.loc[s, "strand"] == "" else
            ("reverse-complemented to the coding strand" if o.loc[s, "status"] == "flipped"
             else "on the coding strand")
            + ("" if o.loc[s, "basis"] == "all domains" else f" ({o.loc[s, 'basis']})")
            for s in q.sid]
    runs_file = work / "teaid" / "teaid_runs.tsv"
    runs = (pd.read_csv(runs_file, sep="\t", dtype=str).fillna("")
            if runs_file.exists() else pd.DataFrame(
                columns=["cluster", "kind", "tool", "name", "sheet", "note"]))
    q.to_csv(work / "curation_queue.tsv", sep="\t", index=False)

    body = []
    for r in q.itertuples():
        mine = runs[runs.cluster == str(r.cluster)]
        seed = mine[mine.kind == "seed"]
        seed_cell = (f'<a href="teaid/{esc(seed.sheet.iloc[0])}">seed sheet</a>'
                     if len(seed) and seed.sheet.iloc[0] else
                     '<span class="none">no seed sheet</span>')
        mem_cells = []
        for m in mine[mine.kind == "member"].itertuples():
            label = f'<span class="tool">{esc(m.tool)}</span> {esc(m.name)}'
            mem_cells.append(f'<a href="teaid/{esc(m.sheet)}">{label}</a>' if m.sheet
                             else f'<span class="none">{label} ({esc(m.note)})</span>')
        fam = getattr(r, "dfam_family", "not run")
        if pd.isna(fam) or fam in ("none", "not run"):
            dfam = f'<span class="none">{esc(fam) or "none"}</span>'
        else:
            dfam = (f'{esc(fam)}<br><span class="small">{esc(r.dfam_class)} · '
                    f'{r.dfam_identity:.1f}% id · best hit covers '
                    f'{100 * r.dfam_cov_best_hit:.0f}% · family covers '
                    f'{100 * r.dfam_cov_family:.0f}%</span>')
        struct = '<span class="none">not run</span>'
        if has_struct:
            bits = []
            if r.ltr_len_5p > 0:
                bits.append(f"LTR {int(r.ltr_len_5p)}/{int(r.ltr_len_3p)} bp, "
                            f"{r.ltr_identity:.0f}% id")
            if r.tir_len > 0:
                bits.append(f"TIR {int(r.tir_len)} bp, {r.tir_identity:.0f}% id")
            if r.ltr_len_5p == 0 and r.direct_pair_len > 0:
                bits.append(
                    f"direct pair {int(r.direct_pair_len)} bp, "
                    f"{r.direct_pair_identity:.0f}% id, {int(r.direct_pair_offset_5p)} "
                    f"and {int(r.direct_pair_offset_3p)} bp from the ends "
                    f"(fails the strict LTR rule)")
            if r.tir_len == 0 and r.inverted_pair_len > 0:
                bits.append(
                    f"inverted pair {int(r.inverted_pair_len)} bp, "
                    f"{r.inverted_pair_identity:.0f}% id, {int(r.inverted_pair_offset_5p)} "
                    f"and {int(r.inverted_pair_offset_3p)} bp from the ends")
            if not bits:
                bits.append("no terminal repeat pair found")
            if r.tsd_n_tested > 0:
                tsd = (f"TSD: {int(r.tsd_n_pass)} of {int(r.tsd_n_tested)} copies pass "
                       f"(swapped control {100 * r.tsd_frac_swapped:.0f}%)"
                       if pd.notna(r.tsd_frac_swapped) else
                       f"TSD: {int(r.tsd_n_pass)} of {int(r.tsd_n_tested)} copies pass")
                if r.tsd_n_pass > 0:
                    tsd += (f"; length {int(r.tsd_modal_len)} bp in "
                            f"{100 * r.tsd_frac_modal:.0f}% of them")
                    motif = r.tsd_motif if isinstance(r.tsd_motif, str) else ""
                    tsd += f"; motif {motif}" if motif else "; no shared motif"
                if pd.notna(r.ta_flank_frac) and r.ta_flank_frac >= 0.3:
                    tsd += f"; TA on both sides in {100 * r.ta_flank_frac:.0f}% of copies"
                bits.append(tsd)
            else:
                bits.append("TSD: no copy with both ends usable")
            if r.tail_n_3p > 0:
                bits.append(f"A tail at 3′ in {100 * r.tail_a_3p_frac:.0f}% of "
                            f"{int(r.tail_n_3p)} copies; 5′-truncated "
                            f"{100 * r.trunc_5p_frac:.0f}%")
            struct = "<br>".join(f'<span class="small">{esc(b)}</span>' for b in bits)
        body.append(
            f"<tr><td class='num'>{r.queue_rank}</td><td class='num'>{r.cluster}</td>"
            f"<td>{esc(r.tp)}<br><span class='small'>{esc(r.model)}</span>"
            + (f"<br><span class='small'>{esc(r.set_note)}</span>"
               if getattr(r, "set_note", "") and pd.notna(r.set_note) else "")
            + (f"<br><span class='small'>{esc(r.orientation_note)}</span>"
               if r.orientation_note else "") + "</td>"
            f"<td class='num'>{r.bp:,}</td><td class='num'>{r.aln_rows}</td>"
            f"<td class='num'>{r.n_full}</td>"
            f"<td>{r.n_core}<br><span class='small'>{esc(r.core_domains).replace(';', ' ')}"
            f"</span></td><td>{esc(r.tools).replace(',', ' ')}</td><td>{dfam}</td>"
            f"<td>{struct}</td>"
            f"<td>{seed_cell}</td><td class='members'>{''.join(mem_cells)}</td></tr>")

    title = args.title or f"LHF curation queue: {work.name}"
    lib = (q.dfam_library.dropna().iloc[0] if "dfam_library" in q
           and q.dfam_library.notna().any() else "not run")
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{esc(title)}</title>
<style>{STYLE}</style></head><body><div class="wrap">
<h1>{esc(title)}</h1>
<p class="sub">{len(q)} packets from <code>{esc(args.queue)}</code>. The class is the
pipeline's proposal. The known-TE column is the highest-scoring rmblastn hit
against {esc(lib)}; it is shown for information and filters nothing. Record verdicts in
<code>curation_decisions.tsv</code>, beside this page.</p>
<div class="scroll"><table><thead><tr>
<th>Rank</th><th>Cluster</th><th>Class proposal</th><th>Consensus bp</th>
<th>Alignment rows</th><th>Full-length loci</th><th>Core domains</th><th>Tools</th>
<th>Best known-TE hit</th><th>Structure (computed, uncalibrated)</th><th>Seed</th><th>Member consensi</th>
</tr></thead><tbody>
{chr(10).join(body)}
</tbody></table></div></div></body></html>
"""
    (work / "curation_index.html").write_text(page)

    dec = work / "curation_decisions.tsv"
    d = q[["queue_rank", "cluster", "sid", "tp", "bp"]].copy()
    for c in DECISION_COLS:
        d[c] = ""
    if dec.exists():
        old = pd.read_csv(dec, sep="\t", dtype=str, keep_default_na=False)
        new = d[~d.sid.isin(old.sid)].astype(str)
        if len(new):
            pd.concat([old, new], ignore_index=True).to_csv(dec, sep="\t", index=False)
        print(f"kept the {len(old)} rows of {dec}, appended {len(new)}")
    else:
        d.to_csv(dec, sep="\t", index=False)
        print(f"wrote {dec}")
    print(f"wrote {work / 'curation_index.html'} and {work / 'curation_queue.tsv'}")


if __name__ == "__main__":
    main()
