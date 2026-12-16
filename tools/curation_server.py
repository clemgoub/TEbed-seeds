"""Local curation page: a list of packets, their TE-Aid sheets, and decisions.

    .venv/bin/python tools/curation_server.py \
        --work-dir runs/norepet/GCA_951799975.1 --port 8765

then open http://127.0.0.1:8765/ in a browser.

The left panel lists every model of the queue. Selecting one opens its TE-Aid
seed sheet; buttons switch to the sheets of its member consensi. Accept,
Reject, the class, the accepted source, the rejection reason and the comment
are written to <work-dir>/curation_decisions.tsv as soon as they change. The
columns are the ones tools/build_curation_index.py creates. The table gets one
row per packet of the queue, in queue order; what the curator entered in a
row, here or by hand, is kept.

Every change is also appended to curation_decisions.log.tsv with a time
stamp, so an overwritten value can be recovered. `minutes` is the time the
packet was open in the page, summed over visits.

The server listens on 127.0.0.1 only, reads files under --work-dir only, and
uses the Python standard library plus pandas.
"""
from __future__ import annotations

import argparse
import csv
import json
import mimetypes
import os
import tempfile
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote, urlparse

import pandas as pd

DECISION_COLS = ["queue_rank", "cluster", "sid", "tp", "bp", "verdict",
                 "curator_class", "accepted_source", "minutes",
                 "rejection_reason", "notes"]
EDITABLE = ["verdict", "curator_class", "accepted_source", "rejection_reason", "notes"]
VERDICTS = {"", "accept", "reject"}
LOCK = threading.Lock()


# ------------------------------------------------------------------ decisions
def read_decisions(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return [{c: (r.get(c) or "") for c in DECISION_COLS}
                for r in csv.DictReader(fh, delimiter="\t")]


def write_decisions(path: Path, rows: list[dict]) -> None:
    """Write the table to a temporary file and rename it over the old one."""
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".decisions.", suffix=".tmp")
    with os.fdopen(fd, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=DECISION_COLS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def clean(value) -> str:
    """A cell value on one line: tabs and line breaks become spaces."""
    return " ".join(str(value if value is not None else "").split())


def sync_rows(rows: list[dict], queue: pd.DataFrame) -> bool:
    """Give every queue packet a row and refresh the descriptive columns.

    The packet identifier is the key. Rank, cluster, class and length are
    copied from the queue, because a rebuilt queue can change a rank. The
    curator's columns are never touched here. Rows of packets that are no
    longer in the queue are kept, after the others. Returns True when
    anything changed.
    """
    before = json.dumps(rows)
    by_sid = {r["sid"]: r for r in rows}
    ordered = []
    for q in queue.itertuples():
        row = by_sid.pop(q.sid, None) or dict.fromkeys(DECISION_COLS, "")
        row.update(queue_rank=str(q.queue_rank), cluster=str(q.cluster), sid=q.sid,
                   tp=clean(q.tp), bp=str(q.bp))
        ordered.append(row)
    rows[:] = ordered + list(by_sid.values())
    return json.dumps(rows) != before


def ensure_rows(work: Path, queue: pd.DataFrame) -> None:
    """Make the decisions table cover the whole queue, in queue order."""
    path = work / "curation_decisions.tsv"
    with LOCK:
        rows = read_decisions(path)
        if sync_rows(rows, queue) or not path.exists():
            write_decisions(path, rows)


def apply_decision(work: Path, queue: pd.DataFrame, payload: dict) -> dict:
    """Update one packet's row in the decisions table and log the change."""
    sid = payload.get("sid", "")
    known = queue.set_index("sid")
    if sid not in known.index:
        raise ValueError(f"unknown packet {sid!r}")
    if "verdict" in payload and payload["verdict"] not in VERDICTS:
        raise ValueError(f"verdict must be one of {sorted(VERDICTS)}")
    path = work / "curation_decisions.tsv"
    with LOCK:
        rows = read_decisions(path)
        sync_rows(rows, queue)
        row = next(r for r in rows if r["sid"] == sid)
        changed = {}
        for col in EDITABLE:
            if col in payload and clean(payload[col]) != row[col]:
                changed[col] = (row[col], clean(payload[col]))
                row[col] = clean(payload[col])
        add = float(payload.get("minutes_add") or 0)
        if add > 0:
            row["minutes"] = f"{float(row['minutes'] or 0) + add:.1f}"
        if changed or add > 0:
            write_decisions(path, rows)
        if changed:
            log = work / "curation_decisions.log.tsv"
            new = not log.exists()
            with open(log, "a", newline="") as fh:
                w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                if new:
                    w.writerow(["time", "sid", "column", "old", "new"])
                stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
                for col, (old, val) in changed.items():
                    w.writerow([stamp, sid, col, old, val])
        return row


# ---------------------------------------------------------------------- queue
def _num(x, digits=None):
    if x is None or (isinstance(x, float) and x != x) or pd.isna(x):
        return None
    return round(float(x), digits) if digits is not None else float(x)


def load_queue(work: Path, queue_file: Path, linkage: str = "strict") -> pd.DataFrame:
    q = pd.read_csv(queue_file, sep="\t")
    cand = pd.read_csv(work / f"candidates_{linkage}.tsv", sep="\t").set_index("cluster_id")
    q["tools"] = [" ".join(sorted({m.split(":")[0] for m in
                                   cand.loc[c, "members"].split(";")})) for c in q.cluster]
    head = work / "lhf" / "lhf_queue20.tsv"
    top = set(pd.read_csv(head, sep="\t").sid) if head.exists() else set()
    q["in_top20"] = q.sid.isin(top)
    for name in ("dfam_hits.tsv", "structure.tsv"):
        f = work / "lhf" / name
        if f.exists():
            extra = pd.read_csv(f, sep="\t")
            extra = extra[[c for c in extra.columns if c == "sid" or c not in q.columns]]
            q = q.merge(extra, on="sid", how="left")
    of = work / "lhf" / "orientation.tsv"
    if of.exists():
        o = pd.read_csv(of, sep="\t", dtype=str).fillna("")
        o = o[o.engine == "refiner"][["sid", "strand", "basis", "status"]].rename(
            columns={"strand": "orient_strand", "basis": "orient_basis",
                     "status": "orient_status"})
        q = q.merge(o, on="sid", how="left")
    return q


def packet_json(work: Path, q: pd.DataFrame) -> list[dict]:
    runs_file = work / "teaid" / "teaid_runs.tsv"
    runs = (pd.read_csv(runs_file, sep="\t", dtype=str).fillna("")
            if runs_file.exists() else pd.DataFrame(
                columns=["cluster", "kind", "tool", "name", "sheet", "note"]))
    decisions = {r["sid"]: r for r in read_decisions(work / "curation_decisions.tsv")}
    src_file = work / "lhf" / "source_orientation.tsv"
    src = {}
    if src_file.exists():
        s = pd.read_csv(src_file, sep="\t", dtype=str).fillna("")
        src = {(r.tool, r.name): r for r in s.itertuples()}
    lib_file = work / "lhf" / "library_vs_annotation.tsv"
    lib_bad = set()
    if lib_file.exists():
        lv = pd.read_csv(lib_file, sep="\t")
        lib_bad = {(r.tool, r.name) for r in lv.itertuples() if not r.library_ok}
    sel_file = work / "lhf" / "candidate_selection.tsv"
    proposals = {}
    if sel_file.exists():
        sv = pd.read_csv(sel_file, sep="\t", keep_default_na=False, na_values=[""])
        proposals = {r.sid: r for r in sv.itertuples()}
    out = []
    for r in q.itertuples():
        g = lambda k, d=None: getattr(r, k, d)                      # noqa: E731
        mine = runs[runs.cluster == str(r.cluster)]
        seed = mine[(mine.kind == "seed") & (mine.name == r.sid)]
        d = decisions.get(r.sid, {})
        orient = ""
        if isinstance(g("orient_strand"), str):
            orient = ("no domain hit: strand not checked" if g("orient_strand") == "" else
                      ("reverse-complemented to the coding strand"
                       if g("orient_status") == "flipped" else "on the coding strand")
                      + ("" if g("orient_basis") == "all domains"
                         else f" ({g('orient_basis')})"))
        out.append(dict(
            sid=r.sid, rank=int(r.queue_rank), cluster=int(r.cluster), tp=clean(r.tp),
            model=clean(r.model), bp=int(r.bp), aln_rows=int(r.aln_rows),
            n_full=int(r.n_full), n_core=int(r.n_core),
            core_domains=clean(r.core_domains).replace(";", " "),
            tools=r.tools, in_top20=bool(r.in_top20), orientation=orient,
            dfam=None if not isinstance(g("dfam_family"), str) or g("dfam_family") == "none"
            else dict(family=g("dfam_family"), cls=clean(g("dfam_class")),
                      identity=_num(g("dfam_identity"), 1),
                      cov_best=_num(g("dfam_cov_best_hit"), 3),
                      cov_family=_num(g("dfam_cov_family"), 3)),
            structure=dict(
                ltr5=_num(g("ltr_len_5p")), ltr3=_num(g("ltr_len_3p")),
                ltr_id=_num(g("ltr_identity"), 1), tir=_num(g("tir_len")),
                tir_id=_num(g("tir_identity"), 1),
                direct=_num(g("direct_pair_len")), direct_id=_num(g("direct_pair_identity"), 1),
                direct_5p=_num(g("direct_pair_offset_5p")),
                direct_3p=_num(g("direct_pair_offset_3p")),
                inverted=_num(g("inverted_pair_len")),
                inverted_id=_num(g("inverted_pair_identity"), 1),
                inverted_5p=_num(g("inverted_pair_offset_5p")),
                inverted_3p=_num(g("inverted_pair_offset_3p")),
                tsd_tested=_num(g("tsd_n_tested")), tsd_pass=_num(g("tsd_n_pass")),
                tsd_swapped=_num(g("tsd_frac_swapped"), 3), tsd_len=_num(g("tsd_modal_len")),
                tsd_modal=_num(g("tsd_frac_modal"), 3),
                tsd_motif=g("tsd_motif") if isinstance(g("tsd_motif"), str) else "",
                ta=_num(g("ta_flank_frac"), 3), tail_n=_num(g("tail_n_3p")),
                tail_a=_num(g("tail_a_3p_frac"), 3), trunc5=_num(g("trunc_5p_frac"), 3)),
            seed_sheet=seed.sheet.iloc[0] if len(seed) and seed.sheet.iloc[0] else "",
            members=[dict(tool=m.tool, name=m.name, sheet=m.sheet, note=m.note,
                          strand=getattr(src.get((m.tool, m.name)), "strand", ""),
                          flipped=getattr(src.get((m.tool, m.name)), "flipped", "") == "True",
                          basis=getattr(src.get((m.tool, m.name)), "basis", ""),
                          library_mismatch=(m.tool, m.name) in lib_bad)
                     for m in mine[mine.kind == "member"].itertuples()],
            proposal=None if r.sid not in proposals or not isinstance(
                proposals[r.sid].proposed, str) else dict(
                proposed=proposals[r.sid].proposed,
                runner_up=proposals[r.sid].runner_up
                if isinstance(proposals[r.sid].runner_up, str) else "",
                div=_num(proposals[r.sid].proposed_div, 2),
                orf=_num(proposals[r.sid].proposed_longest_orf_aa),
                seed_div=_num(proposals[r.sid].seed_div, 2),
                seed_orf=_num(proposals[r.sid].seed_longest_orf_aa)),
            decision={c: d.get(c, "") for c in EDITABLE + ["minutes"]}))
    return out


# --------------------------------------------------------------------- server
class Handler(BaseHTTPRequestHandler):
    work: Path
    queue_file: Path

    def log_message(self, fmt, *args):          # keep the terminal quiet
        pass

    def _send(self, code: int, body: bytes, ctype: str) -> None:
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, code: int, obj) -> None:
        self._send(code, json.dumps(obj).encode(), "application/json")

    def do_GET(self):
        path = unquote(urlparse(self.path).path)
        if path in ("/", "/index.html"):
            return self._send(200, PAGE.encode(), "text/html; charset=utf-8")
        if path == "/api/queue":
            try:
                q = load_queue(self.work, self.queue_file)
                ensure_rows(self.work, q)
                return self._json(200, dict(title=self.work.name,
                                            queue=str(self.queue_file),
                                            packets=packet_json(self.work, q)))
            except Exception as exc:
                return self._json(500, dict(error=repr(exc)))
        if path.startswith("/files/"):
            target = (self.work / path[len("/files/"):]).resolve()
            if self.work.resolve() not in target.parents or not target.is_file():
                return self._send(404, b"not found", "text/plain")
            ctype = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
            return self._send(200, target.read_bytes(), ctype)
        self._send(404, b"not found", "text/plain")

    def do_POST(self):
        if urlparse(self.path).path != "/api/decision":
            return self._send(404, b"not found", "text/plain")
        try:
            n = int(self.headers.get("Content-Length", "0"))
            payload = json.loads(self.rfile.read(n) or b"{}")
            q = load_queue(self.work, self.queue_file)
            row = apply_decision(self.work, q, payload)
            self._json(200, dict(ok=True, decision={c: row[c] for c in EDITABLE + ["minutes"]}))
        except (ValueError, json.JSONDecodeError) as exc:
            self._json(400, dict(ok=False, error=str(exc)))
        except Exception as exc:
            self._json(500, dict(ok=False, error=repr(exc)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--queue", default=None,
                    help="queue table; default <work-dir>/lhf/lhf_queue.tsv")
    ap.add_argument("--port", type=int, default=8765)
    args = ap.parse_args(argv)
    Handler.work = Path(args.work_dir)
    Handler.queue_file = Path(args.queue or Handler.work / "lhf" / "lhf_queue.tsv")
    server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    print(f"curation page: http://127.0.0.1:{args.port}/  (Ctrl-C to stop)", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>LHF curation</title>
<style>
:root { --ink:#14140f; --ink2:#55544c; --bg:#faf9f5; --card:#fff; --rule:#dedbd0;
  --sel:#ece8d9; --link:#1a5fb4; --ok:#1a7f37; --no:#b3261e; --btn:#f1efe6; }
@media (prefers-color-scheme: dark) { :root { --ink:#f2f1ea; --ink2:#b6b4a8; --bg:#14140f;
  --card:#1c1c16; --rule:#3a392f; --sel:#2c2b22; --link:#8ab4f8; --ok:#56d364;
  --no:#ff7b72; --btn:#2a2921; } }
* { box-sizing:border-box; }
html, body { height:100%; margin:0; }
body { display:grid; grid-template-columns:330px 1fr; background:var(--bg); color:var(--ink);
  font:14px/1.45 ui-sans-serif, system-ui, -apple-system, "Segoe UI", sans-serif; }
aside { border-right:1px solid var(--rule); display:flex; flex-direction:column; min-height:0;
  height:100vh; }
.top { padding:12px 12px 8px; border-bottom:1px solid var(--rule); }
.top h1 { font-size:15px; margin:0 0 2px; }
.top .count { color:var(--ink2); font-size:12px; }
.filters { display:flex; gap:6px; margin-top:8px; flex-wrap:wrap; }
button { font:inherit; color:var(--ink); background:var(--btn); border:1px solid var(--rule);
  border-radius:6px; padding:4px 10px; cursor:pointer; }
button:focus-visible, input:focus-visible, textarea:focus-visible, select:focus-visible,
  li:focus-visible { outline:2px solid var(--link); outline-offset:1px; }
button[aria-pressed="true"] { background:var(--sel); font-weight:600; }
#list { list-style:none; margin:0; padding:0; overflow-y:auto; flex:1; }
#list li { padding:7px 12px; border-bottom:1px solid var(--rule); cursor:pointer;
  display:grid; grid-template-columns:34px 1fr 22px; gap:6px; align-items:start; }
#list li[aria-selected="true"] { background:var(--sel); }
#list .rk { color:var(--ink2); font-variant-numeric:tabular-nums; text-align:right; }
#list .cls { font-weight:600; }
#list .sub { color:var(--ink2); font-size:12px; }
.mark { font-weight:700; text-align:center; }
.mark.accept { color:var(--ok); } .mark.reject { color:var(--no); }
main { display:flex; flex-direction:column; min-width:0; height:100vh; overflow-y:auto; }
#info { padding:10px 14px; border-bottom:1px solid var(--rule); background:var(--card); }
#info h2 { font-size:16px; margin:0 0 4px; }
#facts { color:var(--ink2); font-size:12.5px; display:grid; gap:1px 18px;
  grid-template-columns:repeat(auto-fit, minmax(320px, 1fr)); }
#decide { display:grid; grid-template-columns:auto auto minmax(120px,1fr) minmax(140px,1fr);
  gap:8px; margin-top:10px; align-items:end; }
@media (max-width: 900px) { #decide { grid-template-columns:1fr 1fr; } }
#decide label { display:block; font-size:12px; color:var(--ink2); }
#decide input, #decide select, #decide textarea { width:100%; font:inherit; color:var(--ink);
  background:var(--bg); border:1px solid var(--rule); border-radius:6px; padding:5px 7px; }
#decide textarea { resize:vertical; min-height:34px; }
.wide { grid-column:1 / -1; }
#accept[aria-pressed="true"] { background:var(--ok); color:#fff; border-color:var(--ok); }
#reject[aria-pressed="true"] { background:var(--no); color:#fff; border-color:var(--no); }
#accept, #reject { padding:7px 18px; font-weight:600; }
#status { font-size:12px; color:var(--ink2); min-height:1.2em; }
#status.err { color:var(--no); font-weight:600; }
#tabs { display:flex; gap:6px; padding:8px 14px; border-bottom:1px solid var(--rule);
  flex-wrap:wrap; align-items:center; position:sticky; top:0; background:var(--bg); z-index:2; }
#tabs .none { color:var(--ink2); font-size:12px; }
#tabs a { color:var(--link); font-size:12px; margin-left:auto; }
iframe { flex:none; width:100%; height:calc(100vh - 50px); border:0; background:#fff; }
.hint { color:var(--ink2); font-size:12px; padding:6px 12px; border-top:1px solid var(--rule); }
kbd { border:1px solid var(--rule); border-radius:4px; padding:0 4px; font:inherit; }
</style></head><body>
<aside>
  <div class="top">
    <h1 id="title">LHF curation</h1>
    <div class="count" id="count"></div>
    <div class="filters" role="group" aria-label="Filter the list">
      <button data-f="all" aria-pressed="true">All</button>
      <button data-f="top20" aria-pressed="false">Top 20</button>
      <button data-f="pending" aria-pressed="false">Pending</button>
    </div>
  </div>
  <ul id="list" role="listbox" aria-label="Packets"></ul>
  <div class="hint"><kbd>j</kbd>/<kbd>k</kbd> next, previous &nbsp; <kbd>a</kbd> accept &nbsp;
    <kbd>r</kbd> reject</div>
</aside>
<main>
  <div id="info">
    <h2 id="name">Loading</h2>
    <div id="facts"></div>
    <div id="decide">
      <button id="accept" aria-pressed="false">Accept</button>
      <button id="reject" aria-pressed="false">Reject</button>
      <div><label for="cclass">Curator class</label><input id="cclass" autocomplete="off"></div>
      <div><label for="source">Accepted source</label><select id="source"></select></div>
      <div class="wide"><label for="reason">Rejection reason</label>
        <input id="reason" autocomplete="off"></div>
      <div class="wide"><label for="notes">Comment</label><textarea id="notes" rows="2"></textarea></div>
      <div class="wide" id="status" role="status" aria-live="polite"></div>
    </div>
  </div>
  <div id="tabs"></div>
  <iframe id="sheet" title="TE-Aid sheet"></iframe>
</main>
<script>
"use strict";
let packets = [], current = null, filter = "all", openedAt = null;
const $ = id => document.getElementById(id);
const pct = x => x == null ? "" : Math.round(100 * x) + "%";
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));

function shown() {
  return packets.filter(p => filter === "all" || (filter === "top20" && p.in_top20) ||
                             (filter === "pending" && !p.decision.verdict));
}
function renderList() {
  const done = packets.filter(p => p.decision.verdict).length;
  $("count").textContent = `${done} of ${packets.length} decided · ` +
    `${packets.filter(p => p.decision.verdict === "accept").length} accepted, ` +
    `${packets.filter(p => p.decision.verdict === "reject").length} rejected`;
  $("list").innerHTML = shown().map(p => {
    const v = p.decision.verdict;
    const mark = v === "accept" ? "✓" : v === "reject" ? "✗" : "";
    return `<li role="option" tabindex="0" data-sid="${esc(p.sid)}" aria-selected="${current && p.sid === current.sid}">
      <span class="rk">${p.rank}</span>
      <span><span class="cls">${esc(p.tp)}</span>${p.in_top20 ? " · top 20" : ""}<br>
        <span class="sub">cluster ${p.cluster} · ${p.bp.toLocaleString()} bp · ${p.n_full} full-length</span></span>
      <span class="mark ${v}" title="${v || "pending"}">${mark}<span hidden>${v || "pending"}</span></span></li>`;
  }).join("");
  const sel = $("list").querySelector('[aria-selected="true"]');
  if (sel) sel.scrollIntoView({block: "nearest"});
}
function structureLines(s) {
  const out = [];
  if (s.ltr5 > 0) out.push(`LTR ${s.ltr5}/${s.ltr3} bp, ${s.ltr_id}% id`);
  else if (s.direct > 0) out.push(`direct pair ${s.direct} bp, ${s.direct_id}% id, ${s.direct_5p} and ${s.direct_3p} bp from the ends (fails the strict LTR rule)`);
  if (s.tir > 0) out.push(`TIR ${s.tir} bp, ${s.tir_id}% id`);
  else if (s.inverted > 0) out.push(`inverted pair ${s.inverted} bp, ${s.inverted_id}% id, ${s.inverted_5p} and ${s.inverted_3p} bp from the ends`);
  if (!out.length) out.push("no terminal repeat pair found");
  if (s.tsd_tested > 0) {
    let t = `TSD: ${s.tsd_pass} of ${s.tsd_tested} copies pass` +
            (s.tsd_swapped != null ? ` (swapped control ${pct(s.tsd_swapped)})` : "");
    if (s.tsd_pass > 0) t += `; length ${s.tsd_len} bp in ${pct(s.tsd_modal)} of them; ` +
                             (s.tsd_motif ? `motif ${s.tsd_motif}` : "no shared motif");
    if (s.ta >= 0.3) t += `; TA on both sides in ${pct(s.ta)} of copies`;
    out.push(t);
  } else if (s.tsd_tested === 0) out.push("TSD: no copy with both ends usable");
  if (s.tail_n > 0) out.push(`A tail at 3′ in ${pct(s.tail_a)} of ${s.tail_n} copies; 5′-truncated ${pct(s.trunc5)}`);
  return out;
}
function show(src, label) {
  $("sheet").src = src ? "/files/teaid/" + src : "about:blank";
  document.querySelectorAll("#tabs button").forEach(b =>
    b.setAttribute("aria-pressed", String(b.dataset.src === src)));
  const link = $("tabs").querySelector("a");
  if (link) { link.href = src ? "/files/teaid/" + src : "#"; link.textContent = `Open ${label} in a new tab`; }
}
function flushTime() {
  if (current && openedAt) {
    const minutes = (Date.now() - openedAt) / 60000;
    openedAt = document.hidden ? null : Date.now();
    if (minutes >= 0.05) return save({minutes_add: Math.round(minutes * 10) / 10}, current, true);
  }
  return Promise.resolve();
}
function select(sid) {
  const p = packets.find(x => x.sid === sid);
  if (!p) return;
  flushTime();
  current = p; openedAt = Date.now();
  $("name").textContent = `#${p.rank} · ${p.tp} · cluster ${p.cluster} · ${p.bp.toLocaleString()} bp`;
  const d = p.dfam;
  const facts = [
    `${p.sid} (${p.model})`,
    `${p.aln_rows} alignment rows · ${p.n_full} full-length loci · tools: ${p.tools}`,
    `${p.n_core} core domains: ${p.core_domains}`,
    d ? `Best known-TE hit: ${d.family} (${d.cls}), ${d.identity}% id, best hit covers ${pct(d.cov_best)}, family covers ${pct(d.cov_family)}` : "Best known-TE hit: none",
    p.orientation, ...structureLines(p.structure),
    p.proposal ? `Proposed by the scores: ${p.proposal.proposed}` +
      (p.proposal.runner_up ? `, then ${p.proposal.runner_up}` : "") +
      ` · copies diverge ${p.proposal.div}% from it (${p.proposal.seed_div}% from the seed) · longest ORF ${p.proposal.orf} aa (seed ${p.proposal.seed_orf} aa)` : ""].filter(Boolean);
  $("facts").innerHTML = facts.map(f => `<span>${esc(f)}</span>`).join("");
  $("accept").setAttribute("aria-pressed", String(p.decision.verdict === "accept"));
  $("reject").setAttribute("aria-pressed", String(p.decision.verdict === "reject"));
  $("cclass").value = p.decision.curator_class; $("cclass").placeholder = p.tp;
  $("reason").value = p.decision.rejection_reason; $("notes").value = p.decision.notes;
  const sources = ["", "LHF seed", ...p.members.map(m => `${m.tool}:${m.name}`), "other"];
  if (p.decision.accepted_source && !sources.includes(p.decision.accepted_source))
    sources.push(p.decision.accepted_source);
  $("source").innerHTML = sources.map(s => `<option value="${esc(s)}">${esc(s) || "(not set)"}</option>`).join("");
  $("source").value = p.decision.accepted_source;
  $("tabs").innerHTML =
    (p.seed_sheet ? `<button data-src="${esc(p.seed_sheet)}" data-label="the seed sheet">Seed</button>`
                  : `<span class="none">no seed sheet</span>`) +
    p.members.map(m => m.sheet
      ? `<button data-src="${esc(m.sheet)}" data-label="${esc(m.tool)} ${esc(m.name)}" title="${esc(m.flipped ? "reverse-complemented to the coding strand: " + m.basis : m.strand ? "on the coding strand: " + m.basis : "strand not decided: " + m.basis)}">${esc(m.tool)} ${esc(m.name)}${m.flipped ? " (flipped)" : m.strand ? "" : " (strand unknown)"}${m.library_mismatch ? " ⚠ library entry does not match these copies" : ""}</button>`
      : `<span class="none">${esc(m.tool)} ${esc(m.name)}: ${esc(m.note)}</span>`).join("") +
    `<a target="_blank" rel="noopener" href="#"></a>`;
  show(p.seed_sheet, "the seed sheet");
  status("");
  renderList();
}
function status(text, bad) { $("status").textContent = text; $("status").className = bad ? "err" : ""; }
async function save(fields, packet, quiet) {
  const p = packet || current;
  if (!p) return;
  try {
    const r = await fetch("/api/decision", {method: "POST",
      headers: {"Content-Type": "application/json"}, body: JSON.stringify({sid: p.sid, ...fields})});
    const j = await r.json();
    if (!j.ok) throw new Error(j.error);
    p.decision = j.decision;
    if (!quiet) status(`Saved to curation_decisions.tsv at ${new Date().toLocaleTimeString()}`);
    renderList();
  } catch (e) {
    status(`Not saved: ${e.message}. Check that the server is still running.`, true);
  }
}
function verdict(v) {
  if (!current) return;
  const next = current.decision.verdict === v ? "" : v;
  $("accept").setAttribute("aria-pressed", String(next === "accept"));
  $("reject").setAttribute("aria-pressed", String(next === "reject"));
  save({verdict: next, curator_class: $("cclass").value, accepted_source: $("source").value,
        rejection_reason: $("reason").value, notes: $("notes").value});
}
function step(delta) {
  const list = shown();
  if (!list.length) return;
  const i = current ? list.findIndex(p => p.sid === current.sid) : -1;
  select(list[Math.max(0, Math.min(list.length - 1, i + delta))].sid);
}
$("accept").onclick = () => verdict("accept");
$("reject").onclick = () => verdict("reject");
$("cclass").onchange = () => save({curator_class: $("cclass").value});
$("source").onchange = () => save({accepted_source: $("source").value});
$("reason").onchange = () => save({rejection_reason: $("reason").value});
$("notes").onchange = () => save({notes: $("notes").value});
$("list").onclick = e => { const li = e.target.closest("li"); if (li) select(li.dataset.sid); };
$("list").onkeydown = e => { if (e.key === "Enter" || e.key === " ") { const li = e.target.closest("li"); if (li) { e.preventDefault(); select(li.dataset.sid); } } };
$("tabs").onclick = e => { const b = e.target.closest("button"); if (b) show(b.dataset.src, b.dataset.label); };
document.querySelectorAll(".filters button").forEach(b => b.onclick = () => {
  filter = b.dataset.f;
  document.querySelectorAll(".filters button").forEach(x => x.setAttribute("aria-pressed", String(x === b)));
  renderList();
});
document.addEventListener("keydown", e => {
  if (e.target.closest("input, textarea, select") || e.metaKey || e.ctrlKey || e.altKey) return;
  if (e.key === "j") step(1); else if (e.key === "k") step(-1);
  else if (e.key === "a") verdict("accept"); else if (e.key === "r") verdict("reject");
});
document.addEventListener("visibilitychange", () => { if (document.hidden) flushTime(); else openedAt = Date.now(); });
window.addEventListener("pagehide", () => {
  if (current && openedAt) navigator.sendBeacon("/api/decision", new Blob([JSON.stringify(
    {sid: current.sid, minutes_add: Math.round((Date.now() - openedAt) / 6000) / 10})], {type: "application/json"}));
});
fetch("/api/queue").then(r => r.json()).then(j => {
  if (j.error) { $("name").textContent = "Could not load the queue: " + j.error; return; }
  packets = j.packets;
  $("title").textContent = "LHF curation · " + j.title;
  const first = packets.find(p => !p.decision.verdict) || packets[0];
  if (first) select(first.sid); else $("name").textContent = "The queue is empty";
});
</script></body></html>
"""


if __name__ == "__main__":
    main()
