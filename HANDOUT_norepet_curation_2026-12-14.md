# Handout: goby LHF without REPET, curation queue, and reuse survey

14 December 2026, interim. Answers `BRIEF_norepet_curation_and_reuse_2026-12-11.md`. Written by Claude Code on Clément's Mac for the "VGP integrated repeat track" project session. No deslop pass on this file (agent handout).

Tags: [V] verified today, source named. [D] decided by Clément in chat on 14 Dec. [I] my inference.

## State

- Repository `~/Documents/TEbed-seeds`, branch `norepet-curation` off `stage2-seeds` (bb2fb14). Local commits, nothing pushed:
  - `bcfb3eb` Add exclude_tools config key; rerun stage 0 without REPET
  - `026f425` Move the LHF strength cut and the queue rank into the pipeline
  - `609c5a8` Add the RM2-only baseline and the old-vs-new top-20 table
  - docs commit for `docs/REUSE_MAP.md` and `docs/reuse_survey/` (see `git log`)
- 52 tests pass (`PYTHONPATH=. .venv/bin/python -m pytest tests/ -q`) [V].
- Left alone, as the brief asked: modified `HANDOFF_lhf_size_domain_filter.md`; untracked `HANDOFF_lhf_strength_cut.md`, `lhf_filter_columns.md`, `lhf_gate_funnel.tsv`, `lhf_queue20.tsv`, `lhf_tierA_scored.tsv`, `run_teaid_lhf.sh`, and the brief itself.
- `runs/GCA_951799975.1/` not touched. VGP_TEbed read only. TE-Aid not touched and not run.
- Tool sources cloned to `~/Documents/vgp-tool-sources/` (3.2 GB+; disk has 16 GB free).

## Decisions taken in chat [D]

1. TE-Aid: use whatever is the latest merge into `v2`. **Hold all TE-Aid runs until Clément says go** (he is merging PRs; `v2` was at f94e30f, PR #33, at 14 Dec afternoon).
2. fastLTR stays in. HiRepEat is the new name of fastLTR; where no HiRepEat annotation exists, the fastLTR one is used. `exclude_tools: [repet]` only.
3. Dashboard is built in TEbed-seeds on TE-Aid's sheets; TE-Aid itself is not edited. Missing features go in as requests.
4. The 60% per-order cap applies to the 20-packet curation head only. In production every LHF-grade model shows (`lhf_queue.tsv`, uncapped).
5. `github.com/qjiangzhao/EditBrowser` added to the Part B survey.

## A1: reproduction [V]

`config/pipeline.norepet.yaml` (= `pipeline.yaml` + `exclude_tools: [repet]`, `work_dir: runs/norepet`), repository `.venv` (Python 3.13.7, pandas 2.3.3):

| | Cloud session | This run |
|---|---|---|
| Footprints | 6,850 | 6,850 |
| Edges | 3,819 | 3,819 |
| Strict clusters | 1,071 | 1,071 |
| Candidates | 728 | 728 |

Source: `runs/norepet/GCA_951799975.1/stage0_summary.json`. `candidates_strict.tsv` is identical to the cloud session's (pandas `equals`), and `tool_eligibility.tsv` matches. Clusterable tools: rm2, edta, pantera, fastltr.

## A2: stages 1-2, tier table, queue

Batch: the 47 candidate clusters that descend from the 45 old clusters with a tier A model (`batch_tierA_descendants.tsv`; 48 descendants, 47 candidates). Stage 1: 1 min 35 s. Stage 2 (both merge modes, MAFFT and Refiner): 1 h 40 min, 0 lint errors (`logs/stage2_tierA.log`).

The August strength cut and queue were scratch code. They are now in `lhfseeds/domains.py` (`ACCESSORY_CORE`, `MIN_CORE_BITS`, `lhf_pass`, `lhf_queue`, `queue_head`) and `tools/lhf_queue.py`. Check: run on the old folder, the code returns the same 20 sids in the same order as `lhf_queue20.tsv` and the same `lhf_pass`, `catalytic`, score and PID for the 86 rows of `lhf_tierA_scored.tsv` [V]. The 60% cap is inferred from the August top 20 (12 LTR, then the first 8 of other orders); no note states it [I], accepted by Clément [D].

Outputs in `runs/norepet/GCA_951799975.1/lhf/`:

- `lhf_tiers.tsv`: 96 models from 47 clusters. Tier A 79, B 6, F 11.
- `lhf_queue.tsv`: 37 LHF-grade gap_aware models (LTR 32, LINE 2, TIR 2, RC 1). August run: 41 (LTR 32, LINE 4, TIR 2, DIRS 2, RC 1).
- `lhf_queue20.tsv`: the capped head, LTR 15, LINE 2, TIR 2, RC 1. Only 5 non-LTR models are LHF-grade, so LTR refills to 15.
- `top20_old_vs_new.tsv`: each old top-20 packet beside its new counterpart.

Old top 20 against the new run (from `top20_old_vs_new.tsv`) [V]:

| Old rank | Old cluster | Class | Old bp / rows | New cluster | New bp / rows | New tier | New rank (top 20) |
|---|---|---|---|---|---|---|---|
| 1 | 1183 | LTR/Gypsy | 7372 / 78 | 1065 | 7369 / 72 | A | 1 |
| 2 | 1090 | LTR/Gypsy | 8196 / 34 | 994 | 1163 / 135 | F | none |
| 3 | 1201 | LTR/Gypsy | 7056 / 11 | 1070 | 7069 / 87 | A | 10 |
| 4 | 1067 | LTR/Gypsy | 7042 / 11 | 958 | 7045 / 115 | A | 2 |
| 5 | 1128 | LTR | 13260 / 335 | 944 | 13213 / 110 | A | 6 |
| 6 | 1092 | LTR/Gypsy | 8181 / 144 | 995 | 8180 / 131 | A | 8 |
| 7 | 1149 | LTR/Gypsy | 6859 / 12 | 1043 | 6839 / 92 | A | 12 |
| 8 | 1094 | LTR/Gypsy | 7221 / 92 | 1002 | 7181 / 93 | A | 7 |
| 9 | 1203 | LTR/Gypsy | 6010 / 71 | 1069 | 5799 / 103 | A | 9 |
| 10 | 1173 | LTR/Gypsy | 8036 / 115 | 1057 | 8536 / 109 | A | 3 |
| 11 | 1168 | LTR/Gypsy | 7049 / 66 | 1053 | 7044 / 71 | A | 4 |
| 12 | 1089 | LTR/Gypsy | 9324 / 124 | 993 | 9277 / 111 | A | none (uncapped 17) |
| 13 | 1114 | LINE/I-Jockey | 3467 / 110 | 923 | 559 / 63 | F | none |
| 14 | 1021 | LINE/I-Jockey | 5105 / 120 | 659 | 5104 / 130 | A | 13 |
| 15 | 1008 | DNA/TcMar | 1592 / 114 | 900 | 1587 / 107 | A | 14 |
| 16 | 669 | LTR/DIRS | 6095 / 216 | dissolved | | | none |
| 17 | 1029 | LINE/L1 | 5691 / 113 | 924 | 5670 / 107 | A | 15 |
| 18 | 479 | RC | 15494 / 177 | 677 | 14897 / 166 | A | 16 |
| 19 | 1182 | LINE/R2 | 3638 / 116 | 629 and 917 | 1895 / 107 and 1570 / 77 | B and B | none |
| 20 | 787 | DNA/PiggyBac | 4138 / 95 | 499 | 4142 / 92 | A | 17 |

New in the head, not in the old top 20: clusters 1063 (rank 5), 1054 (11), 1039 (18), 1032 (19), 1036 (20).

Warnings, from `packet.json` of the clusters named [V]:

- Cluster 994 (old 1090): the August packet had two length modes, 1,162 bp (pantera, rm2) and 7,986 bp (fastltr, repet). Without REPET the long mode has one tool, fails `min_tools_per_mode: 2`, and only the 1,163 bp model is built.
- Cluster 923 (old 1114): the new cluster has members `edta:TE_00003145`, `pantera:L2_3-fGobNig`, `rm2:rnd-1_family-308`; `rm2:rnd-5_family-5963` (3,490 bp) is no longer a member. The two length modes (561 bp rm2; 3,464 bp pantera) each have one tool, neither is credible, and the model is built at 561 bp. 162 loci are over the modal length.
- Clusters 629 and 917 (old 1182) are built at 1,895 and 1,570 bp and fall in tier B (core domain, short for class).
- Whether `min_tools_per_mode` should stay at 2 once a tool is removed is a question for Clément; I did not change it.

Second batch, running in the background at the time of writing: the other candidates that descend from the 217 clusters built in August (`batch_oldbuilt_descendants.tsv`, 210 candidates, 163 not yet built). Logs `logs/stage1_oldbuilt.log`, `logs/stage2_oldbuilt.log`. When it ends, rerun `tools/lhf_queue.py --work-dir runs/norepet/GCA_951799975.1 --out runs/norepet/GCA_951799975.1/lhf` and `tools/compare_top20.py`; the queue may change. The remaining 518 candidates are not started.

## A3, A4, A5: on hold [D]

Not started; all three need TE-Aid. Notes for when the hold lifts:

- TE-Aid is an editable install of the `~/Documents/TE-Aid` checkout in `.venv-teaid`. RMBlast 2.17.1, the Dfam curated families and the protein cache are already under `~/.teaid/` [V]. Do not set `TEAID_CACHE` to `dev-data/protein-cache` as `run_teaid_lhf.sh` did, or the known-TE library is not found there [I].
- BATH: `~/Documents/BATH/opt/bin` on PATH. `./TE-Aid` (v1 wrapper) fails with "bad interpreter: /bin/env"; use `.venv-teaid/bin/teaid`.
- Check flags with `teaid -h` first. On 14 Dec they included `--stk`, `--pipeline`, `--seed-qc`, `--repeatpeps`, `--known-tes`, `--no-known-tes`, `--families`, `--all`, `-j`, `--no-index`.
- A4: TE-Aid draws known-TE hits and writes them to no table (`results.tsv` has no such column) [V at ec83bc3]. Plan: call `teaid.knowntes.search` on each consensus from a small script and take the best hit (family, 100 − divergence, covered fraction of the consensus).
- A5: one static index in `runs/norepet/`, `curation_decisions.tsv` with empty `verdict`, `curator_class`, `accepted_source`, `minutes`, `rejection_reason`, `notes`.

## B1 and B2: survey and reuse map

- `docs/REUSE_MAP.md`: one section per task, candidates, what we do today, four routes, a proposal, license consequence. Ends with five decisions for Clément. **Stopped here as the brief requires.**
- `docs/reuse_survey/`: raw notes with file and line, one file per tool group. Written by four survey subagents; I rechecked eight claims (marked in the map).
- Corrections to the brief [V unless noted]:
  - `oushujun/EDTA` has branches `master` and `EDTA2`. `EDTA2` (last commit 2024-11-25) is an ancestor of `master`; there is no development branch ahead of `master`.
  - `KGerhardt/EDTA`: `master` is 138 commits behind upstream; branch `blastn-rs` adds one commit (use his Rust BLAST), no algorithm change.
  - KGerhardt repositories that bear on the tasks: `TSD-searcher` (no license file), `tirvish_rs`, `grfmite-rs`, `TIR-Learner` fork, `TEsorter2` (all GPL-3.0), `AnnoSINE_v2` fork (MIT). `blastn-rs` is MIT.
  - RepeatViewer: no license at HEAD d2f9a88; a GPLv3 LICENSE was added and deleted twice in its history (survey agent, from `git log`; I confirmed only that HEAD has none).
  - EditBrowser: GPL-3.0-or-later; does none of the seven tasks on a TE consensus.
  - MCHelper has no TSD code; its TRIM/LARD/MITE/SINE rules are in `decision_tree_rules`. I did not read the paper's methods.
  - EDTA has no LINE or poly-A code of its own.

## B4: RM2-only baseline [V]

`tools/rm2_baseline.py`; BATH on the RM2 library consensi (`libs/GCA_951799975.1-families.fa`) that are members of tier A clusters. The alignment-support test is not applied to RM2 rows.

| | Old tier A clusters (with REPET) | New tier A clusters (no REPET) |
|---|---|---|
| Clusters | 45 | 40 |
| RM2 consensi scored | 79 | 65 |
| RM2 consensi in tier A (size + domain) | 42 | 37 |
| ... also past the strength cut | 41 | 36 |
| Clusters with at least one RM2 member in tier A | 38 | 35 |
| Clusters with none | 7 (897, 936, 1067, 1090, 1094, 1173, 1182) | 5 (958, 959, 997, 1002, 1057) |
| Longest tier A RM2 consensus / LHF seed length, median | 0.883 | 0.884 |
| ... min, max | 0.552, 1.108 | 0.552, 1.109 |
| RM2 within ±2% of the LHF seed | 8 | 6 |
| RM2 shorter by more than 2% | 28 | 27 |
| RM2 longer by more than 2% | 1 | 1 |

Tables: `runs/norepet/GCA_951799975.1/rm2_baseline/{with_repet,norepet}/rm2_baseline.tsv`.

Caveat on the length ratio: most of the shorter RM2 entries are named `ltr-1_family-N`. RepeatModeler's LTR module writes the internal region and the LTR as separate entries (headers carry `Type=INT` or `Type=LTR`) [V, library headers], while the LHF seed is the whole element. The table does not separate that effect from a truncated consensus; the `Type` field is not yet a column.

## B5: requests for TE-Aid (so far)

1. Write the known-TE hits to a table (`results.tsv` columns or a per-family TSV): family, class, consensus interval, divergence, score.
2. Write the terminal-repeat candidates (LTR-like, TIR-like, with coordinates) to the same table; today they are on the sheet only.
3. TSD detection from flanks is listed as not done in TE-Aid's README; `docs/REUSE_MAP.md` task 2 has candidates.
4. From the RepeatViewer survey, interface features a static sheet lacks: boundary guide lines per method, row and column deletion with undo, re-running clean / consensus / coverage from the viewer. Listed as facts, not as requests Clément has made.

More requests will come from building the dashboard (A5).

## Not done, and why

- A3, A4, A5: on hold by Clément's instruction.
- B3: waits for Clément's choices on `docs/REUSE_MAP.md`.
- Remaining 518 candidates: not started; the second batch is still running.
- `docs/CREDITS.md`: not written; it goes with B3.
- No push, pull request or merge.

## Update, 14 Dec evening: second batch finished

The second batch ended (stage 1: 4 min 24 s; stage 2: 1 h 14 min; 1 packet of 324 with a lint error, 0 tracebacks; `logs/stage2_oldbuilt.log`). All 210 candidate clusters that descend from the August batch are now built. The tables in `runs/norepet/GCA_951799975.1/lhf/` and `rm2_baseline/norepet/` were rebuilt on the 210 clusters and **replace the numbers in the A2 and B4 sections above** [V]:

- `lhf_tiers.tsv`: 422 models from 210 clusters. All modes: A 83, B 8, C 12, D 14, E 4, F 301. gap_aware only: A 42, B 4, C 6, D 7, E 2, F 150.
- `lhf_queue.tsv`: 39 LHF-grade gap_aware models (LTR 33, LINE 3, TIR 2, RC 1).
- `lhf_queue20.tsv`: LTR 14, LINE 3, TIR 2, RC 1. One model is new in the head: `c00759_gap_aware_single` (LINE/L1, 5,625 bp, rank 18). `c01036_gap_aware_single` left it.
- Old top 20: the same 14 are in the new head; old rank 12 (cluster 1089 → 993) is still at uncapped rank 17. Ranks inside the head moved (see `top20_old_vs_new.tsv`).
- Non-autonomous pool for decision 4 (gap_aware): tier E 2 (SINE), tier F 150 (LTR 48, TIR 39, Unknown 28, LINE 18, RC 11, PLE 4, DIRS 2).
- RM2 baseline, new tier A clusters: 42 clusters, 67 RM2 consensi scored, 38 in tier A (37 past the strength cut), 36 clusters with at least one RM2 member in tier A, 6 with none (958, 959, 979, 997, 1002, 1057). Length ratio median 0.885, min 0.552, max 1.109; 7 within ±2%, 27 shorter, 1 longer.

### Finding: the domain count depends on how many consensi are scanned together [V]

Two models that were already in the queue changed rank without being rebuilt (`packet.json` of cluster 1063 dates from 12:55, before the second batch). `c01053_gap_aware_single` and `c01063_gap_aware_single` went from 6 core domains to 5: both lost `rve_3`.

Cause: `lhfseeds/domains.py` calls `bathsearch -E 1e-5`, and BATH computes E-values from the size of the sequence file it searches. `all_consensi.fa` grew from 0.57 Mb (96 models) to 0.91 Mb (422 models). The `rve_3` hits of these elements score 24.6 to 32.6 bits with E-values between 2e-8 and 6e-6 in the larger file (`lhf/domains.tbl`), so the weakest crossed the 1e-5 line.

Consequence: `n_core`, and so the queue rank, is not stable across batch sizes. The August numbers were computed on 0.50 Mb. `bathsearch` has `-Z <x>` (database size in Mb for E-value calculation) and `-T <x>` (bit-score threshold); either would remove the dependence. Not changed: it alters the gate, and Clément decides.

### Resolved the same evening [D, V]

Clément chose `-Z`. `lhfseeds/domains.py` now passes `-Z 1.037627` (`SEARCH_SPACE_MB`) to `bathsearch`. BATH's default search size is the size of the FASTA in Mb: on the August file (464 models, 1,037,627 bp) `-Z 1.037627` returns the same 495 hits with identical E-values, and `-Z` at twice that doubles them. So the August scan was on 1.04 Mb, not the 0.50 Mb written above and in the `domains.py` module docstring (that figure is the 235 gap_aware consensi alone).

With the fixed size: the August top 20 and the 86 tier A rows (`n_core`, `lhf_pass`) are unchanged; in the no-REPET run no model changes `n_core`, tier or `lhf_pass` against the 210-cluster tables (BATH hits 473 -> 470), so the numbers of the update section stand. 53 tests pass. `rm2_baseline/with_repet` was rerun with the fixed size: same counts as in the B4 table.

## Update: A3, A4, A5 done (hold lifted by Clément, 14 Dec) [V]

TE-Aid `v2` at 49bb311 (merge of PR #34), level with origin. Flags that changed since August: the family is `-n/--family` (`-f` is now the full-length fraction); `--repeatpeps` is optional (TE-Aid fetches RepeatPeps itself). On its first run TE-Aid installed its own RMBlast 2.17.1 (186 MB), RepeatPeps from Dfam 4.0 (61 MB download) and BATH 2.0.0-rc9 under `~/.teaid/`; that run took 7 min 36 s, later ones seconds.

- **A3** `tools/run_teaid_queue.py`: 20 seed sheets (`--stk ... --pipeline --seed-qc`, 65 s) in `teaid/seeds/`, and 93 of 95 member sheets in `teaid/members/<tool>/` (one batch per tool, BED16 + library). Not drawn: `pantera:Unknown_466-fGobNig` (cluster 1065) and `pantera:TcMar-Tc1_12-fGobNig` (cluster 900), absent from `libs/GCA_951799975.1.fGobNig-pantera-pass.fa`. `teaid/teaid_runs.tsv` lists every sheet. Pantera members were not drawn in August; the library mapping for pantera is my choice [I].
- **A4** `tools/dfam_hits.py` (run with TE-Aid's interpreter; calls `teaid.knowntes.search`): `lhf/dfam_hits.tsv` for the 39 queue consensi against Dfam 4.0 curated families (30,646 families), 1 min 43 s. All 39 have a hit. Columns: best family (highest score), class, identity (100 − % substitutions), fraction of the consensus in the best alignment, fraction covered by all alignments to that family. Warning: the highest-scoring hit can be short. `c00944_gap_aware_single` (TP `LTR`, 13,213 bp) has best hit `iRic2.6.1361L` (LINE/L2) covering 1.3% of the consensus.
- **A5** `tools/build_curation_index.py`: `runs/norepet/GCA_951799975.1/curation_index.html` (20 rows, 113 links, all resolve), `curation_queue.tsv` (queue + Dfam columns + tools), `curation_decisions.tsv` (empty `verdict`, `curator_class`, `accepted_source`, `minutes`, `rejection_reason`, `notes`; never overwritten by a rebuild).

More requests for TE-Aid (B5), from building the dashboard:

5. `--stk` single runs write no `results.tsv`; only batch mode does. A manifest for single runs would remove the need to parse the Stockholm ID to find the sheet.
6. The sheet's file name comes from the seed's `#=GF ID`; an option to set the output stem would help a caller.
7. A way to run a batch over many Stockholm files (one seed per file) in one call.

Third batch started: the remaining 518 candidates (`batch_remaining.tsv`: TIR 197, LINE 147, LTR 139, Helitron 16, PLE 8, SINE 5, DIRS 4, TE 2), logs `logs/stage{1,2}_remaining.log`. When it ends: rerun `tools/lhf_queue.py`, `tools/dfam_hits.py`, `tools/run_teaid_queue.py` for any packet new in the head, and `tools/build_curation_index.py`.

## Update: B3 implemented for tasks 1, 2, 3, 4, 7 (Clément accepted the selections, 14 Dec) [D, V]

Clément accepted the seven selections of `docs/REUSE_DECISIONS.md` and asked for a credit table in `README.md` for everything not his own. Done: `README.md` ("Credits"), `docs/CREDITS.md` (file read, commit, copied or reimplemented, changes), and a source line in each docstring of `lhfseeds/structure.py`. Citations were checked against each tool's README or LICENSE.

Code: `lhfseeds/structure.py`, `tools/structure_evidence.py`, 13 tests (66 pass in all). No GPL code copied. One pattern (AnnoSINE's A box / B box regular expression, MIT) is copied; GraffiTE's TSD and tail rules (MIT) are rewritten in Python.

Run on the 211 gap_aware models of the 210 built clusters (4 min 26 s, none failed): `lhf/structure.tsv`, `lhf/nonautonomous_queue.tsv`. The curation index has a new column, "Structure (computed, uncalibrated)".

Numbers [V, from those two files]:

- Models with at least 5 copies usable for a TSD search: 153 of 211; with none: 35. A copy is usable when its annotating tool placed both ends of its own consensus within 20 bp and that consensus is within 10% of the rebuilt length (this drops RepeatModeler's internal-region LTR entries).
- Tier A models with at least 5 such copies: 20 of 42. Median share of copies passing the TSD rule 0.84; median in the swapped-flank control 0.00.
- Terminal repeats: LTR found on 35 models (33 of order LTR, 1 TIR, 1 Unknown), TIR on 51 (TIR 18, Unknown 18, RC 7, LINE 4, LTR 3, SINE 1). tRNA-SINE pattern on 15.
- Non-autonomous queue (tiers E and F, 152 models): structure fits MITE 47, SINE 5, TRIM 2, none 98. Score 4: 7 models; 3: 58; 2: 87. TSD support: 18.
- Examples from the head of that queue: `c00862` (DNA/hAT, 512 bp, 3,115 full-length loci) TIR 12 bp, modal TSD 8 bp, 82% of 60 copies pass against 12% swapped; `c00467` (Unknown, 328 bp) modal TSD 8 bp, 80% against 12%.

Deviations from the accepted selections, and limits [V unless marked]:

- **Task 5, depth step: not implemented.** The stage 2 alignment is trimmed to the element, so depth has no step at the ends to find. `end_support` reports instead the share of copies that reach each consensus end and the 5' truncation. The depth step belongs with task 6 (flanked alignment).
- **Task 6: not started.** It changes stage 2 and adds compute.
- **Task 7, tandem fraction of the consensus: not implemented.** Neither ULTRA nor TRF is installed on this Mac. The simple-flank test is in.
- TIR tolerance (20 bp at each end, blastn-short in place of a wavefront alignment) and the three TSD-support thresholds (3 copies, margin 0.25 over the control, half at the modal length) are mine and uncalibrated [I].
- Short TIR calls (12 to 18 bp) appear on models classed LINE/RTE and RC; whether they are real is for the curator.
- Tail orientation: copies are oriented by the tool that annotated them. If tools disagree on strand, a family's tail is split between "A at 3'" and "T at 5'".
- TcMar cluster 900: TIR 41 bp at 100%, TA on both sides in 3.5% of 57 copies; the 4 to 20 bp search is not the right test for a 2 bp TSD, and the annotated boundaries may include the TA [I].
- Models with no usable copy for TSD include queue ranks 6 and 16.

Third batch (518 candidates) still running at the time of writing.

## Update: all 728 candidates built; final tables [V]

Third batch: 518 clusters, stage 1 in 12 min, stage 2 in 3 h 17 min, 1 lint error in 1,036 packets, 0 tracebacks (`logs/stage{1,2}_remaining.log`). All 728 no-REPET candidates now have packets. **These numbers replace every earlier count in this handout.**

- `lhf/lhf_tiers.tsv`: 1,458 models from 728 clusters. All modes: A 166, B 42, C 69, D 71, E 9, F 1,101. gap_aware (729 models): A 83, B 21, C 35, D 36, E 4, F 550.
- `lhf/lhf_queue.tsv`: **78** LHF-grade gap_aware models (LTR 62, LINE 12, RC 2, TIR 2). It was 39 on the August-descended clusters: the 518 clusters not built in August hold as many LHF-grade models as the 210 that were.
- No model built earlier changed `n_core` or tier when 1,036 consensi were added to the BATH scan (the `-Z` fix holds).
- `lhf/lhf_queue20.tsv` (60% cap): LTR 12, LINE 7, RC 1. 12 packets entered and 12 left, among them both TIR models (TcMar cluster 900, PiggyBac cluster 499), which the cap's "first 8 of the other orders" no longer reaches because LINE models with 3 core domains outrank them.
- Of the August top 20, 8 are in the new top 20 and 16 are still LHF-grade (`lhf/top20_old_vs_new.tsv`).

Curation set, so that packets under curation do not disappear: `lhf/curation_set.tsv` = the new top 20 (ranks 1-20, 12 marked "new in the top 20") followed by the 12 that left (ranks 21-32, marked). `curation_index.html` shows these 32. `curation_decisions.tsv` had no entry yet; its 20 rows were kept and 12 appended (`tools/build_curation_index.py` now appends, never rewrites). TE-Aid: 32 seed sheets, 127 of 132 member sheets (5 pantera members absent from the pantera library). `lhf/dfam_hits.tsv`: all 78 queue consensi, none without a hit.

Structural evidence on the 729 gap_aware models (`lhf/structure.tsv`, `lhf/nonautonomous_queue.tsv`):

- At least 5 copies usable for TSD: 504 models; none: 158.
- Tier A with at least 5: 37 of 83; median pass rate 0.80, median swapped control 0.10.
- LTR found on 71 models, TIR on 126, tRNA-SINE pattern on 32.
- Non-autonomous queue: 554 models (tiers E, F). Fit: MITE 110, SINE 8, TRIM 2, LARD 1, none 433. Score 4: 11; 3: 151; 2: 389; 1: 3. TSD support: 52.

RM2 baseline on the 86 tier A clusters (`rm2_baseline/norepet/`): 85 have an RM2 member; 129 RM2 consensi scored, 71 in tier A (69 past the strength cut); 68 clusters with at least one RM2 member in tier A. Length ratio of the longest tier A RM2 consensus to the LHF seed: median 0.885; 12 within ±2%, 52 shorter, 3 longer.

Open: whether the 20-packet head should keep the 60% cap as is now that LINE models fill the non-LTR slots; `min_tools_per_mode`; task 6.

## Update 15 Dec: first curator feedback (Clément) and what changed [D, V]

Clément keeps the 60% cap for the 20-packet head [D]. He will report per family, all at once; `curation_decisions.tsv` is still empty. Four observations of his, and the response:

1. **Seeds were not oriented.** New `lhfseeds/orient.py` and `tools/orient_packets.py`: BATH on every consensus, coding strand = the strand holding 90% of the summed bit score of hits covering half their profile; when hits are on both strands, the tyrosine recombinase profile (`Phage_integrase`) decides if present, else the best catalytic core domain. A minus-strand seed is reverse-complemented in place (Stockholm rows, `#=GC RF`, row ids with the other strand suffix, `consensus.<engine>.fa`); nothing is realigned; `packet.json` records the decision per engine; `aln.<engine>.fa` is not rewritten. Applied to all 1,458 models, both engines (`lhf/orientation.tsv`): refiner 102 flipped, 147 kept, 1,209 with no domain hit and left as they were; mafft 52 flipped, 104 kept, 1,302 no hit. 0 flipped seeds with a lint error or coordinate warning (`stk lint --genome`). Domains on both strands: 1 model (c00089, both modes). After it, all 249 refiner consensi with domains read on the plus strand; no model changed `n_core`, tier, `lhf_pass` or best score; the top 20 is unchanged. Of the 78 queue consensi 37 were flipped; of the 32 curation packets, 13. Clément confirmed this rule on 15 Dec [D]. Not yet inside stage 2: new packets need `tools/orient_packets.py` run after stage 2.
2. **RM2 splits LTR and INT; some rebuilt elements lose the LTR.** Measured on the 62 LHF-grade LTR models (`lhf/structure.tsv` + RM2 library headers): strict LTR found on 50; a direct pair that fails the strict rule on 6; no pair on 6. Of those 12, the cluster has an RM2 `Type=LTR` member in 6 (queue ranks 5, 6, 12, 14, 41, 58) and only `Type=INT` or untyped RM2 members in 6 (ranks 3, 29, 32, 34, 35, 68). Nothing is recovered from RM2 yet; Clément wants to see more cases first.
3. **"No terminal repeat" where TE-Aid shows one.** On the 32 packets TE-Aid named an LTR-like pair on 4 that the strict rule missed (and none the other way). Cause, from the self-alignments: 3 fail only EDTA's 80% identity floor (arms 79.6%, 75.3%, 65.4% identical), 1 has its arms 341 and 550 bp inside the ends. `structure.terminal_repeats` now also reports the best direct and inverted pair under TE-Aid's test (arms do not overlap, bracket half the consensus; no identity floor), with length, identity and distance from each end. The strict calls are unchanged and still feed the non-autonomous score.
4. **TSD on the dashboard.** New `tsd_motif`: consensus of the passing TSD strings at the modal length (a base where 70% agree, else N; reported with 5 strings or more and half the positions a base). The page shows TSD length, the share of passing copies at that length, the motif or "no shared motif", and the TA share when it is 30% or more. 37 of 729 models have a motif; 1 of the 32 packets (rank 15, LINE/RTE, TCCAT).

The index page also states each packet's orientation. 74 tests pass.

## Update 15 Dec (later): curation page, orientation cascade, orientation in stage 2 [D, V]

Clément asked for three things [D]: a cascade to orient models with no domain (poly-A at the 3' end, then the strand of the Dfam hit, then leave as is); orientation inside stage 2; a curation page with a side panel of all candidates, one click to the TE-Aid sheet, Accept and Reject buttons and a comment cell, all written to the decisions table.

**Curation page.** `tools/curation_server.py` (standard library + pandas; listens on 127.0.0.1 only):

    .venv/bin/python tools/curation_server.py --work-dir runs/norepet/GCA_951799975.1 --port 8765

then `http://127.0.0.1:8765/`. `.claude/launch.json` has the same command as `lhf-curation` for the desktop app's browser pane. Left panel: the 78 LHF-grade models of `lhf/lhf_queue.tsv` in rank order, filters All / Top 20 / Pending, a mark per decided packet. Right: the packet's facts (domains, known-TE hit, orientation, structure, TSD), buttons for the seed sheet and each member sheet, Accept, Reject, curator class, accepted source, rejection reason, comment. Keys j/k, a, r. Each change is written at once to `curation_decisions.tsv` (temporary file, then rename) and appended to `curation_decisions.log.tsv`; `minutes` sums the time a packet was open. The table now has 78 rows in queue order, all empty (the earlier 32-row table had no entry). Tested in the browser pane (accept, reject by key, comment with a tab character, filter) and by 4 unit tests; the test entries were removed afterwards. TE-Aid sheets for the whole queue: 78 seeds, 310 of 319 members (9 pantera members not in the pantera library).

**Orientation cascade** (`lhfseeds/orient.py`, `CASCADE = 2`), applied to all packets (`lhf/orientation.tsv`, 18 min 45 s). Refiner seeds, 1,458 models:

| Test that decided | + (kept) | − (flipped) |
|---|---|---|
| Protein domains (first run) | 147 | 102 |
| A tail at the 3' end of the rows | 81 | 40 |
| Best known-TE hit (TE-Aid search, Dfam 4.0 curated) | 361 | 126 |
| Undecided, left as built | 601 | |

MAFFT seeds: 156 by their own domains, 701 follow the Refiner seed of the same packet (strand found by shared 12-mers), 601 undecided. The 4 flipped seeds reported with a lint error are cluster 476 (both modes, both engines), which had the same `missing_required_field` error before the flip. No model changed `n_core`, tier or `lhf_pass`; the queue of 78 is unchanged. Tail rule: A tail on at least 30% of the rows that reach the 3' end, at least 5 such rows, and twice the share of rows with a T tail at the 5' end (mirror for the other strand); thresholds mine, uncalibrated [I]. One check on a known case: the L1 packet of cluster 924, already oriented by its domains, shows an A tail on 13 of 13 rows at the 3' end and none at the 5' end.

**Stage 2.** `orient:` section in `config/pipeline.yaml` and `pipeline.norepet.yaml` (`enabled`, `bath_bin`, `profiles`, optional `known_te_python`, `cpu`). `run_stage2` calls `orient.orient_packets` for the clusters it built, as its last step. End-to-end test: cluster 924 rebuilt into a scratch directory, 4 seeds looked at, 3 reverse-complemented, no lint error or coordinate warning. `tools/orient_packets.py` is now a thin wrapper for packets built earlier. 82 tests pass.

## Update 16 Dec: curation results, source orientation, candidate scores [D, V]

**Curation.** Clément curated all 78 queue packets in the curation page (`curation_decisions.tsv`; 135 minutes in total): 45 accept, 33 reject. Accepted source: LHF seed 18, fastLTR 18, Pantera 8, none named 1. Rejections by what the reason mentions: a good source in the wrong orientation 18 (19 mention orientation), ORFs 21, seed too divergent 6, no LTR or TIR 5. By order: LTR 37 accept / 25 reject, LINE 7 / 5, RC 0 / 2, DNA 1 / 1. He keeps the 60% cap for the 20-packet head [D]. His conclusions [D]: the rebuilt seed is often more divergent from the copies than a tool's consensus, especially for LTR elements; fastLTR is often the best LTR source but in reverse orientation; the rebuilt seed has more ORFs than it should and a simple repair may exist; rebuilding needs research (full-length copies first, subfamily structure across tools); TSD is a good indicator and should exist for non-rebuilt sources; RC elements need a full-length copy threshold. He agreed to steps 1 and 2 below.

**Step 1, source orientation.** `tools/orient_sources.py` runs the cascade on every member consensus of the 78 queue clusters and writes oriented copies (nothing edited in place): `sources/<tool>.oriented.fa`, `sources/<tool>.oriented.bed` (BED16 rows of those families, strand swapped and consensus coordinates mirrored for flipped families), `lhf/source_orientation.tsv`. Of 319 members, 310 are in a library; 95 reverse-complemented (fastLTR 34 of 60, EDTA 27 of 98, RM2 18 of 116, Pantera 16 of 36); 62 undecided (EDTA 34, RM2 28). Member sheets redrawn from these files (`tools/run_teaid_queue.py --sources`, 310 of 319); the curation page marks flipped sources. Check: all 19 rejections that mention orientation have their fastLTR or Pantera member among the flipped ones.

**Step 2, candidate scores.** `tools/score_candidates.py` → `lhf/candidate_scores.tsv`: 388 candidates (78 seeds, 116 RM2, 98 EDTA, 60 fastLTR, 36 Pantera) for 78 packets, 14 min 28 s. Same copies for all candidates of a packet: the loci stage 2 sampled as full length (68 packets), or all sampled copies when fewer than 5 are full length (10 packets). Divergence = 100 − length-weighted % identity of dc-megablast alignments of each copy to the candidate (gap columns count), median over copies. ORFs = stop-to-stop, 300 nt or more, both strands.

Seed against each tool's least divergent consensus of comparable length (0.8 to 1.25 × the seed):

| | fastLTR | Pantera | RM2 | EDTA |
|---|---|---|---|---|
| Packets compared | 56 | 27 | 52 | 41 |
| Tool less divergent by > 0.5 point | 33 | 2 | 26 | 23 |
| Within 0.5 point | 11 | 4 | 14 | 2 |
| Seed less divergent by > 0.5 point | 12 | 4 | 11 | 13 |
| Median divergence, tool / seed (%) | 1.87 / 4.64 | 4.44 / 4.04 | 1.11 / 3.22 | 2.55 / 4.37 |
| Tool's longest ORF longer / seed's longer | 38 / 6 | 20 / 3 | 24 / 12 | 25 / 11 |
| Median longest ORF, tool / seed (aa) | 1,432 / 933 | 1,546 / 871 | 1,335 / 975 | 1,368 / 888 |
| Median ORFs ≥ 300 nt, tool / seed | 8 / 11 | 8 / 12 | 7 / 9 | 8 / 12 |

Against the curator, on the 44 accepted packets with a named source (5.0 candidates per packet on average): the least divergent candidate is the curator's in 23; the longest-ORF candidate in 19 (23 before ties are broken by divergence); the sum of the two ranks in 24. The curator's pick is among the top 2 by divergence in 31 of 42 and by longest ORF in 37 of 42. The 26 accepted tool consensi: less divergent than the seed in 16, longer longest ORF in 21; median divergence 1.07% against 5.12% for the seed of the same packets.

Seeds by outcome (medians of the seed's own measures): accepted as seed (18): divergence 1.78%, longest ORF 1,313 aa, 10 copies end to end; accepted with a tool's consensus (27): 4.92%, 871 aa, 4; rejected (33): 5.11%, 826 aa, 3. Seed divergence ≤ 3%: 31 packets, seed accepted in 14; above 3%: 46 packets, seed accepted in 4. In the 33 rejected packets, the least divergent candidate of comparable length is the seed in 14, RM2 in 11, fastLTR in 5, EDTA in 3, with a median divergence of 1.55% and a median longest ORF of 1,340 aa.

Caveats [I]: the copies were sampled by stage 2 across tools, and each was annotated against some tool's consensus, so a tool's consensus is partly tested on copies it annotated; the seed was built from exactly these copies. ORF counts here are stop-to-stop on both strands and are higher than TE-Aid's. Pantera consensi cover the copies end to end in a median of 0 copies, which I have not looked into.

## Update 16 Dec (later): library mismatch found; candidate selection [V]

**Warning: the Pantera and EDTA libraries on disk do not match their annotations for many families.** `tools/check_libraries.py` aligns the 5 longest annotated intervals carrying a family's name to the library entry of that name (dc-megablast, E 1e-10), for the 310 member consensi of the queue clusters (`lhf/library_vs_annotation.tsv`):

| Tool | All 5 align | Some align | None align |
|---|---|---|---|
| fastLTR (60) | 60 | 0 | 0 |
| RM2 (116) | 111 | 5 | 0 |
| Pantera (36) | 10 | 0 | 26 |
| EDTA (98) | 32 | 29 | 37 |

EDTA's mismatch was known (`HANDOFF_edta_library_mismatch.md`, August: names numbered independently in library and annotation). Pantera's is new: `libs/GCA_951799975.1.fGobNig-pantera-pass.fa` was my choice of library for the Pantera annotation, never confirmed. Example: library `Gypsy_9-fGobNig` (7,439 bp) has no alignment to any of the 69 full-length copies of cluster 1065, where the annotation places it. Consequences: (1) a TE-Aid member sheet for such a family shows the copies of the annotated family (coverage from the BED's consensus coordinates) with the ORFs, dot-plot and protein hits of a different sequence; (2) 6 of the 8 packets accepted with a Pantera source used such an entry (queue ranks 16, 22, 27, 39, 47, 74); (3) Pantera's divergence figures in the step 2 table above are affected: 26 of its 36 candidates had no copy aligned. 48 of the 78 packets have at least one mismatched member. The curation page now flags these members. Pantera is not on GenomeArk (memory note); the right library must come from Clément.

**Selection.** `tools/select_candidates.py` → `lhf/candidate_selection.tsv` and `candidate_scores.annotated.tsv`. Rule: eligible = library entry matches its annotation (the seed always does), at least one copy aligns, length within 0.8 to 1.25 × the seed; then, where the class expects an LTR pair or a TIR and some eligible candidate has it, set aside those without; then lowest sum of two ranks (median divergence of the copies, longest ORF), ties to the lower divergence. Hand-fitted on these 78 packets; untested elsewhere [I].

- The structure step matters: an LTR pair is found on 60 of 60 fastLTR, 32 of 32 Pantera, 56 of 62 seed, 44 of 82 EDTA and 3 of 99 RM2 candidates of LTR-order packets (RepeatModeler's LTR/INT split). Without it the rule picked the curator's source in 24 of 44 accepted packets; with it, 28.
- Against the curator, on the 38 accepted packets whose named source matches its annotation: the proposal is his source in 28; his source is first or second in 36.
- Proposals over the 78 packets: LHF seed 32, fastLTR 29, EDTA 10, RM2 4, Pantera 2, none eligible 1.
- By verdict (medians): accepted packets, proposed candidate 1.45% divergence and 1,366 aa longest ORF (their seed: 3.43%, 1,009 aa); rejected packets, proposed 2.74% and 1,370 aa (their seed: 5.11%, 830 aa). In the 33 rejected packets the proposal is a tool consensus in 22, and has divergence ≤ 3% in 18. In the 19 orientation rejects: fastLTR 9, EDTA 5, seed 4, RM2 1.

The curation page shows the proposal and runner-up with their divergence and longest ORF beside the seed's. 88 tests pass.
