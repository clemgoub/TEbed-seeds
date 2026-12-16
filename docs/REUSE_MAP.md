# Task-level code to reuse from VGP members' tools

Written 14 December 2026 for Clément's decision (brief of 11 December, part B2). Nothing here is implemented yet.

**Later addition, same day:** `docs/REUSE_DECISIONS.md` holds the decision tables (current implementation, selected algorithm, pros and cons per option) and adds GraffiTE v1.1. For tasks 2, 3 and 7 it replaces the proposals below.

## How to read this

Each section covers one task. It lists the candidate code found in the survey, what LHF and TE-Aid v2 do today, and four routes: (1) use their code, (2) reimplement the algorithm, (3) keep ours, (4) develop a new method. "My proposal" is a suggestion for you to accept or change.

A candidate qualifies only if it works on what a packet already holds: the consensus, the alignment of copies, the copies with 500 bp flanks, and the copy table. Code that needs a BLAST against the genome or an extension step is listed with that limit.

**Evidence.** Four survey agents read the sources on 14 December and gave file and line for each claim. Their notes are in `docs/reuse_survey/`. I rechecked eight claims against the code myself; they are marked ✔ below. The rest I have not rechecked. The author names for EDTA and TIR-Learner in the table below are from memory and need confirming before they go into `docs/CREDITS.md`. Nothing was run. What TE-Aid does today comes from its `README.md` and `docs/BRIEF_v2.md` at commit `f94e30f`.

## Sources and licenses

| Tool | Commit read | License | Authors to credit |
|---|---|---|---|
| TEtrimmer | `8a14b0f` | GPL-3.0 | Qian et al. 2025, Nat Commun 16:8429 |
| MCHelper | `cd80885` | GPL-3.0 | Orozco-Arias et al. 2024, Genome Res 34:2256 |
| RepeatViewer | `d2f9a88` | **none stated** ✔ | Jiangzhao Qian, Abdullah El-nagish |
| EditBrowser | `aa997d2` | GPL-3.0-or-later | Jiangzhao Qian |
| EDTA | `1863b32` | GPL-3.0 | Ou et al.; Lu et al. 2026 preprint |
| TIR-Learner v4 (KGerhardt fork) | `6a68c5e` | GPL-3.0 | Su et al.; Kenji Gerhardt |
| TSD-searcher (KGerhardt) | `7999438` | **no license file** ✔ | Kenji Gerhardt |
| grfmite-rs, tirvish_rs (KGerhardt) | `2c90e8e`, `e67115a` | GPL-3.0 | Kenji Gerhardt |
| AnnoSINE_v2 (KGerhardt fork) | `5faeebb` | MIT | Yang Li et al. |

I am not a lawyer. These are the license facts as I read them.

If we copy code from a GPL-3.0 tool (route 1), the file that holds the copy becomes GPL-3.0. TE-Aid is MIT, and TEbed-seeds has no license file. Copying GPL-3.0 code into either is your decision, and you can also ask the authors for other terms.

RepeatViewer has no license at its current commit. Its authors added a GPLv3 `LICENSE` and deleted it twice, the last time on 17 September 2026. As I understand it, code published with no license gives others no right to reuse it. Several RepeatViewer backends say in their docstrings that they are ports of TEtrimmer (GPL-3.0).

TSD-searcher has no license file either, so route 1 there needs a license or written permission from Kenji Gerhardt.

Route 2 copies no code. Each reimplemented piece still gets a credit in `docs/CREDITS.md` and in its docstring, as the brief requires.

About EDTA's branches: `EDTA2` is not ahead of `master`. It is an older state (last commit 25 November 2024) that `master` contains, and it differs mainly by Nextflow files that `master` dropped. Kenji Gerhardt's fork is 138 commits behind upstream. Its `blastn-rs` branch adds one commit that lets EDTA call his Rust BLAST and changes no algorithm. EDTA bundles no third-party tools; it calls TIR-Learner, AnnoSINE_v2, HelitronScanner and the others from the path.

## 1. Terminal inverted repeats and long terminal repeats on a consensus

| Candidate | What it does | Fits a packet? |
|---|---|---|
| EDTA `bin/ltrbound_denovo.py` `bounds()` ✔ | Self-BLAST of one sequence. Keeps an off-diagonal hit that starts within 5% + 50 bp of the 5′ end and ends within the same distance of the 3′ end, at least 80 bp long and 80% identical. Returns the two LTR lengths. | Yes |
| TEtrimmer `functions.py` `check_terminal_repeat` | Self-BLAST. LTR if a direct hit of 150 bp or more spans to within 3,000 bp of the full length; TIR if an inverted hit of 50 bp or more spans to within 2,000 bp. No identity threshold. | Yes, but the 2,000 and 3,000 bp slack assumes a consensus that still carries flanks |
| MCHelper `find_TRs2` | Self-BLAST. LTR or TIR if a hit of 10 bp or more has one end in the first 10% and the other in the last 10%. No identity threshold. | Yes |
| TIR-Learner `wfa_align` | Aligns the first half against the reverse complement of the second half. TIR of 10 bp or more at over 80% identity, anchored at the two ends. Adds a start motif per superfamily. | Yes, if the consensus ends are exact |
| TSD-searcher `operate(is_TIR=True)` | Suffix-array seeds between the first 70 and last 50 bp, extended with mismatches. | Yes; tolerates inexact ends |
| grfmite-rs, tirvish_rs | Ports of GRF and `gt tirvish`. | Partly: both discard a candidate that has no TSD, so a bare consensus returns nothing |
| RepeatViewer `terminal_repeat_detect.py` | Self-BLAST with length, identity and spacing limits per repeat type. | Yes, but no license |

### Today

LHF does not test for terminal repeats. TE-Aid v2 draws a self dot-plot and reports "terminal-repeat candidates" (LTR-like, TIR-like) on the sheet; it writes no table.

### Routes

1. Copy `ltrbound_denovo.bounds` (about 40 lines, GPL-3.0) and `wfa_align` (GPL-3.0, needs the `wfa2py` library).
2. Reimplement both rules on a self-BLAST the pipeline runs once per consensus.
3. Keep TE-Aid's dot-plot candidates as the only evidence. They are not in any table, so the queue cannot use them.
4. Not needed, since the existing rules cover the task.

### My proposal: route 2

Use EDTA's LTR rule and TIR-Learner's TIR rule, with the tolerance at the ends taken from the EDTA rule (5% + 50 bp) for both, because an LHF consensus is not guaranteed to end on the exact base. Report repeat length and identity as evidence columns.

## 2. Target-site duplications from flanked copies

| Candidate | What it does | Fits a packet? |
|---|---|---|
| TSD-searcher (whole file) | Per copy: finds the best short repeat between a window left of the element and a window right of it. Suffix-array seeds of 5 bp or more, extension with up to 1 or 2 mismatches, a score, and rejection of A/T-only candidates. | Yes, per copy, on the flanked copies. No superfamily knowledge. No license. The survey lists four small defects in the code. |
| TIR-Learner `check_tsd` ✔ | Compares the 10 bp on each side of the element. Requires a minimum TSD length per superfamily (hAT 8, Mutator 7, PIF-Harbinger 3, others 2) and a motif for two (`T[TA]A` for PIF-Harbinger, `TA` for Tc1-Mariner). | Yes, if boundaries are exact and the superfamily is known |
| TEtrimmer `TSD_search.py` ✔ | Per copy: exact repeats from 4 bp between 100 bp windows at the two boundaries of an alignment that includes flanks. Then across copies: drops a location where the TSD strings are too similar to each other (mean Jaccard of 2-mers above 0.3), on the reasoning that real TSDs differ between copies. | Yes, on an alignment with flanks. TEtrimmer itself does not call it; only the RepeatViewer interface does. |
| grfmite-rs `detect_tsd`, tirvish_rs | Exact match of 2 to 10 bp at the boundaries. | Yes, trivial |
| MCHelper | No TSD code. | n/a |

### Today

LHF keeps 500 bp flanks for this purpose and does not search them. TE-Aid v2 lists TSD detection as not done (`README.md` line 44).

### Routes

1. Use TSD-searcher as a dependency or copy it. This needs a license from Kenji Gerhardt first.
2. Reimplement. Per copy, search the flanks next to the boundaries the alignment gives for that copy (TSD-searcher's and TIR-Learner's logic). Across copies, report the modal length and the fraction of copies that agree, and apply TEtrimmer's test that the duplicated strings differ between copies.
3. Nothing to keep.
4. One new element, described in my proposal.

### My proposal: route 2 with one new element

Each existing method has a shortcoming for LHF. TSD-searcher and `check_tsd` score one copy at a time and give no family-level answer. `check_tsd` and the GRF and tirvish versions need exact boundaries, and an LHF consensus may be a few bases off. TEtrimmer's version needs the flanks inside the alignment, and LHF aligns the elements without them. The new element would be a search over a small offset at each end (for example −5 to +5 bp), choosing the pair of offsets at which the most copies show a duplication of the same length. That gives a TSD length, the support for it, and a boundary correction, and it fills Dfam's `#=GF TD` field. I have not tested this idea.

## 3. Poly-A tails and other SINE or LINE end signals

| Candidate | What it does | Fits a packet? |
|---|---|---|
| TEtrimmer `find_poly_a_end_position` | Scans the last 40% of the consensus from the 3′ end for a run of 10 A with one interruption allowed. Accepts it only if the 100 bp after the run are unconserved in the alignment. | Scan: yes. The confirmation needs an alignment that includes flanks. |
| MCHelper `find_TRs2` | 10 of the terminal 11 bases are A or T, at either end, then extended inward. | Yes, consensus only |
| AnnoSINE `hyperSINEfinder.py` | Pattern for tRNA-derived SINEs: A box `[GA][CGA]TGG`, 25–50 bp, B box `GTTC[AG]A`, 20–500 bp, then 6 or more A or T. | Yes, as a pattern on the consensus. MIT. |
| TSD-searcher `is_polyAT` | Flags runs of 5 or more A or T, so that a poly-A tail is not called a TSD. | Yes |
| EDTA | No LINE or poly-A code of its own. | n/a |

No tool measures the tail across copies, looks for the 3′ microsatellite of some LINEs, or tests for the 5′ truncation that LINE copies show.

### Today

LHF and TE-Aid v2 have no end-signal test.

### Routes

1. Copy the AnnoSINE pattern (MIT: keep the copyright notice) and TEtrimmer's scan (GPL-3.0).
2. Reimplement the consensus scan and the A box and B box pattern.
3. Nothing to keep.
4. One new measure, described in my proposal.

### My proposal: route 2 for the consensus scan and the SINE pattern, plus one new measure

The shortcoming of the existing tests is that they read the consensus only, and a consensus tail is one sequence built from many tails of different lengths. The new measure would read the copies: the fraction of copies whose 3′ end, at the consensus boundary, runs into A (or a short repeat unit) for 6 bp or more, and the length distribution of that run. For LINEs it would add the distribution of 5′ start positions along the consensus, which the copy table already holds. I have not tested this.

## 4. Structural rules for non-autonomous classes

| Candidate | Rule | Source |
|---|---|---|
| MCHelper `decision_tree_rules` ✔ | **TRIM**: terminal direct repeat, no coding domain, length ≤ 2,500 bp, at least 2 full-length copies. **LARD**: the same with length > 2,500 bp. **MITE**: terminal inverted repeat, no coding domain, at least 2 full-length copies, no length limit. **SINE**: no coding domain, poly-A of 10 or more, at least 2 full-length copies. | `MCHelper.py` 815–872, 950–959 |
| EDTA `rename_tirlearner.pl` ✔ | A TIR element is a **MITE** if it is 600 bp or shorter, otherwise DNA. Coding capacity is not checked. | lines 10, 24–28 |
| AnnoSINE | **SINE**: A box, B box and tail as in task 3, with a TSD. | `hyperSINEfinder.py` |
| TEtrimmer, RepeatViewer, EditBrowser | No rules. The class names appear as labels or parameter presets only. | n/a |

The survey found these rules in the code. I did not read the methods section of the paper, so I cannot say whether the paper and the code agree on every threshold. One detail in the code differs from its own message: the complete-LTR rule requires more than 3 domains (so 4), and the message says "at least 3" (lines 834–840).

### Today

LHF's tiers E and F hold these models. Tier E is "SINE at expected size" (700 bp or less); tier F is "too short for class". Neither tier uses structural evidence.

### Routes

1. Copy the MCHelper decision tree (GPL-3.0). It is tied to MCHelper's tables, so little of it would transfer as code.
2. Reimplement the rules as a table of conditions over evidence columns from tasks 1, 2, 3, 5 and the BATH domain scan LHF already runs.
3. Keep tiers E and F as they are, with no ranking inside them.
4. Not needed for the rules. The inputs to the rules come from tasks 1–3.

### My proposal: route 2

Take MCHelper's four rules, with EDTA's 600 bp limit reported as a column (MITE-scale or not) and not as a gate, since MCHelper sets no limit and the two tools disagree. Rank the non-autonomous queue on the number of structural conditions met (terminal repeat, TSD support, end signal, no core domain), then on full-length copies. Models keep their tier, as you decided.

## 5. Full-length copies and coverage along the consensus

| Candidate | Rule | Fits a packet? |
|---|---|---|
| MCHelper `count_flf_fasta` ✔ | A BLAST hit is full length if its aligned length is at least 94% of the consensus. | Rule yes; the code runs a genome BLAST |
| EDTA `find_flTE.pl` | A RepeatMasker hit is full length if it covers at least 80% of the consensus with divergence ≤ 20% and insertions and deletions ≤ 10% each. | Rule yes; the code reads a `.out` file |
| TEtrimmer `GenomeBlastCoverage` | Builds depth along the consensus, finds the two positions where depth steps up or down at least 5-fold, and counts hits that span both within 20 bp. | Arithmetic yes; the code runs a genome BLAST |
| AnnoSINE `process_blast_output_1` | Depth along the candidate; the element is the run of positions at or above 15% of the copy number. | Arithmetic yes; the code runs a genome BLAST |
| TE-Aid (v1 logic, ported in RepeatViewer) | Full length at 80% of the consensus, mid length at 50%. | n/a |

### Today

LHF's `near_full_length` (stage 1) requires a copy to reach both consensus ends within 20 bp and to span 80% of the length. Stage 2 reports `n_loci_full`, `alignment_rows` and `median_depth` per packet. TE-Aid v2 draws coverage and counts full-length copies from the annotation, with `-f` as the threshold.

### Routes

1. Not useful: each candidate's code is tied to its own BLAST call.
2. Reimplement TEtrimmer's depth-step rule on the depth LHF already computes from its alignment.
3. Keep `near_full_length`. It is already stricter than the 80% and 94% rules, because it also requires both ends.
4. Not needed.

### My proposal: route 3 for the count, route 2 for one added column

Keep our full-length count. Add the positions of the two depth steps (TEtrimmer's rule) and their distance from the consensus ends, so that a curator can compare the consensus ends with where the copies start and stop.

## 6. Scoring alignment columns to find boundaries or poorly conserved regions

| Candidate | What it does | Fits a packet? |
|---|---|---|
| TEtrimmer `CropEnd`, `CropEndByGap`, `remove_gaps_with_similarity_check`, `DefineBoundary` | Per column: majority-base fraction and gap fraction. Drops a column with fewer than 5 bases, more than 80% gaps, or 40–80% gaps and a majority fraction under 0.7. Crops each row inward to the first 40-column window whose summed column frequency exceeds 28. Boundary = first and last window of 4 consecutive conserved columns in the 80% consensus. | Yes. Takes an alignment only. |
| MCHelper `process_maf` | Per column: the fraction of sequences that carry the majority base at this column and the previous one. Cut-off = mean − 2 SD of that score. Trims each edge inward until enough consecutive columns pass. Declares an end reached when more than 100 poorly conserved columns lie outside the span. | Yes. Takes an alignment of flanked copies. |
| RepeatViewer `msa_fast.py`, `boundary_predict.py` | Ports of the TEtrimmer functions with the same thresholds. | Yes, but no license |
| EDTA and KGerhardt repositories | Nothing. | n/a |

### Today

LHF calls a column a consensus column when at least half the rows have a base there (`min_match_occupancy: 0.5`) and flags `possible_overextension` when the rebuilt consensus exceeds 1.5 times the median member length. It does not score conservation. TE-Aid v2's seed-QC row draws alignment depth.

### Routes

1. Copy TEtrimmer's functions (GPL-3.0); they are self-contained.
2. Reimplement the per-column scores and the two boundary rules (TEtrimmer's windows, MCHelper's paired-column score).
3. Keep occupancy only.
4. Not needed, since two methods exist and both take our input.

### My proposal: route 2, and it needs one change to stage 2

Both methods find a boundary as the place where conservation falls, so they need the flanks in the alignment. LHF aligns the elements without flanks. I would add an optional second alignment per packet that includes 100 bp of flank on each side, and compute both tools' boundary on it. The output is evidence columns (boundary position by each rule, distance from our consensus ends), not a change to the consensus. The extra alignment costs time on long elements: stage 2 took 1 h 40 min for 47 clusters on this Mac.

## 7. Flagging false positives

| Candidate | Rule | Fits a packet? |
|---|---|---|
| MCHelper `filter_bad_candidates` | TRF on the consensus; drop if tandem repeats cover 60% or more. Drop any consensus that hits a set of reference-gene HMMs or rRNA HMMs. | Yes; needs TRF and a gene HMM set |
| EDTA `cleanup_tandem.pl` | Drop any sequence TRF reports at a minimum score of 3,000 (EDTA's setting). | Yes; needs TRF |
| EDTA CDS purge (`EDTA.pl` `RM_mask`) | Mask the library with a CDS set; drop an entry that is 30% CDS or more. LTR, LINE and SINE entries are exempt. | Yes; needs a CDS set for the species |
| EDTA `flanking_filter.pl` `count_base` | A 30 bp flank is "simple" if its two commonest bases make up 85% or more. | Yes, on our flanks |
| grfmite-rs `filter_low_complex` | GC of each arm within 0.2–0.8, no homopolymer of 8 or more, and a compression-based complexity score for the element. | Yes |
| AnnoSINE | TRF: drop if repeat units cover half the sequence. | Yes |
| EditBrowser `tandem.py` `find_period` | Finds the period of a tandem sequence from the commonest distance between identical words. | Yes; could flag a satellite-like consensus |
| TEtrimmer | No low-complexity or host-gene filter. | n/a |

No tool filters rRNA except MCHelper, and no tool tests for tRNA.

### Today

LHF's stage 0 gate G4 rejects a cluster when more than 30% of its footprint overlaps the tandem-repeat tools' annotation (`max_tandem_overlap: 0.30`). The domain gate puts oversized models with no core domain in tier D as "suspect chimera/rDNA". There is no host-gene test. TE-Aid v2's protein row and known-TE rows show what a consensus matches and decide nothing.

### Routes

1. Copy MCHelper's filter (GPL-3.0). It shells out to a Linux TRF binary and would need changes on macOS.
2. Reimplement: tandem fraction of the consensus as a column, and the flank test from EDTA.
3. Keep G4 and tier D.
4. Not needed for tandem content.

### My proposal: route 3 plus two columns by route 2

G4 already draws on the tandem callers run on the genome (FasTAN, Satellome, TRF). Add the tandem fraction of the consensus (TRF, MCHelper's 60% as the reference value) and EDTA's simple-flank fraction as columns. A host-gene test needs a decision from you first: which gene set for the goby (a BUSCO lineage, as MCHelper uses, or the annotation's CDS, as EDTA uses). I have not checked which exists for this assembly.

## Decisions I need

1. For each of the seven tasks: accept my proposal, or name another route.
2. Whether to ask Kenji Gerhardt for a license on TSD-searcher, and Jiangzhao Qian and Abdullah El-nagish for one on RepeatViewer. My proposals copy code from neither, so this matters only if you prefer route 1 somewhere.
3. Task 6: whether to add the flanked alignment to stage 2.
4. Task 7: which gene set to use for a host-gene test, or to leave that test out.
5. A license for TEbed-seeds. Route 2 needs none, but the repository has no license file at all.
