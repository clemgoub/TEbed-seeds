# Decision tables for the task-level reuse

Written 14 December 2026 for Clément. It follows `docs/REUSE_MAP.md`, which holds the survey, and adds GraffiTE v1.1. For tasks 2, 3 and 7 this document replaces the proposals made there.

## How to read the tables

You have two decisions per task. The first is the route: use their code, reimplement, keep ours, or build something new. The second is whether the algorithm I selected is worth having, compared with what LHF or TE-Aid does today and with the alternatives.

Each task has one table. The first row is what we do today. The row marked **selected** is my proposal. The other rows are the alternatives I would consider. The "Kind" column says whether the option exists in our code, reuses someone's algorithm, or is new.

The last column, "Against today", is my expectation: better, on par, or worse than the current state, and why. **None of these expectations has been tested.** They come from reading the code, and each task names the test that would settle it.

Sources are the survey notes in `docs/reuse_survey/` and my own reading of GraffiTE v1.1 (tag `v1.1.0.0`, MIT license, `bin/TSD_Match_v2.sh`, `bin/exact_match.py`, `bin/add_polyA.py`, `bin/annotate_vcf.R`, `bin/repmask_vcf.sh`).

## What GraffiTE v1.1 adds

GraffiTE is MIT, so its code can be copied into TE-Aid (MIT) or TEbed-seeds with the copyright notice and no other condition. Four pieces bear on the tasks:

- TSD search (`TSD_Match_v2.sh`, `exact_match.py`). It finds exact matches of 4 to 20 bp between the 5′ junction and the 3′ junction of one insertion, and scores each by its distance from the junction. A match shorter than 6 bp counts only if it sits on the junction. The comments report a control in which the 3′ window of each insertion was swapped for another's: the rule passed a match in 72% of swapped pairs before the short-match rule and 36% after.
- Poly-A call (`add_polyA.py`). A tail is a window of 8 bp or more with at least 80% A, ending within 5 bp of the 3′ end, tested with and without the TSD copy trimmed.
- L1 5′ inversion (`annotate_vcf.R`). An L1 copy made of two fragments on opposite strands, in the order that twin priming produces.
- Tandem content (`repmask_vcf.sh`). ULTRA on each sequence, reported as the fraction of the sequence that tandem repeats cover.

GraffiTE works on one insertion at a time, with exact breakpoints from a variant call. An LHF packet has many copies of one family and boundaries that may be a few bases off, so each piece needs a step that combines the copies.

## 1. Terminal repeats (LTR and TIR) on the consensus

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| Today | Existing (TE-Aid v2) | Self dot-plot on the sheet, with "LTR-like" and "TIR-like" candidates named in the text. No table, no lengths. LHF itself tests nothing. | Already there. A curator reads the dot-plot directly. | The queue cannot rank on it. No identity or length is reported. | n/a |
| **Selected** | Reuse, reimplemented: EDTA `ltrbound_denovo` for LTR, TIR-Learner `wfa_align` rule for TIR, both with EDTA's end tolerance (5% + 50 bp) | One self-BLAST per consensus. LTR: a direct repeat of 80 bp and 80% identity or more that starts near the 5′ end and ends near the 3′ end. TIR: an inverted repeat of 10 bp and 80% or more at the two ends. Output: repeat type, lengths, identity, distance from each end. | Two thresholds each, both with an identity floor. Tolerates inexact ends. One BLAST call serves both rules. | TIR-Learner's rule was written for exact ends; I am loosening it, and that is untested. Short TIRs (10 to 20 bp) will give false calls on AT-rich ends. | **Better** for the queue, because it produces columns. **On par** for a curator looking at one sheet. |
| Alternative A | Reuse, reimplemented: MCHelper `find_TRs2` | Any self-BLAST hit of 10 bp or more with one end in the first 10% and the other in the last 10%. | Simplest. It is the rule MCHelper's class decisions were built on. | No identity floor and a 10 bp minimum for LTRs too. I expect many false LTR calls. | Better than today for ranking, worse than the selected option on specificity. |
| Alternative B | Reuse, reimplemented: TEtrimmer `check_terminal_repeat` | LTR 150 bp or more, TIR 50 bp or more, no identity floor, 2,000 to 3,000 bp of slack at the ends. | Published with TEtrimmer. | The slack assumes a consensus that still has flanks. A 50 bp TIR minimum misses most MITE and Tc1 TIRs. | Worse than the selected option for short elements. |
| Alternative C | Dependency: `tirvish_rs`, `grfmite-rs` | Full TIR finders. | Maintained by the EDTA team. | Both drop a candidate with no TSD, so a bare consensus returns nothing. GPL-3.0 binaries. | Not usable on a consensus. |

**Test that would settle it:** run the selected rule and alternative A on the Dfam curated families of known structure (TE-Aid already holds them) and count correct and false calls per class.

## 2. Target-site duplications

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| Today | None | Stage 2 writes `copies.flanked.fa` with 500 bp flanks and does not search it. TE-Aid lists TSD detection as not done. | n/a | No TSD evidence at all, and Dfam's `TD` field stays empty. | n/a |
| **Selected** | Reuse (GraffiTE `TSD_Match_v2` scoring, MIT, your own code) plus a new step across copies | Per copy: GraffiTE's search between the two junctions, with its score and its short-match rule. Across copies (new): the modal TSD length, the fraction of copies that agree with it, and TEtrimmer's check that the duplicated strings differ between copies. Calibrated with GraffiTE's swapped-flank control, rerun on goby copies. | No license question. The junction score already tolerates a boundary a few bases off (it passes scores up to 5), so my earlier "offset search" is not needed. The swapped-flank control gives a false-call rate to report with every call. | Exact matches only, so an old family with mutated TSDs loses support. Written for 4 to 20 bp; a 2 bp TSD (Tc1-Mariner `TA`) is below its minimum and needs a separate rule. The cross-copy step is new and untested. | **Better**: evidence where there is none. |
| Alternative A | Reuse, reimplemented: TIR-Learner `check_tsd` | The 10 bp on each side, with a minimum length per superfamily (hAT 8, Mutator 7, PIF-Harbinger 3, others 2) and a motif for two superfamilies. | Covers 2 and 3 bp TSDs through the superfamily table. Allows mismatches. | Needs exact boundaries and a known superfamily. TIR elements only. | Better than today for TIR packets; worse than the selected option where boundaries are inexact. A good complement: use its table to interpret the length the selected option finds. |
| Alternative B | Dependency or reimplementation: Kenji Gerhardt's TSD-searcher | Suffix-array seeds, extension with one or two mismatches, a score, rejection of A/T-only strings. | Allows mismatches. Handles poly-A next to the TSD. | No license file. The survey lists four defects in the code. Scores one copy at a time. | On par with the selected per-copy step, with mismatches as the gain and the license as the cost. |
| Alternative C | Reuse, reimplemented: TEtrimmer `TSD_search` | Exact matches in an alignment that includes flanks, then the cross-copy diversity test. | The diversity test is the one piece no other tool has. | Needs the flanks inside the alignment. TEtrimmer does not call it in its own pipeline. | The selected option already takes its diversity test. |

**Test that would settle it:** on the 20 queue packets, compare the TSD length found with the length expected for the class (4 to 6 bp for LTR elements, variable for LINEs, `TA` for Tc1-Mariner; textbook values, not checked for goby), and report the swapped-flank false-call rate.

## 3. Poly-A tails and other 3′ end signals

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| Today | None | No end-signal test in LHF or TE-Aid. | n/a | SINE and LINE packets carry no structural evidence. | n/a |
| **Selected** | Reuse (GraffiTE `add_polyA` rule, MIT) applied to each copy, plus the AnnoSINE A box and B box pattern (MIT) on the consensus | Per copy: a window of 8 bp or more, 80% A or more, ending within 5 bp of the copy's 3′ end. Report the fraction of full-length copies with a tail and the tail-length distribution. On the consensus: the tRNA-SINE pattern (A box, spacer, B box, spacer, tail). For LINE packets, add the distribution of 5′ start positions from the copy table. | It reads the copies and not only the consensus. Both sources are MIT. This is the "new measure" of the survey document, and GraffiTE already has the per-copy rule, so less of it is new. | GraffiTE's rule was tuned on human Alu, L1 and SVA. Many non-L1 LINEs end in a short tandem repeat and not in poly-A (from the literature as I recall it, not checked on goby), and the rule will miss those. The A box and B box pattern covers tRNA-derived SINEs only. | **Better**: evidence where there is none. I expect it to be weak for non-L1 LINEs. |
| Alternative A | Reuse, reimplemented: TEtrimmer `find_poly_a_end_position` | A run of 10 A with one interruption in the last 40% of the consensus, confirmed by unconserved sequence after it. | Finds a tail that sits inside an over-extended consensus, and so corrects the 3′ boundary. | Consensus only. The confirmation needs an alignment with flanks. | Better than today; worse than the selected option as family-level evidence, but it does one thing the selected option does not (boundary correction). |
| Alternative B | Reuse, reimplemented: MCHelper `find_TRs2` poly-A | 10 of the terminal 11 bases are A or T, at either end. | Three lines. It is the input MCHelper's SINE rule expects. | Consensus only, and a consensus caller often shortens or drops the tail. | Better than today, the weakest of the three. |
| Extension | New | The same per-copy window with the repeat unit left free (1 to 6 bp), to catch microsatellite tails. | Would cover the LINE families the poly-A rule misses. | New and untested. Easy to confuse with a simple repeat in the flank. | Unknown. |

**Test that would settle it:** on the LINE and SINE packets already built, report the fraction of copies with a tail under the selected rule, and look at ten 3′ ends by eye to see what the rule misses.

## 4. Structural rules for the non-autonomous queue

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| Today | Existing (LHF tiers) | Tier E: SINE of 700 bp or less. Tier F: shorter than the class minimum. No order inside either tier. 152 gap-aware models sit there now (2 in E, 150 in F). | Simple and already reported. | 150 models with nothing to rank them. | n/a |
| **Selected** | Reuse, reimplemented: MCHelper's four rules as a score over evidence columns | TRIM: terminal direct repeat, no coding domain, 2,500 bp or less. LARD: the same, longer. MITE: terminal inverted repeat, no coding domain. SINE: no coding domain and a tail. Each needs 2 full-length copies. The queue ranks on the number of conditions met, with TSD support (task 2) added, then on full-length copies. EDTA's 600 bp MITE limit is a column, not a gate. | Published rules, confirmed in MCHelper's code. They use only columns that tasks 1 to 3 and the existing BATH scan produce. Models keep their tier. | Only as good as tasks 1 to 3. MCHelper's own terminal-repeat rule is looser than the one I selected in task 1, so the counts will not match MCHelper's. "No coding domain" depends on the profile set; ours is TE-Aid's curated Pfam set, MCHelper uses all of Pfam. | **Better**: a ranked list where there is none. |
| Alternative A | Reuse, reimplemented: EDTA's rule | A TIR element of 600 bp or less is a MITE. | One line. | Length only. No test of coding capacity or copies. | Better than today for TIR models only. |
| Alternative B | Use their code: run MCHelper's classifier module | The whole decision tree. | Exactly the published behavior. | Your decision 6 rules out running MCHelper inside LHF, and this module brings its own BLAST and Pfam runs. GPL-3.0. | Not proposed. |

**Test that would settle it:** rank the 152 models, then look at the top and bottom ten in TE-Aid to see whether the order matches a curator's judgment.

## 5. Full-length copies and coverage

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| **Selected: today's count** | Existing (LHF `near_full_length`) | A copy is full length if it reaches both consensus ends within 20 bp and spans 80% of the length. Over-assembled members are handled separately. | Stricter than MCHelper (94% of length, no end test), EDTA and TE-Aid (80% of length, no end test). Already calibrated on this genome in August. | Uses each tool's own consensus coordinates, so it depends on those consensi. | n/a |
| **Selected: one added column** | Reuse, reimplemented: TEtrimmer's depth-step rule | From the alignment depth LHF already computes: the two positions where depth steps by 5-fold or more, and their distance from the consensus ends. | A boundary check that does not depend on the consensus caller. No new alignment needed. | TEtrimmer weights the ten longest hits three times; on an alignment capped at 100 sampled copies the 5-fold step may need retuning. | **On par** for the count, **better** by one independent boundary check. |
| Alternative | Reuse, reimplemented: AnnoSINE's depth profile | The element is the run of positions with depth at or above 15% of the copy number. | Simple. | Tuned for SINE candidates with 100 bp of extension. | On par with the added column, less tested on long elements. |

**Test that would settle it:** on the 20 queue packets, compare the depth-step positions with the consensus ends and list the packets where they differ by more than 20 bp.

## 6. Scoring alignment columns for boundaries

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| Today | Existing (LHF stage 2) | A column is kept when half the rows have a base. A flag when the consensus is 1.5 times the median member length. Refiner and MAFFT consensi are compared. | Cheap. | No conservation score. The alignment has no flanks, so it cannot show where conservation ends. | n/a |
| **Selected** | Reuse, reimplemented: TEtrimmer's column scores and boundary rule, and MCHelper's paired-column score, on a second alignment that includes 100 bp of flank | Per column: majority-base fraction and gap fraction. Boundary by TEtrimmer: first and last 4 conserved columns in the 80% consensus. Boundary by MCHelper: where the paired-column score falls below mean minus 2 SD. Output: both positions and their distance from our consensus ends. Evidence only; the consensus is not changed. | Two published methods that should agree where the boundary is clear. Both take only an alignment. | Needs a second alignment per packet, and stage 2 already took 1 h 40 min for 47 clusters. Aligning flanks of copies from different loci is noisy. | **Better** as a boundary check. Cost: more compute per packet. I cannot say how much more without trying. |
| Alternative A | Reuse, reimplemented: the same scores on the existing alignment, no flanks | Conservation and gap fraction per column, reported as a profile. | No extra alignment. Finds poorly conserved internal regions. | Cannot find a boundary, because nothing outside the element is aligned. | Better than today for internal regions, no help on boundaries. |
| Alternative B | Keep today's, rely on task 5's depth step and task 2's TSD for boundaries | n/a | No new compute. | One fewer line of evidence. | On par. |

**Test that would settle it:** build the flanked alignment for five packets of different classes, time it, and compare the three boundary estimates (TEtrimmer rule, MCHelper rule, depth step).

## 7. False positives

| Option | Kind | What it does | Pros | Cons | Against today |
|---|---|---|---|---|---|
| **Selected: today's gates** | Existing (LHF) | Gate G4 rejects a cluster when more than 30% of its footprint overlaps FasTAN, Satellome or TRF annotation. Tier D holds oversized models with no core domain. | Uses three tandem callers on the genome, already in the track. | Measures the copies' overlap, not the rebuilt consensus. No host-gene test. | n/a |
| **Selected: two added columns** | Reuse, reimplemented | Tandem fraction of the consensus, and EDTA's simple-flank test (a 30 bp flank whose two commonest bases make up 85%). | The first catches a consensus that is itself an array; the second flags copies sitting in simple sequence, where TSD and poly-A calls are unreliable. | Needs a tandem finder on this Mac: neither TRF nor ULTRA is installed. | **On par** as a filter, **better** as context for tasks 2 and 3. |
| Choice inside it | TRF (MCHelper, EDTA) or ULTRA (GraffiTE) | TRF: drop at 60% tandem (MCHelper) or at any hit scoring 3,000 or more (EDTA). ULTRA: fraction of the sequence covered. | ULTRA is what GraffiTE uses and reports a fraction directly. TRF is what the other tools' thresholds are stated in. | Either is one more dependency. | My pick is ULTRA, for consistency with GraffiTE. This is a weak preference. |
| Extension | Reuse (GraffiTE, MIT): L1 5′ inversion flag | A LINE copy in two fragments on opposite strands in twin-priming order. Reported as the fraction of copies. | Explains copies that look rearranged, and it is evidence of retrotransposition. | Written for human L1. It needs fragment-level strand per copy, and I have not checked whether the LHF copy table keeps that. | Unknown. |
| Open | Host-gene test | MCHelper: reference-gene HMMs (BUSCO). EDTA: mask with the species' CDS, drop at 30%. | Both are simple once the gene set exists. | You have to choose the gene set. A CDS set from an automatic annotation contains TEs, and EDTA strips them first. | Better than today if a clean gene set exists. |

**Test that would settle it:** for the tandem column, run it on the 422 models and report how many exceed 60%, by tier.

## Summary of the selections

| Task | Selected | Kind | Source to credit | Expected against today |
|---|---|---|---|---|
| 1 Terminal repeats | EDTA LTR rule + TIR-Learner TIR rule, loosened ends | Reimplement | EDTA; TIR-Learner | Better for ranking, on par for a curator |
| 2 TSD | GraffiTE junction score per copy + new cross-copy step | Reuse (MIT) + new | GraffiTE; TEtrimmer for the diversity test; TIR-Learner for the length table | Better |
| 3 End signals | GraffiTE poly-A rule per copy + AnnoSINE pattern | Reuse (MIT) | GraffiTE; AnnoSINE | Better; weak for non-L1 LINEs |
| 4 Non-autonomous rules | MCHelper's four rules as a score | Reimplement | MCHelper; EDTA for the 600 bp column | Better |
| 5 Full length | Keep ours + TEtrimmer depth step | Existing + reimplement | TEtrimmer | On par, plus one check |
| 6 Column scores | TEtrimmer and MCHelper rules on a flanked alignment | Reimplement, with a change to stage 2 | TEtrimmer; MCHelper | Better, at a compute cost I have not measured |
| 7 False positives | Keep ours + tandem fraction + simple-flank test | Existing + reimplement | EDTA; GraffiTE or MCHelper | On par, plus context |

My suggested order: tasks 2 and 3 first, because LHF has nothing for them today and their sources are MIT. Task 4 needs the columns from tasks 1, 2 and 3. Task 6 is the only one that adds an alignment step to stage 2.
