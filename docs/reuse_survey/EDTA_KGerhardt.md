# EDTA + KGerhardt repos source survey (raw subagent notes, read-only, nothing run)

Paths under ~/Documents/vgp-tool-sources/. V = verified by reading code at file:line. I = inference.

## Corrections (all V)
- EDTA2 is NOT ahead of master. origin/EDTA2 (835f079, 2024-11-25) is an ancestor of origin/master (1863b32,
  2026-11-11). master..EDTA2 = 0; EDTA2..master = 167. (My earlier "167 commits not on master" was a misread.)
- EDTA master has no util/ and bundles no third-party tools; TIR-Learner, AnnoSINE_v2, HelitronScanner,
  LTR_retriever, RepeatModeler, TEsorter are called from PATH (EDTA_raw.pl:198-202, 411, 504, 590, 662, 742).
- EDTA has no LINE detection or poly-A code. LINE module = RepeatModeler + TEsorter + cleanup_tandem.pl
  (EDTA_raw.pl:590-615).
- KG-edta_work/edta_todo.txt is a 582-line table of assemblies, not code.

## Branches and repos
EDTA2 vs master: only on EDTA2 = Nextflow scaffolding (main.nf, conf/, modules/...). Only on master =
bin/ltrbound_denovo.py, update_LTRbound.pl, label_solo_LTR.pl, TE_consistency.py, TE_coverage.py,
summarize_fp.py, cleanup_nested_mmseq.pl, filter_and_format_trf_consensus.pl, run_helitron_scanner.py, ...
KGerhardt fork master: 4e93377 (2025-06-25), 138 behind upstream, 0 ahead.
blastn-rs branch: one commit 2dab5ef (2026-11-28), 30 lines in EDTA.pl; --blast_engine blastn-rs wraps blastn /
makeblastdb to blastn-rs; no algorithm change.

| Repo | What | Language | LICENSE file | Tasks |
|---|---|---|---|---|
| KG-TSD-searcher | TSD or TIR between two short windows (suffix-array seeds + parasail) | Python, one 1,260-line file | NONE | 1, 2, 3 |
| KG-tirvish_rs | Rust port of gt tirvish 1.6.5 | Rust | GPL-3.0 | 1, 2 |
| KG-grfmite-rs | Rust port of GRF -c 1 (MITE) | Rust + pyo3 | GPL-3.0 | 1, 2, 4, 7 |
| KG-TIR-Learner | TIR-Learner v4 | Python | GPL-3.0 | 1, 2, 7 |
| KG-AnnoSINE_v2 | SINE finder | Python | MIT (c) 2021 Yang Li | 2, 3, 5, 7 |
| KG-TEsorter2 | protein-domain TE classifier (pyHMMER, nail -> hmmer -> BATH) | Python | GPL-3.0 | none directly |
| KG-edta_work | assembly to-do table | text | NONE | no |

## 1 TIR / LTR on a single sequence
(A) TIR: tsd_tir_checker.wfa_align, KG-TIR-Learner/TIR-Learner4/app/new_tir_tsd.py:66-122 (caller
blast_new.py:142-150). Split element at len/2, revcomp back half, global WFA align (wfa2py). Walk CIGAR with
rolling identity; last op where identity >0.8 and length >=10, backtrack to last match. Anchored at position 0:
TIR must start at the sequence ends. Motif gate check_tir_conservation (:124-136; patterns :21-38): DTA
[CT]A[AG][ATGC]G; DTC CACT[AG]; DTH G[GA][GC]C; DTM [GC]; DTT CT[ATCG][ATCG]CTC[ATCG][ATCG]T; DTE GG[ATCG][AG][AC];
DTR CAC[AT]ATG; DTP CA[ATGC][AG]G; DTX and NonTIR exempt. Verdict: yes (consensus with exact ends).
(B) TIR: alignment_tsd_tir_finder.operate(l, r, is_TIR=True), KG-TSD-searcher/tsd_searcher.py:1061-1190; windows
first 70 / last 50 bp (:29-34). Verdict: yes; tolerates imprecise ends. No licence file.
(C) grfmite-rs stem_arm, src/lib.rs:186-214: no-indel pairing from both ends inward; longest arm >= min_stem
with mismatches*100 <= percent*arm. Defaults (:31-33) seed 10, seed_mismatch 1, percent 10, TSD 2-10.
TIR-Learner preset (:590-592; grf_new.py:199-201) min_tr 10, percent 20, min_space 10, max_space 5000, indel 0.
Verdict: partly (binary skips short sequences and requires a TSD, :414, :531, :313).
(D) tirvish_rs, src/params.rs:12-52, pipeline.rs:343: seed >=20 exact inverted repeats; X-drop mat 2, mis -2,
ins -3, del -3; arm 10-1000; spacer 10-5000; TSD +-13 bp, length 2-11; similarity >=80. Verdict: partly (drops
pairs with no TSD, tsd.rs:160-175).
(E) LTR: bounds(), EDTA/bin/ltrbound_denovo.py:44-81. blastn -query x -subject x -evalue 1e-5 -word_size 11
-dust no -strand plus -outfmt "6 qstart qend sstart send pident length", 120 s timeout. Keep off-diagonal HSPs
(sstart>qend) with qstart <= 0.05n+50, send >= n-(0.05n+50), length>=80, identity>=80; pick max length*identity.
Output total, left LTR, right LTR length. Docstring claims (not verified): ~1/3 resolve a pair, 96.3% exact.
Verdict: yes. Related: update_LTRbound.pl:80-83; label_solo_LTR.pl:94-118 (solo when overlap with internal
<=100 bp; needs RepeatMasker .out).

## 2 TSD from flanked copies
(A) KG-TSD-searcher, tsd_searcher.py, class alignment_tsd_tir_finder (:274). Inputs: left and right strings
(CLI first 70 / last 50 bp, :1234-1235). Libraries pydivsufsort, parasail, pyfastx, numpy.
 1. find_longest_shared_subsequences (:436-522): l#r$, SA+LCP, cross-string exact repeats LCP >= 5.
 2. extend_seeds (:551-837): semi-global parasail (gap open 1, extend 0, blosum62 on DNA), 10 bp increments,
    stop at mismatches >= max_mismatch; optional poly-A/T trimming (runs >=5).
 3. score_extensions (:864-1016): "kenji" score = length+2 if perfect else length-(mismatches+gaps)^2;
    "sinefinder" = length-errors.
 4. Filters (:1103-1119): drop candidates with <=1 G/C base unless polyAT_ok; length >= min_ok_length.
 5. get_best_hit (:1021-1057): "closest" (default, nearest the element) or "high_score".
 6. Fallback (:1163-1183): SINEfinder seed-and-extend (:76-271), 5-mer seed, min length 10.
Defaults: class max_mismatch 1, min_ok_length 10 (:275-277); CLI max_mismatch 2 (:44-46, :61); AnnoSINE calls
with min length 5, max mismatch 2, "closest", 40/40 bp windows (AnnoSINE_v2.py:1611, 1625).
Cautions (V): right-side break on first mismatch when max_mismatch=1 (:622); left_mat never incremented
(:692-701); leftover "Should never happen" print (:902); embedded SINEfinder keeps min_ok_length 10 (:313-315).
Verdict: yes, per copy. No superfamily knowledge. NO LICENSE FILE.
(B) TIR-Learner check_tsd, new_tir_tsd.py:140-240 (callers blast_new.py:161-169, cnn_new.py:147-150). Inputs:
10 bp left and 10 bp right of the element + superfamily. For i from min size up: WFA-align left (ends-free on
left) vs right[:i]; perfect suffix/prefix match of length i wins; gapped wins only if matches >0.8*aln length
and i > winner+1. TSD must abut the element. Min TSD length per superfamily (:40-49): DTA 8; DTC 2 (comment
[3,2]); DTH 3; DTM 7 (comment [10,9,8,7]); DTT 2; DTE 2; DTR 2; DTP 2; DTX 2; other 2 (:144). Motif (:53-54):
DTH T[TA]A; DTT TA. GRF pre-filter (grf_new.py:141): TSD length >6, or TSD in {TAA, TTA, TA}, or element starts
CACT / GTGA. Verdict: yes, given exact boundaries and a superfamily.
(C) grfmite-rs detect_tsd, lib.rs:169-180: exact i bp before start vs i bp after end, i from 10 down to 2. Yes.
(D) tirvish_rs search_for_tsds / find_best_tsd, tsd.rs:183-229, 131-180: exact matches >=2 bp in +-13 bp windows,
< 11; min cost = distance from boundaries; moves the TIR boundaries. Partly.

## 3 Poly-A and SINE/LINE end signals
- hyperSINEfinder, KG-AnnoSINE_v2/bin/hyperSINEfinder.py:47-76, 144-163, 363-436: A box [GA][CGA]TGG, 25-50 bp
  spacer, B box GTTC[AG]A, 20-500 bp spacer, tail A{6,}|T{6,}; TSD windows 40 bp upstream of A box and 40 bp
  after tail (:377, :399). tRNA-derived SINE model only. Yes as regex logic.
- SINEFinder.py TSD config (:125-130): mismatch tolerance 2, word 5, penalty 1, score cutoff 10.
- TSD-searcher is_polyAT (tsd_searcher.py:376-406; run >=5) and check_sequence_richness (:409-432). Yes.
- Nothing measures poly-A length, LINE 3' microsatellites, or 5' truncation in any repo.
- Helitron: format_helitronscanner_out.pl:17-21 requires AT or TT target site, head+tail score >=12. Partly.

## 4 Structural rules for non-autonomous classes
- MITE vs DNA/TIR: length only. rename_tirlearner.pl:10, 24-28: >600 bp -> DNA, else MITE; same at
  EDTA_raw.pl:691. Coding capacity not checked.
- clean_GRF_TIR.pl:20-21, 36-37: candidate >=80 bp; TIR matches+mismatches >=25.
- TIR-Learner: TIR >=10 bp at >=80% identity; spacer 10 to 5000 (EDTA_raw.pl:64); CNN sees first/last 200 bp.
- SINE: A/B box + tail (task 3); EDTA adds length >=80 (EDTA_raw.pl:534).
- TRIM / LARD: no rule anywhere (GFF class names only).

## 5 Full-length copies and coverage
- find_flTE.pl:10-45: from RepeatMasker .out; full-length when div<=20, ins<=10, del<=10 and
  (repEnd-repStart+1)/(consensus length+1) >= 0.8. Partly (rule reusable on a copy table with consensus coords).
- AnnoSINE process_blast_output_1, AnnoSINE_v2.py:557-1033: hits with query span >= 0.3*(qlen-200) (:759);
  per-position depth; threshold = ceil(0.15*copy number) (:892); contiguous runs >= threshold = element; reject
  if run end >= max_shift (50; EDTA 100) from the 100 bp inset (:916); max_gap 10 (:930); min copy number 1
  (EDTA 3). Partly: logic recomputable from an existing MSA depth profile. `pos` value not located.
- TE_coverage.py, TE_consistency.py: genome-level, do not apply.

## 6 Alignment column scoring: nothing in EDTA or any KG repo.

## 7 False positives
- cleanup_tandem.pl:82-151: trf 2 7 7 80 10 <minscore> 2000 -ngs -h -l 6; any sequence TRF reports is dropped
  (EDTA minscore 3000, default 1000). Also N fraction >= 0.8/0.9, N count >= 50000, terminal 20 bp >=75% N,
  length < 80/100 or > 25000. Preceded by mdust (EDTA_raw.pl:436, 675, 751). Yes.
- flanking_filter.pl:442-456 count_base: 30 bp flank is simple if its two most frequent bases >= 0.85. Yes.
- grfmite-rs filter_low_complex, lib.rs:255-264, 71-86, 96-162: arm GC within 0.2-0.8; no homopolymer >=8, no
  dinucleotide x4 in an arm; normalised LZ76 complexity of the element >= 0.675. Yes.
- TIR-Learner check_acceptable_tans, get_tans.py:39-47: A+T fraction <0.7 and N fraction <0.2. Yes.
- AnnoSINE: TRF 2 5 7 80 10 10 2000, drop if repeat-unit length >= 0.5*sequence (AnnoSINE_v2.py:1070, 1120,
  1773); IRF, drop if any inverted repeat >=10 bp (:1174, 1249). RNA BLAST filter keeps e >= 1e-15
  (rna_processor.py:9, 49); direction looks inverted, not resolved.
- Host genes: cleanup_proteins.pl:79-106 blastx vs plant protein library + purger.pl:36-40, 61 (e<=0.001,
  >=30 aa, identity>=35%; drop when cumulative coverage >=0.7 else excise). Partly (library plant-only).
  CDS: EDTA.pl:623-646, RM_mask :1012-1019: RepeatMasker -div 40 -cutoff 225 -lib <cds> <library>, then
  cleanup_tandem -nr 0.3; entry >=30% CDS dropped; LTR/LINE/SINE exempt (unmask_retro :1025). Yes with a CDS set.
- rRNA: no filter.
- cleanup_nested.pl:57-63, 247-360: library all-vs-all blastn -word_size 7 -evalue 1e-5 -dust no; HSP >=80 bp,
  >=80% identity, merged <7 bp apart; containment >=0.95 -> excise; discard if <80 bp remain. Yes.
- TE_purifier.pl:38-39, 115: RepeatMasker -div 40 library vs library, min 50 bp, identity >=60%. Yes.
- cleanup_misclas.pl:61-65: drop when TEsorter order disagrees with label. Yes, given TEsorter output.
- filter_and_format_trf_consensus.pl:16-22: TRF consensi with >=50 copies as a satellite mask library.

## Not verified
`pos` value in AnnoSINE's profile function; ltrbound_denovo.py accuracy figures (docstring only); TE_purifier.pl
and cleanup_nested_mmseq.pl beyond parameters; TIR-Learner fork not diffed against upstream.
