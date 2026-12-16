# TEtrimmer source survey (raw subagent notes, read-only, nothing run)

Repo: ~/Documents/vgp-tool-sources/TEtrimmer, commit 8a14b0f. Paths relative to tetrimmer/ unless noted.
License: GPL v3 (LICENSE); no per-file headers. Bundled tetrimmer/TE-Aid-master/ has no LICENSE file.
Citation (README.md:620-627): Qian J, Xue H, Ou S, Mann L, Storer J, Furtauer L, Heitkam T, Wildermuth MC,
Kusch S, Panstruga R (2025) Nat Commun 16(1):8429, doi:10.1038/s41467-025-63889-y. README also asks to cite
components (TE-Aid: Goubert et al. 2022 Mobile DNA 13:7; CIAlign, bedtools, blast, cd-hit, emboss, hmmer, mafft,
pfam_scan, RepeatMasker, samtools, RepeatModeler, iqtree).
Presets (config.json; conserved/divergent): cons_thr 0.7/0.65, min_seq_num 10, min_blast_len 150, ext_thr
0.65/0.6, gap_thr 0.4, gap_nul_thr 0.7/0.65, crop_end_div_thr 0.7, crop_end_div_win 40, crop_end_gap_thr 0.1,
crop_end_gap_win 250, poly_len 10, mini_orf 200, max_msa_lines 100.

## 1 TIR / LTR on a consensus
functions.py:2963-3108 check_terminal_repeat; variant SeparateLTR.py:88-186 detect_ltr_for_sequence. Called at
boundarycrop.py:518, TEaid.py:207. Input: one consensus FASTA. makeblastdb; blastn -outfmt "6 qseqid qstart qend
sstart send" -evalue 0.05 -word_size 11 -gapopen 5 -gapextend 2 -reward 2 -penalty -3.
LTR: HSP >=150, not self-diagonal, same orientation, sstart>qstart; take HSP maximising send-qstart; LTR if span
>= length-3000 (LTR_adj). Else TIR: HSP >=50, inverted, send>qstart; TIR if sstart-qstart >= length-2000
(TIR_adj). Slack exists because the consensus still carries extension flanks. SeparateLTR uses slack 200 and adds
sstart>qend. In final_MSA the call is discarded if 100-nt windows outside either boundary hold <30 N in the 0.8
consensus (boundarycrop.py:532-550). No identity threshold, no TG..CA here. Verdict: yes, consensus only; slack
must be cut to <=200 for a trimmed consensus.
End motifs: functions.py:155-240 check_start_and_end_patterns. Defaults LTR TG/CA; Helitron ATC /
CTAAT,CTAGT,CTGAT,CTGGT (TEtrimmer.py:313-362). Exact match at boundary, else search -15..+15 and move boundary.
`break` at 222 and 238: only the first pattern tried in the sliding search. Verdict: yes.

## 2 TSD from flanked copies
TSD_search.py:44-177 identify_tsds_with_boundary_logic; 242-325 process_tsd_hits; 328-366 cluster_tsds_ml;
369 TSD_identifier. GUI copy tetrimmerGUI/TSD_search.py:313. Input: MSA (FASTA) of copies with flanks + left and
right boundary column indices. No external programs (Biopython, scikit-learn DBSCAN).
Per sequence: nt_radius (100 ungapped nt) left of left boundary and right of right boundary. Seed exact 4-mers
(k_min=4; k_max=7 unused) shared between windows, extend both ways with no mismatch. Drop homopolymers >=5;
drop hits contained in a longer hit with the same TE end. Key hits by implied (TE start col, TE end col). Per
location: drop if mean pairwise Jaccard of 2-mer sets among TSD strings >0.3 (call value; default 0.35), since
real TSDs differ between copies. Drop strings >80% one nucleotide. If >=5 hits and >=95% (default 0.9) share
first or last base, shift boundary by 1. Cluster locations DBSCAN (manhattan, eps=1, min_samples=1); rank by
number of distinct sequences.
Verdict: yes for an MSA containing flanks. NOT wired into the pipeline: TSD_identifier returns nothing and is
never called in tetrimmer/; boundarycrop.py:640-642 block empty; summary TSD column NaN (seqclass.py:172). GUI
only. No TSD-length-by-superfamily rules.

## 3 Poly-A
functions.py:3381-3439 find_poly_a_end_position; used boundarycrop.py:487-508. Consensus (0.8 threshold), only
when input type starts with LINE or SINE. Scan from 3' end back over the last ~40% (len - len//2.5).
Single-letter pattern (default A): run with one interruption allowed once run is 5..min_length-1; accept at run
>= 10. Multi-letter (e.g. TA): >=10 perfect tandem units. Rejected unless the 100 nt after the tail hold >=50 N
in the 0.8 consensus (boundarycrop.py:494-506). Overrides right boundary. Verdict: yes for the scan; partly for
the N-count confirmation (needs consensus from flanked aligned copies). Plus strand only; no A/B box, no SINE
head detection.

## 4 MITE/SINE/TRIM/LARD rules: not done
No TRIM/LARD (grep). MITE/SINE only as parameter overrides by input name (analyze.py:1156-1178). Classification
delegated to RepeatClassifier (functions.py:2714) and RepeatMasker vs classified library (functions.py:2103:
identity>=70, summed cover>=80 bp, cover ratio>=0.5 at analyze.py:508). Verdict: no.

## 5 Full-length copies and coverage
boundaryclass.py:459-649 GenomeBlastCoverage; functions.py:3638-3674 check_blast_full_length; functions.py:3442
calculate_con_coverage_num; functions.py:3740 sum_non_overlapping_lengths. Input: consensus + genome BLAST table.
blastn -max_target_seqs 10000 -evalue 1e-40 -qcov_hsp_perc 15, awk length>min_length (functions.py:298-303);
coverage call uses evalue 1e-8, qcov 1, min_length 50.
Coverage: difference array; 10 longest HSPs weight 3, others 1. Start = first 20-nt window with summed coverage
>100, then first position with coverage>=5; mirrored for end. Refinement: within 20 nt (start) / 10 nt (end)
snap to a >=5x step. Full-length count = HSPs with qstart<=start+20 and qend>=end-20; looser count uses
max(20, 15% of length). check_blast_full_length: pident>80 (75 low-copy, 85 TE-Aid), HSP len/consensus>=0.9,
length>100. Tiers (boundarycrop.py:598-637): Perfect = MSA and coverage boundaries within 15, >=3 full-length
hits, boundaries >=40 from MSA edges; Good = >=2 full-length hits or terminal repeats within 40 of coverage
boundaries; Reco_check = >=20 sequences and >=2 loose-full-length. Low-copy rescue: >=1 full-length hit and
(TIR, or LTR with >=2 full-length) (TEaid.py:47-66).
Verdict: partly. Code calls genome blastn, but arithmetic only needs per-copy consensus intervals.

## 6 Column scoring, boundaries, crop-end (all MSA-only, no external programs)
- functions.py:819 calc_conservation: majority-base fraction among ACGT, gaps excluded.
- functions.py:113 con_generater: majority base if fraction>=threshold else N (0.8 / 0.7 / 0.55).
- MSAcluster.py:81 clean_column: bases with column frequency <0.01 (0.02 before clustering) become gaps.
- functions.py:1087 remove_gaps_with_similarity_check: drop column if <5 nt, or gap fraction>0.8, or gap
  fraction>=0.4 and majority fraction<0.7. False if <50 columns remain. Returns new-to-old column map.
- boundaryclass.py:17 CropEnd (per sequence): base -> its column frequency (0 if column <5 nt, NaN gaps); from
  each end keep from the first window whose sum > threshold. Window 40, threshold 20 (loose) then 28 (0.7x40).
- boundaryclass.py:193 CropEndByGap (per sequence, LINE only): first window (250) with gap proportion <=0.1.
  find_large_crops flags sequences cropped >90%.
- boundaryclass.py:312 DefineBoundary: on 0.8 consensus, start = first window with N count <= max_X*window.
  Final pass window 4, max_X 0; extension pass window 150, max_X 0.25. Needs-extension flag if boundary within
  extension_buffer (400) of MSA edge.
- functions.py:1600 select_gaps_block_with_similarity_check: gap fraction>=0.3, >=10 nt, conservation>=0.6,
  gap-count jump<=10%, block>=3 columns, merge gaps<=2, flank conservation>=0.8 with >5 bases.
- MSAcluster.py:102 select_divergent_column: drop columns with any base >0.8 (0.85 if >=90 sequences).
- Reject: consensus at 0.55 with >40% N (boundarycrop.py:1069-1081).
- Standalone CLI copies: tetrimmerGUI/crop_end_divergence.py, crop_end_gap.py, remove_gap.py.
Verdict: yes; most directly reusable. final_MSA currently sets final start/end from BLAST coverage, not
DefineBoundary (boundarycrop.py:565-593; MSA-based lines commented out).

## 7 False positives: largely not done
No TRF/dust/low-complexity scorer (grep). No host-gene screen: getorf -minsize 200 and pfam_scan.pl -e_seq 1e-2
-e_dom 1e-2 (orfdomain.py:227-234, 316-323) used for plotting, orientation, has-Pfam flag. Rejections only:
zero BLAST hits; <10 hits without low-copy rescue; cluster <10 sequences; >40% N consensus; <50 columns after
gap removal. Verdict: no.
