# RepeatViewer and EditBrowser source survey (raw subagent notes, read-only, nothing run)

RV/ = ~/Documents/vgp-tool-sources/RepeatViewer/repeatviewer/backends/
EB/ = ~/Documents/vgp-tool-sources/EditBrowser/editbrowser/backends/
Verified by reading code unless marked Inference.

## What each tool is
RepeatViewer (commit d2f9a88): PySide6 desktop app to inspect, annotate and curate TE sequences and MSAs
(README.md:3-4). Several backends are explicit ports of TEtrimmer (docstrings RV/boundary_predict.py:1,
RV/tsd_search.py:1, RV/terminal_repeat_detect.py:1, RV/curation.py:1). Bundles BLAST+, MAFFT, MUSCLE, IQ-TREE,
minimap2 binaries.
RepeatViewer licence: NOTHING STATED AT HEAD. No LICENSE/COPYING; pyproject.toml has no license field (authors
"Jiangzhao Qian", "Abdullah Yusuf"); README has only a citation (290-294); no SPDX or per-file headers. Only
third-party notices (NOTICE.md under RV/{blast,mafft,muscle,iqtree,minimap2}/, Tabler icons MIT, Chorus2 MIT).
Git history: GPLv3 LICENSE added 7cacf5d (2026-06-28), deleted 33b86b2 (2026-07-23), re-added 2087396
(2026-09-10), deleted again ebcec17 (2026-09-17). Inference: TEtrimmer-ported modules carry TEtrimmer's terms.
EditBrowser (commit aa997d2): desktop genome browser with gene-model editing and team curation; descends from
RepeatViewer's Map-to-Reference module; Rust (rust/src, 2,858 lines) is read layout/painting only.
GPL-3.0-or-later (LICENSE; pyproject.toml:14-16; README.md:284-287).

## RepeatViewer by task
1 TIR/LTR on a consensus: YES. RV/terminal_repeat_detect.py: auto_annotate_terminal_repeats (578),
_check_terminal_repeat (206), _select_terminal_pairs (174), run_self_blast (548). Defaults
RV/auto_annotation_settings.py:9-24. TEtrimmer-exact variant RV/boundary_predict.py:675 check_terminal_repeat.
blastn -query X -subject X -max_target_seqs 10000 -evalue 0.05 -word_size W -gapopen 5 -gapextend 2 -reward 2
-penalty -3 (468-510), no makeblastdb. W = 11 or the min repeat length if below 11, floor 4 (TIR default 9).
LTR: plus-strand self-hits with sstart>qend; TIR: minus-strand with subject low coord > qend. Filters: span
50-4000 (LTR) / 9-2000 (TIR); pident >=30% / >=20%; gap between copies >=100 / >=50; each copy within 10,000 bp
of its terminus (effectively no terminal constraint). Rank by outer span; keep up to 3 pairs; drop pairs within
25 bp of a kept pair. LTR first, TIR only if no LTR. boundary_predict variant: LTR>=100, TIR>=20, word 11,
outer span >= length-5000; any direct-repeat HSP blocks the TIR test (733-737).

2 TSD from flanked copies: PARTLY. RV/tsd_search.py: _scan_record_tsd_hits (611), process_tsd_hits (1032),
cluster_tsds_ml (1133), TSD_identifier (1204), detect_tsd_features_by_id (847). Defaults
repeatviewer/job_options.py:242-251. Input: aligned FASTA with flanks + left/right TE edge columns. No external
programs (sklearn DBSCAN). Per row, non-gap bases within +-100 MSA columns of each edge. Exact k-mers (k=4) shared
by both windows, extended maximally, exact only. Discard: longer than 20; homopolymer >=5; TE span below min
distance (GUI 200). Longest motif per (te_start, te_end). Across rows: drop location if mean pairwise Jaccard of
2-mers >0.3 (GUI) / 0.35 (default). Drop motif >80% one base. With >=4 copies, if >=95% (GUI) / 90% share first
or last letter, trim it and shift edge by 1. DBSCAN eps 1 manhattan min_samples 1; rank by unique sequence
count; keep pairs within 5 columns of given boundaries (29). Needs flanked copies ALIGNED; no mismatch tolerance.

3 Poly-A: PARTLY. RV/boundary_predict.py:498 find_poly_a_end_position (used 857-866). Same as TEtrimmer: scan 3'
40%, run >=10 with one interruption once 5-9 long, accepted only if next 100 bp of the 0.8 consensus hold >=50 N;
only when file name contains LINE or SINE (50-62). No A/B box, microsatellite, 5' truncation logic.
Related: RV/pbs_detect.py:245 primer binding sites: 40 bp window within 20 nt of the 5' LTR vs bundled motif set,
blastn -task blastn -word_size 7 -dust no -evalue 1000; >=15 bp, >=95% identity, >=90% motif coverage (33-40,
318-320). Works on a consensus.

4 MITE/SINE/TRIM/LARD rules: NO (labels/colours only, RV/blast_genome_plot.py:283).

5 Full-length and coverage: PARTLY. RV/teaid_plotter.py:521 blast_plot, 638 coverage_plot;
RV/msa_blast_coverage.py:151 blast_hit_coverage, 179 project_coverage_to_gapped; RV/boundary_predict.py:564
GenomeBlastCoverage. TE-Aid port: full length when |qend-qstart| >= 0.8 x consensus length, mid >= 0.5.
Boundary variant as TEtrimmer (10 longest weight 3; 20-bp window depth>100; depth>=5; 5-fold jump within 20/10
bp; full-length spans both edges within 20 bp; "lower" within max(20, 15%)). All entry points run genome BLAST;
arithmetic reusable on a copy-coordinate table. Nothing computes coverage from an existing MSA.

6 MSA column scoring: YES, strongest fit. RV/msa_fast.py: gappy_keep_columns (443), rare_bases_to_gap (865),
consensus_string (916), crop_gap_positions (661), crop_div_positions (734), clean_pipeline (949).
RV/boundary_predict.py: clean_msa (761), crop_end (361), crop_end_by_gap (429), define_boundary (472),
predict_boundaries (771). CLIs RV/remove_gap.py, RV/crop_end_divergence.py, RV/crop_end_gap.py. Input aligned
FASTA or numpy uint8 matrix. Column cleaning: base <1% of a column -> gap; drop column with <5 nt or gap
fraction >0.8; keep if gap fraction <0.4; between 0.4 and 0.8 keep only if top-base share among ACGT >=0.7;
<50 surviving columns is an error; <5 rows refused. Row-end crop by divergence: residue scores its base's column
frequency (0 if column <5 nt); gapped outside first/last window with sum > threshold x window (tool default
0.8 x 20; predict_boundaries 20/40 then 0.7 x 40). By gap: first/last 300-col window with gap fraction <=0.05
(predict_boundaries: LINE only, 0.1 / 250). Boundary: first/last 4-column window of the 0.8 consensus with zero
N, mapped back through the kept-column map. predict_boundaries skips genome coverage when no genome is given
(868-871) but always runs the self-BLAST.

7 False positives: PARTLY. RV/tandem_repeat_detect.py:140; RV/primers/low_complexity.py:33,79,89. pytrf:
STRFinder min repeats 5/4/3/3/3 for 2-6-mers (mono min 100); GTRFinder motifs 7-100 min length 10; optional
ATRFinder motifs 5-20. Pure-Python DUST window 64, level 30; SSR regex unit 1-6 x>=3, >=12 nt; inverted repeats
12-mer stems within 300 nt. Written for probe design; no threshold decides "this consensus is a simple repeat".
No host-gene filter (RV/similarity_annotation.py searches user-supplied databases only).

## EditBrowser by task
1-4, 6: not done (labels only: EB/features.py:9-16, EB/te_classes.py:13-26; EB/maf_align.py displays MAF).
5: no. EB/region_stats.py:82 annotation_cover (features and covered bases in a genome region);
EB/rvmap.py:81 consensus_calls (majority/IUPAC consensus from per-position counts RepeatViewer writes).
7: partly, other purpose. EB/gene_models.py:2060-2130 te_overlap flags a gene model when TE annotations cover
>=30% of its CDS. EB/tandem.py:57 find_period on any sequence string (numpy only): commonest distance between
identical words (12/8/5/4), support >=0.15 of words, early stop >=0.3, refine to monomer when shift-match >=0.55,
>=3 copies; could flag a satellite-like consensus. External programs: samtools only.

## Interface features a static HTML sheet lacks
- RepeatViewer editing: delete rows/columns with undo, set reference row, extract/rename rows, per-row
  self-dotplot (docs/manual/08-alignments.md:108-119).
- RepeatViewer boundaries: each method (LTR/TIR, MSA identity, genome coverage, poly-A) drawn as a toggleable
  guide line, saved in a .boundaries_RV.json sidecar; TSD search reuses or drag-selects edges (08:124-138).
- RepeatViewer re-running: Clean, Consensus, Cov buttons; each cleaning step writes its own file (08:98-160).
- RepeatViewer annotation: editable feature tracks under each row, GFF export, gapped/ungapped projection
  (RV/msa_coordinates.py:416-460).
- EditBrowser: per-item review status with edit history kept across restarts; team curation through a shared
  folder with block assignment, sync, conflict retention, manager confirmation (README.md:58-73, 199-222).
