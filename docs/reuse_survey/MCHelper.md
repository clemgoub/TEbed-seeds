# MCHelper source survey (raw subagent notes, read-only, nothing run)

Repo: ~/Documents/vgp-tool-sources/MCHelper, commit cd80885, version 1.7.0 (MCHelper.py:2676). GPL-3.0 (LICENSE).
Citation (README.md:285-288): Orozco-Arias, Sierra, Durbin, Gonzalez (2024) Genome Research.
All logic in MCHelper.py; line numbers refer to it. Verified by reading unless marked INFERENCE.

Absent from the code (grep): no TSD code; tools/polyAtail (Linux ELF) never invoked; `helitronExtremities`
only read (1014), never written (INFERENCE: branch unreachable).

## 1 TIR / LTR on a consensus
find_TRs2, 296-347; called from build_class_table 642 with minLTR=10, minTIR=10, minpolyA=10. Consensus only.
makeblastdb, then self-blast: blastn -outfmt "6 qseqid qstart qend sstart send" -word_size 11 -gapopen 5
-gapextend 2 -reward 2 -penalty -3 (319-322). First HSP dropped as self-hit (328). len=|qend-qstart|.
LTR: same orientation, min of four coords < 10% of length and max > 90% (330-333); lenLTR = longest with len>=10.
TIR: same positional test, opposite orientation (338-341). No identity cut, no upper cap, no need to touch exact ends.
Also returns total HSP count blastHits. Verdict: yes (consensus + BLAST+ on one sequence).

## 2 TSD: not done. Verdict: no.

## 3 Poly-A
find_TRs2 301-313. Consensus only, pure Python. minpolyA=10, mismatches=10//8=1. Four cases (A or T at 5' or 3'):
terminal 11 bases uppercased contain >=10 of the base; then length = count + non-greedy regex extension inward,
minus 2. lenPolyA = max over cases. Regex is case-sensitive on the raw sequence (INFERENCE: lowercase consensus
stops extension; all-A remainder raises). No other end signal (no microsatellite, A/B box, tRNA head).
5' poly-A/T counts like 3'. Verdict: yes, consensus only.

## 4 Structural rules
decision_tree_rules 789-1052; domain sets count_domains_by_order 688-737; called from new_module1 1404.
Defaults minDomLTR=3 (2599), minFLNA=2 (2600).
Preconditions: consensus <100 bp removed (1365-1375); blastn hit to bundled library (80/80/80, -max_hsps 1,
aln len>=80) kept without structural checks (1351,1391,1435); unclassified -> unclassified module (1396-1401).
Domains: getorf -minsize 300, hmmscan --domtblout -E 10 --noali Pfam35.0.hmm (364,379). "Present" = any hit name
contains the token (429-434). Rules need right>0 and other==0. "Copies" = fullLgthFrags>=2 or fullLgthCopies>=2.

| Input order | Outcome | Terminal repeat | Domains | Length | Poly-A | Min FL copies | Lines |
|---|---|---|---|---|---|---|---|
| LINE/SINE | LINE | none | >=1 of RT, EN, RNaseH, GAG; no others | - | no | - | 797-808; 691-696 |
| LINE/SINE | SINE | none | zero profiles | - | polyA >=10 | 2 | 815-824 |
| LTR/LARD/TRIM | LTR | termLTR >=10 bp | count>=3 then right>3 (so >=4) of GAG, AP, INT, RT, RNaseH, ENV; no others | - | no | - | 834-840; 697-701 |
| LTR | truncated LTR | termLTR | 1-2 profiles, right>0, no others | - | no | - | 847-853 |
| LTR/LARD/TRIM | TRIM | termLTR | zero | <=2500 bp | no | 2 | 860-872 |
| LTR/LARD/TRIM | LARD | termLTR | zero | >2500 bp | no | 2 | 860-872 |
| DIRS | DIRS | none | >=1 of GAG, RT, RNaseH, PhageINT; no others | - | no | - | 897-907; 703-708 |
| PLE | never auto-kept | | | | | | 920-926 |
| TIR/MITE | TIR | termTIR >=10 bp | >=1 Tase; no others | - | no | - | 930-943; 710-714 |
| TIR/MITE | MITE | termTIR | zero | no cap | no | 2 | 950-959 |
| CRYPTON | Crypton | none | >=1 PhageINT; no others | - | no | - | 976-985; 731-735 |
| HELITRON | Helitron | none | >=1 of HEL, EN, RPA, REP, OTU, SET; no others | - | no | - | 999-1007; 716-721 |
| HELITRON | Helitron | helitronExtremities (never produced) | zero | - | no | - | 1014-1020 |
| MAVERICK | Maverick | none | >=1 of Prp, ATPase, INT, AP; "other" also lists AP and INT (726-729) so INT/AP alone fail | - | no | - | 1027-1036; 723-729 |

Else status -1 (manual, or "incomplete" with -a F). Unclassified module (module3 2228-2330; inferring_domains
740-786): library hit 70/70/70; else class from domain sets if exactly one order fits; else termLTR -> LTR
_unconfirmed, termTIR -> TIR _unconfirmed (2272-2287); FLF_UNCLASS=2 (2619).
Verdict: yes; tree uses consensus length, terminal-repeat lengths, poly-A flag, Pfam names, one FL-copy integer.
Needs getorf + hmmscan + Pfam (db/Pfam35.0.hmm not in clone; db/ holds four zips).

## 5 Full-length copies / coverage
count_flf_fasta 138-174; filter_flf 84-99. Consensus + genome. blastn -outfmt "6 qseqid length" -evalue 10e-8.
HSP with aln length >= 0.94 x consensus length = full-length fragment (162). No chaining, no identity cut.
covg column hard-coded 0. filter_flf drops fullLgthFrags < -c (default 1, 2666). Coverage along the consensus not
computed; delegated to bundled TE-Aid (run_te_aid 2407-2416). Verdict: partly (rule portable, code genome-bound).

## 6 Alignment column scoring
process_maf 1673-1775; read_maf 1578-1607; seq_clus 1610-1670; K2Pdistance 1546-1575. Defaults 2607-2616.
Input: aligned FASTA of flanked copies (in MCHelper from genome BLAST -evalue 1e-20, top 200, hit len >0.9x,
+500 bp flanks, mafft --reorder; 1905-2003). process_maf itself takes only the MSA.
Per column: gap count, base counts, majority count mb, satur=mb/N (gaps in denominator). All-gap and <=1-base
columns dropped (1687,1697). lm = fraction of sequences with the majority base at this AND the previous retained
column; rm = lm of next column (1708-1713). cutpoint = mean(lm) - 2*SD(lm) over columns with lm>0.5 (1715-1717).
Edges trimmed inward until confidence_needed = 20//N + 1 consecutive candidate columns pass at each end
(1722-1749). Consensus = majority base of in-span columns with satur>0.40 (1756). End reached when
(columns outside span) - (columns where gaps+majority==N) - (sum gaps/N) > end_threshold=100 (1760-1765).
Exhausted alignment -> family discarded (1771-1774). Subfamilies: K2P distances, skipped if <=8 seqs, subsample
200, DBSCAN min_samples=max(N//10,4), eps 0.02-0.98 step 0.02, max 4 subfamilies.
Caveat: read_maf lowercases only the last sequence (1597); process_maf counts lowercase only.
Verdict: yes, runs on an existing flanked-copy MSA; most directly reusable piece.

## 7 False positives
filter_bad_candidates 2088-2225; flags in build_class_table 671-676. Consensus FASTA; user BUSCO/gene HMMs (-b);
db/rRNA_Eukaryota.hmm (2598). trf 2 3 5 80 10 20 15 -h -d (2103); hmmscan --tblout -E 10 --noali of the
nucleotide consensus vs gene HMMs (2160-2163) and rRNA HMMs (2182-2185). TRF intervals merged, consensus deleted
if tandem bp*100/length >= perc_ssr (60; 2204-2208, 2756). Any consensus that is a query in either hmmscan table
deleted, no score filter beyond -E 10. Self-blast HSP count >40 prints "Satellites/Simple Repeats found";
lenLTR > 0.35 x length prints "Chimeric evidence found" (673-676): printed only, never decide. Redundancy:
cd-hit-est -c 0.95 -aS 0.98 -G 0 -g 1 -b 500 (2548-2556). Verdict: yes, consensus only; bundled TRF is Linux-only.
