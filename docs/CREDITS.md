# Credits

LHF reuses rules and algorithms from tools that other people wrote, several
of them VGP members. This file lists every such piece: where it is in
this repository, what it derives from, and whether code was copied or the
algorithm was written again from a reading of the source.

No GPL-3.0 code is copied into this repository. The pieces marked
"reimplemented" were written here after reading the cited source file. Their
thresholds are the cited tool's unless the "Changes" column says otherwise.

| Piece in this repository | Derives from | Authors and reference | Source file read | Copied or reimplemented | Changes made here |
|---|---|---|---|---|---|
| `structure.exact_matches`, `structure.tsd_for_copy` (TSD search per copy, junction score, short-match rule, tie rule) | GraffiTE v1.1 (MIT) | Cristian Groza and Clément Goubert. Groza et al. 2024, Nat Commun, doi:10.1038/s41467-024-53294-2 | `bin/TSD_Match_v2.sh`, `bin/exact_match.py` at tag `v1.1.0.0` | Reimplemented in Python from MIT code; same thresholds | A third layout is scored (TSD outside the element on both sides), because an annotated copy differs from a variant call |
| `structure.family_tsd`, swapped-flank control | GraffiTE v1.1 (MIT) | Groza and Goubert, as above | comments and tests of `bin/TSD_Match_v2.sh` | Reimplemented | Run per family on its own copies |
| `structure.family_tsd`, similarity of TSD strings between copies | TEtrimmer (GPL-3.0) | Qian et al. 2025, Nat Commun 16:8429, doi:10.1038/s41467-025-63889-y | `tetrimmer/TSD_search.py` at `8a14b0f` | Reimplemented | Reported as a value; TEtrimmer drops a location above 0.3 |
| `structure.family_tsd`, `ta_flank_frac`; TSD lengths per superfamily used to read the results | TIR-Learner v4 (GPL-3.0) | Su et al. 2019, Mol Plant, doi:10.1016/j.molp.2019.02.008; v4 by Kenji Gerhardt and co-authors, bioRxiv 2026, doi:10.64898/2026.07.21.739826 | `TIR-Learner4/app/new_tir_tsd.py` in `KGerhardt/TIR-Learner` at `6a68c5e` | Reimplemented (one rule) | Only the TA test is computed |
| `structure.anchored_tail`, `structure.tail_for_copy`, `structure.family_tail` (A or T tail per copy) | GraffiTE v1.1 (MIT) | Groza and Goubert, as above | `bin/add_polyA.py` | Reimplemented in Python from MIT code; same length and purity thresholds | The window may end in the flank; it must start on the tail base; both ends are tested; results are combined per family |
| `structure.SINE_PATTERN`, `structure.sine_pattern` | AnnoSINE_v2 (MIT, copyright 2021 Yang Li) | Liao, Ou and Sun 2024, bioRxiv, doi:10.1101/2024.03.01.582874. AnnoSINE_v2 takes the pattern from SINE-Finder | `bin/hyperSINEfinder.py` in `KGerhardt/AnnoSINE_v2` at `5faeebb` | Pattern copied (MIT), as one regular expression | TSD windows of the original are not used |
| `structure.consensus_tail` | MCHelper (GPL-3.0) | Orozco-Arias et al. 2024, Genome Res 34:2256, doi:10.1101/gr.278821.123 | `MCHelper.py`, `find_TRs2`, at `cd80885` | Idea only | Measured with the GraffiTE window rule, not MCHelper's 10-of-11 test |
| `structure.terminal_repeats`, LTR rule | EDTA (GPL-3.0) | Ou et al. 2019, Genome Biol, doi:10.1186/s13059-019-1905-y; EDTA v2, Ou et al. 2026, bioRxiv, doi:10.64898/2026.07.01.735963 | `bin/ltrbound_denovo.py` at `1863b32` | Reimplemented; same blastn settings and thresholds | None |
| `structure.terminal_repeats`, TIR rule | TIR-Learner v4 (GPL-3.0) | Su et al. 2019; Kenji Gerhardt and co-authors 2026, as above | `TIR-Learner4/app/new_tir_tsd.py`, `wfa_align` | Reimplemented; same minimum length and identity | blastn-short on the first and last 400 bp in place of a wavefront alignment; the repeat may start up to 20 bp in |
| `structure.simple_flank`, `structure.family_flanks` | EDTA (GPL-3.0) | Ou et al. 2019, as above | `bin/flanking_filter.pl`, `count_base` | Reimplemented; same 30 bp and 85% | Reported as a share of copies |
| `structure.nonautonomous_call` (TRIM, LARD, MITE, SINE rules; two full-length copies) | MCHelper (GPL-3.0) | Orozco-Arias et al. 2024, as above | `MCHelper.py`, `decision_tree_rules`, lines 815-872 and 950-959 | Reimplemented | Used as a score, not a filter; a TSD condition is added; "no coding domain" uses TE-Aid's Pfam set through BATH, not all of Pfam |
| `structure.nonautonomous_call`, `mite_scale` column | EDTA (GPL-3.0) | Ou et al. 2019, as above | `bin/rename_tirlearner.pl` | Reimplemented (one threshold, 600 bp) | Reported, decides nothing |

Surveyed and not used in code: RepeatViewer (Jiangzhao Qian and Abdullah
El-nagish), EditBrowser (Jiangzhao Qian), TSD-searcher, grfmite-rs and
tirvish_rs (Kenji Gerhardt). Their survey notes are in `docs/reuse_survey/`,
and `docs/REUSE_DECISIONS.md` records why each was or was not selected.

Tools this pipeline runs as programs, with their own licenses: TE-Aid
(Goubert et al. 2022, Mobile DNA 13:7), BATH (Wheeler lab, github.com/TravisWheelerLab/BATH),
RMBlast and Refiner from RepeatModeler (Dfam consortium), MAFFT, BLAST+, and
`stk` from dfam-curator.
