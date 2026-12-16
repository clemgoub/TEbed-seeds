# TEbed-seeds

Fast screen: candidate TE families from the VGP_TEbed multi-tool track →
consensus rebuilt from genomic copies → Dfam-compliant Stockholm seed →
TE-Aid QC → curator approve/reject with classification.

Design and measured rationale: `PLAN_A_seedbuilder.md` (rev 3); algorithm deck
`LHF_stage_algorithms.pptx`. **Measured findings live in
`PIPELINE_FINDINGS.md`** — the deck is rebuilt from that file. Current status
and what to do next: `RESUME.md`.

## Stages

| stage | module | does |
|---|---|---|
| 0 | `run_stage0` | eligibility → equivalence graph → strict/lenient linkage → cluster gates → candidates |
| 1 | `run_stage1` | gap-aware vs merge-always copy building, consensus-length inheritance |
| 2 | `run_stage2` | locus dedup → sampling → sequence extraction → MSA → consensus → Stockholm seed → `stk lint` → orientation |
| 3–4 | `tools/` (see below) | LHF queue, structural evidence, TE-Aid sheets, curation index |

Stage 2 emits one seed packet per (cluster × merge mode), each carrying
`loci.tsv`, `sampled.tsv`, `copies.fa`, `copies.flanked.fa`,
`consensus.<engine>.fa`, `seed.<engine>.stk`, `lint.<engine>.txt` and a
`packet.json` recording realized (not target) composition and provenance.

## Quick start

```bash
python3.13 -m venv .venv && .venv/bin/pip install -r requirements.txt
git submodule update --init                 # vendor/dfam-curator
(cd vendor/dfam-curator && cargo build --release)
bash tools/setup_refiner.sh                 # optional, for the Refiner engine

PYTHONPATH=. .venv/bin/python -m lhfseeds.run_stage0 --linkage both
PYTHONPATH=. .venv/bin/python -m lhfseeds.run_stage1 --top 12
PYTHONPATH=. .venv/bin/python -m lhfseeds.run_stage2 --top 12 --threads 4
PYTHONPATH=. .venv/bin/python -m pytest tests/ -q
```

Set `assembly_fasta` in `config/pipeline.yaml`; stage 2 needs it. `runs/`,
`data/`, `libs/` and `vendor/refiner/` are gitignored.

## Curation queue and structural evidence

| script | does |
|---|---|
| `tools/lhf_queue.py` | BATH domain scan, tiers A to F, LHF strength cut, ranked queue |
| `tools/structure_evidence.py` | TSD, 3′ tail, terminal repeats and flank columns per model; non-autonomous queue |
| `tools/dfam_hits.py` | best known-TE hit per queue consensus, through TE-Aid's search |
| `tools/run_teaid_queue.py` | TE-Aid sheets for the queue's seeds and member consensi |
| `tools/build_curation_index.py` | static index page and an empty `curation_decisions.tsv` |
| `tools/orient_packets.py` | put seeds built earlier on their coding strand (stage 2 does it for new ones) |
| `tools/curation_server.py` | local page to curate: packet list, TE-Aid sheets, accept or reject, comment; writes `curation_decisions.tsv` |

## Credits

The structural rules in `lhfseeds/structure.py` come from other people's
tools. `docs/CREDITS.md` gives the file read, the commit, and what was changed
for each piece.

| Rule used here | From | Authors | Reference |
|---|---|---|---|
| TSD search per copy and its swapped-flank control; A or T tail per copy | GraffiTE v1.1 | Cristian Groza, Clément Goubert | Groza et al. 2024, Nat Commun, doi:10.1038/s41467-024-53294-2 |
| Similarity of TSD strings between copies | TEtrimmer | Jiangzhao Qian and co-authors | Qian et al. 2025, Nat Commun 16:8429, doi:10.1038/s41467-025-63889-y |
| LTR boundaries on a consensus; simple-flank test; 600 bp MITE length | EDTA | Shujun Ou and co-authors | Ou et al. 2019, Genome Biol, doi:10.1186/s13059-019-1905-y; EDTA v2, bioRxiv 2026, doi:10.64898/2026.07.01.735963 |
| TIR rule on a consensus; TA target site of Tc1/Mariner | TIR-Learner v4 | Weijia Su and co-authors; v4 by Kenji Gerhardt and co-authors | Su et al. 2019, Mol Plant, doi:10.1016/j.molp.2019.02.008; bioRxiv 2026, doi:10.64898/2026.07.21.739826 |
| tRNA-SINE pattern (A box, B box, tail) | AnnoSINE_v2 | H. Liao, S. Ou, Y. Sun; license copyright Yang Li | Liao et al. 2024, bioRxiv, doi:10.1101/2024.03.01.582874 |
| TRIM, LARD, MITE and SINE rules; consensus tail | MCHelper | Simon Orozco-Arias and co-authors | Orozco-Arias et al. 2024, Genome Res 34:2256, doi:10.1101/gr.278821.123 |

## External requirements

`mafft`, `samtools`, `blastn` on PATH; a Rust toolchain to build `stk`; the
VGP_TEbed hub repo at `config/pipeline.yaml:vgp_tebed_repo`. Refiner
additionally needs RepeatMasker's Perl modules and a genuine `rmblastn` —
stock `blastn` cannot substitute; `tools/setup_refiner.sh` explains why and
installs both.

## Conventions worth knowing before editing

- BED is 0-based half-open; Dfam Smitten identifiers are **1-based fully
  closed** (`assembly:seq:start-end_strand`). Anything that trims or re-aligns
  a row must re-derive its coordinates — `stk lint --genome` is the check.
- Dfam's gap character is `.`; MAFFT writes `-`. Normalise on read.
- `cluster_id` is a positional index and only meaningful within one stage-0
  run. Use `cluster_key` (content-addressed) to refer to a cluster across runs.
- Consensus lengths are **modal**, never max; over-extension guards compare
  against the **median** member, never the max.
