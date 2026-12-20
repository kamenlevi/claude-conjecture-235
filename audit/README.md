# `audit/`: independent re-analysis of Claude Conjecture #235

This folder holds an independent audit and extension of the original Conjecture #235 analysis (`../scripts`, `../results`, `../manuscript`).
- The audit was run with Anthropic Claude (Claude Code).
- The original analysis was produced with Google Antigravity (Gemini).
- Outside `audit/`, the original scripts were changed only to remove local paths (see `CHANGELOG.md`, F).
- The audit reads the original inputs (`../data`) and some original outputs (`../results`, read-only).
- Every new result, figure and manuscript number comes from the scripts here.

See `CHANGELOG.md` for what changed relative to the original study and why.

## Layout

| Path | Contents |
|---|---|
| `scripts/` | Audit scripts `a00`–`a23`. They use repo-relative paths, resolved from the script location. |
| `results/` | Every table the revised manuscript cites (TSV) and the trees (`results/trees/`). `manuscript_numbers.tsv` collects the reported values. |
| `work/` | Large intermediates: alignments, trees, BLAST/DIAMOND outputs, logs. Not needed to read the results. |

## Scripts (run in this order from `audit/`)

| Script | Purpose | Main outputs |
|---|---|---|
| `a00_common.py` | Shared paths, helpers and the RBH census loader | none |
| `a01_hidden_homolog_search.py` | Trims fused annotations. Builds acariform-specific and pan-chelicerate HMMs plus decoy profiles, and assigns every hit to its best profile. Runs tblastn in 8 genomes. | `a01_*.tsv` |
| `a01b_histone_fold_trees.py` | ML trees (IQ-TREE 3, LG+G4, 1000 UFBoot): POLE3 vs NFYB/DR1, and POLE4/CHRAC15 vs NFYC/DRAP1, with the spider-mite candidates | `a01b_tree_placements.tsv` |
| `a01c_genome_scan_all_acari.py` | tblastn of acariform POLE2/POLE3/CHRAC15 queries in all 17 acariform genomes, with paralog re-assignment | `a01c_genome_tblastn_all_acari.tsv` |
| `a02_pole2_recompute.py` | Recomputes every POLE2 statistic from the alignments in four variants. Adds rarefied entropy, a deletion detector, a 7PFO contact permutation test and a fixed-topology branch-length test. | `a02_*.tsv` |
| `a03_rawread_sensitivity.py` | Recounts the raw-read hits, drops Varroa self-hits, and calibrates the expected read counts by detection efficiency | `a03_*.tsv` |
| `a04_forensics_logan_gate.py` | Logan re-calls with a human-contamination filter, a DERPC-only filter and a completeness gate. Also: Blomia tail vs genome, the CTF8–DERPC map, and the D. farinae contig test. | `a04_*.tsv` |
| `a05_synteny_rbh_null.py` | Microsynteny using proteome-wide 1:1 RBH orthologs, plus a random-gene null | `a05_*.tsv` |
| `a07_sixframe_leave_one_out.py` | Six-frame positive controls with the target species (and then all Parasitiformes) removed from the queries | `a07_sixframe_leave_one_out.tsv` |
| `a08_figures_tables.py` | Figures 1–3, Table 1, Table S1 (presence calls) and `manuscript_numbers.tsv` | `../figures/*`, `../manuscript/table1_counts.tex`, `results/TableS1_presence_calls.tsv` |
| `a09_publish_tables.py` | Copies Tables S1–S17 to `../tables/` with `tables/README.md` | `../tables/*` |
| `a10_promote_manuscript.py` | One-off: promoted the reviewed manuscript to `../manuscript/` | none |
| `a11_prior_candidates.py` | The POLE1/POLE4/CTF18–RFC loci of the 2017 *D. pteronyssinus* assembly (Greenhalgh et al. 2020): classification, GC, presence in the current *D. pteronyssinus* and *D. farinae* assemblies | `a11_*.tsv` |
| `a12_dfarinae_foreign_genome.py` | The 11 unplaced *D. farinae* scaffolds: comparison with both *D. pteronyssinus* assemblies, sister-species protein identity with a matched-window null, best-hit group of their proteins, and Illumina depth, Hi-C pairs and PacBio linkage from the assembly's own BioProject (streams reads from ENA) | `a12_*.tsv` |
| `a13_genome_scan_unified.py` | One tblastn scan of all 25 acariform genomes for lost, retained and control genes, with paralog-aware re-assignment and a human filter | `a13_genome_loci.tsv`, `a13_genome_calls.tsv` |
| `a14_rawread_scenarios.py` | Raw-read sensitivity scenarios, calibrated only on genes present in each genome; detection power of the *D. farinae* run | `a14_*.tsv` |
| `a15_pole2_robustness.py` | POLE2 tree-length ratios under three topologies, with long branches removed and for the crown alone; per-gene branch lengths; leave-self-out identity; 7PFO overlap at 4 and 5 Å | `a15_*.tsv`, `work/a15/*.treefile` |
| `a16_loss_mapping.py` | Dollo and Fitch loss mapping on a working species tree (all datasets and strict); Figure 4 | `a16_*.tsv`, `fig4_loss_mapping.*` |
| `a17_withheld_clade_proteomes.py` | Withheld-clade sensitivity tests (Parasitiformes withheld; Acariformes withheld) | `a17_*.tsv` |
| `a18_placement_trees.py` | POLE2 in the MetaInvert assemblies; B-subunit tree; POLE1 catalytic-half tree with the foreign sequences | `a18_*.tsv`, `results/trees/*.treefile` |
| `a19_blomia_second_assemblies.py` | *Blomia* lost-gene and control contigs against three *B. tropicalis* assemblies, with k-mer depth | `a19_*.tsv` |
| `a20_assembly_table.py` | Every assembly with contiguity, NCBI BUSCO, control-gene recovery and overlap with the conjecture page (NCBI Datasets API) | `a20_*.tsv` |
| `a21_domainwise_fusions.py` | Domain-wise (`--domtblout`) search of untrimmed acariform proteomes for hidden lost-gene domains | `a21_*.tsv` |
| `a22_logan_weak_hits.py` | Re-classification of every 40–50-bit Logan lost-gene assignment against the paralog-aware reference | `a22_*.tsv` |
| `a23_trembl_dust_mite_pole1.py` | Links the two TrEMBL dust-mite POLE1 entries named on the conjecture page to the 2017-assembly models (UniSave) | `a23_*.tsv` |

Example:

```bash
cd audit
nice -n 19 ../.venv/bin/python scripts/a02_pole2_recompute.py
```

- Thread count: environment variable `AUDIT_THREADS` (default 2).
- Network access: `a04` part C (three UniProt sequences), `a11`/`a18`/`a19` (assemblies and proteomes from NCBI and Ensembl Metazoa, cached in `work/dl/`), `a12` (read subsets from ENA), `a20` (NCBI Datasets reports) and `a23` (UniSave). Downloads are cached and never executed.

## Software

- DIAMOND 2.2.9
- HMMER 3.4
- BLAST+ 2.17.0
- MAFFT 7.526
- IQ-TREE 3.1.4 (single-core build)
- Python 3.14 with pandas 3.1, NumPy 2.5, SciPy 1.18, Biopython 1.89 and Matplotlib 3.11

## Inputs (from the original project, unchanged)

- `../data/`: proteomes, genomes, GFF3 files, HMM seed alignments, the PDB 7PFO structure, human seed proteins.
- `../results/`: the original RBH census, the original six-frame table, POLE2 alignments, raw-read hit tables, Logan hit tables and tblastn databases.
