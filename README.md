# Comparative genomic evidence for loss of POLE1 and CTF18–RFC components in acariform mites: an independent test of Claude Conjecture #235

**Author:** Kamen Petrov Levi (independent researcher) · kamenlevi@gmail.com · ORCID [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919)
**Conjecture:** [Claude Conjectures #235](https://conjectures.claude.com/genome-gazing/235), *"Acariform mites may replicate their genomes without POLE1, the large subunit of DNA polymerase ε"*
**Paper:** [`manuscript/manuscript.pdf`](manuscript/manuscript.pdf) (source: `manuscript/manuscript.tex`)
**Preprint:** Levi KP (2026). Zenodo. [doi:10.5281/zenodo.25456450](https://doi.org/10.5281/zenodo.25456450)
**Archive:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25456344.svg)](https://doi.org/10.5281/zenodo.25456344)

## Results in brief

| Claim | Evidence | Status |
|---|---|---|
| Acariform mites lack POLE1, including its essential C-terminal half | 0/16 acariform proteomes, 0/25 genome assemblies, 0/6 informative Logan assemblies; controls 12–13/14 proteomes. Genome searches with all Parasitiformes withheld still recover *Varroa*/*Galendromus* POLE1 (67–405 bits). Already reported by the conjecture page; confirmed here. | **Supported (not new)** |
| POLE4 and all three CTF18–RFC subunits (CTF18, DCC1, CTF8) are lost too | Absent from every acariform proteome, genome and informative Logan dataset. No acariform protein is assigned to these profiles above 32.6 bits (control medians 160–1,003). Withheld-clade tests recover 83/83 known orthologs. | **Supported (new)** |
| Earlier acariform POLE1/CTF18 candidates are genuine | The *D. farinae* RefSeq POLE1 and both POLE1 models of the 2017 *D. pteronyssinus* assembly (Greenhalgh et al. 2020) lie on foreign scaffolds. One foreign genome is shared by both assemblies at 98% identity. It is absent from the current *D. pteronyssinus* assembly and from the Hi-C reads (0 of ~206 expected ends), and is sequenced at 0.12–0.23× depth. Its POLE1 groups with a gregarine (UFBoot 100). The CTF18 orthogroup member is an RFC paralog. | **Refuted (foreign)** |
| Each loss maps to the acariform stem | Single Dollo loss per gene on a working tree, also with absences from RNA-only and fragmented datasets ignored. No date or order is assigned. | **Supported (parsimony)** |
| POLE2 is missing in oribatids (MetaInvert) | Present in MetaInvert's own *N. palustris* and *P. peltifer* assemblies and in five other oribatids; all 19 acariform candidates fall in the POLE2 clade (UFBoot 100). | **Refuted** |
| POLE2/POLE3/CHRAC15 lost in spider mites | All four Tetranychoidea lack them in proteomes and genomes; candidates fall in NFYB/DR1/NFYC/DRAP1 in ML trees. *H. destructor* and the *Eniochthonius* Logan assembly lack POLE2; *Demodex* transcriptomes lack POLE3 and CHRAC15 (and two lack POLE2). | **Supported** |
| *Floracarus perrepae* lost POLE2 | A partial POLE2 exon is present (87 bits, 106 aa). | **Refuted** |
| Retained POLE2 diverges faster than its paralogs | Acariform-to-control tree-length ratio 2.04× that of POLD2 [1.79–2.38]; 1.99–2.16 under alternative topologies and long-branch removal; crown only 1.80. 7PFO contact overlap of deletions P = 0.050 (4 Å) / 0.098 (5 Å), exploratory. | **Supported** |
| POLE2 is the only protein whose entropy rises | POLE3 also rises once controls are rarefied; entropy is reported descriptively. | **Not supported** |
| No POLE1 C-terminal reads in raw WGS | 0 observed vs 3.4–5.4 expected under diverged-gene scenarios (P(0) = 0.005–0.035; wide intervals). The conjecture page's larger search (333 M reads) is the main raw-read evidence. | **Supported, modest** |
| Microsynteny shows physical deletion | Retained genes are bracketed in only 2/114 eligible combinations, so bracketing cannot tell loss from retention. | **Uninformative** |

## Repository layout

```
manuscript/           paper (manuscript.tex / .pdf, table1_counts.tex)
figures/              Figures 1–4 (PDF and PNG), drawn by audit/scripts/a08 and a16 from computed tables
tables/               Tables S1–S17 (TSV) and tables/README.md, copied by audit/scripts/a09 from audit/results
scripts/01–10         original pipeline (Google Antigravity); several claims superseded, see audit/CHANGELOG.md
results/              outputs of scripts/01–10 (BLAST databases excluded); read by the audit scripts
audit/scripts/a00–a23 independent audit and re-analysis (Anthropic Claude)
audit/results/        audit outputs and trees (results/trees); manuscript_numbers.tsv lists every number in the paper
audit/CHANGELOG.md    every change from the original analysis, with reasons
data/seeds, data/hmms small curated inputs (human seed proteins, chelicerate ortholog sets)
```

Genomes, proteomes, GFF3 files and PDB structures (3.5 GB) are not in git. `scripts/01`–`03` re-download them from NCBI, ENA and RCSB PDB.

## Where each number comes from

| Paper item | Script | Output |
|---|---|---|
| Table 1, Fig. 1, Table S1 (presence calls) | `audit/scripts/a08` (from a01, a04, a13 and the original census) | `tables/TableS1a_presence_calls.tsv`, `manuscript/table1_counts.tex` |
| Profile assignment, paralog decoys, fusion trimming | `audit/scripts/a01` | `audit/results/a01_*.tsv` |
| Histone-fold ML trees (Table S7a) | `audit/scripts/a01b` | `audit/results/a01b_tree_placements.tsv` |
| POLE2 entropy, deletions (Fig. 2B–C) | `audit/scripts/a02` | `audit/results/a02_*.tsv` |
| Raw-read counts (Table S4b) | `audit/scripts/a03` | `audit/results/a03_*.tsv` |
| Logan filters and gate, CTF8–DERPC (Fig. 3B, Table S3) | `audit/scripts/a04` | `audit/results/a04_*.tsv` |
| Microsynteny (Table S15) | `audit/scripts/a05` | `audit/results/a05_*.tsv` |
| Genome searches with Parasitiformes withheld | `audit/scripts/a07` | `audit/results/a07_sixframe_leave_one_out.tsv` |
| 2017 *D. pteronyssinus* candidates (Table S9) | `audit/scripts/a11`, `a23` | `audit/results/a11_*.tsv`, `a23_*.tsv` |
| *D. farinae* foreign genome: depth, Hi-C, PacBio, identity null, affinity (Table S10) | `audit/scripts/a12` | `audit/results/a12_*.tsv` |
| Unified genome scan of 25 assemblies (Table S2) | `audit/scripts/a13` | `audit/results/a13_*.tsv` |
| Raw-read scenarios, *D. farinae* run power (Fig. 3A, Tables S4a, S5) | `audit/scripts/a14` | `audit/results/a14_*.tsv` |
| POLE2 tree-length ratios and robustness, 7PFO at 4/5 Å (Fig. 2A, Table S6) | `audit/scripts/a15` | `audit/results/a15_*.tsv` |
| Loss mapping (Fig. 4, Table S13) | `audit/scripts/a16` (run by a08) | `audit/results/a16_*.tsv` |
| Withheld-clade sensitivity (Table S12) | `audit/scripts/a17` | `audit/results/a17_*.tsv` |
| MetaInvert POLE2, B-subunit and POLE1 trees (Tables S7b–c, S16) | `audit/scripts/a18` | `audit/results/a18_*.tsv`, `audit/results/trees/` |
| *Blomia* contigs vs three assemblies (Table S11) | `audit/scripts/a19` | `audit/results/a19_*.tsv` |
| Assemblies, BUSCO, shared accessions (Table S8) | `audit/scripts/a20` | `audit/results/a20_*.tsv` |
| Domain-wise fusion check (Table S14) | `audit/scripts/a21` | `audit/results/a21_*.tsv` |
| Weak Logan hits re-classified (Table S17) | `audit/scripts/a22` | `audit/results/a22_*.tsv` |
| All figures and the numbers table | `audit/scripts/a08` | `figures/`, `audit/results/manuscript_numbers.tsv` |

## Reproducing

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# external tools: DIAMOND 2.2.9, HMMER 3.4, BLAST+ 2.17, MAFFT 7.526, IQ-TREE 3.1.4
python scripts/01_curate_catalog_and_seeds.py      # then 02, 03 (downloads), 04-10 (original pipeline)
cd audit && for s in a01 a01b a01c a02 a03 a04 a05 a07 a11 a12 a13 a14 a15 a17 a18 a19 a20 a21 a22 a23 a08 a09; do python scripts/${s}_*.py; done
```

The audit scripts use paths relative to the repository and run at low priority (`nice -n 19`). Set the thread count with `AUDIT_THREADS` (default 2). See `audit/README.md` for details.

## Related work

- The Conjecture #235 page (published 17 December 2026) already reports the absence of POLE1 and DCC1 from acariform assemblies, transcripts and raw reads, and judged the earlier dust-mite POLE1 sequences foreign. Of our accessions, 15 assemblies and 6 runs are also listed there (Table S8).
- Greenhalgh et al. 2020 (eLife) and MetaInvert (Collins et al. 2023) recorded partial gaps; we trace and correct them.
- Dallaire et al. 2025 (bioRxiv, [doi:10.1101/2025.09.02.673565](https://doi.org/10.1101/2025.09.02.673565)) report loss of the leading-strand polymerase in Glomeraceae and Microsporidia; Kazlauskas et al. 2020 review B-family polymerase losses. We found no article reporting Pol ε or CTF18–RFC loss in mites.
- No independent verification of #235 had been posted on Zenodo as of 20 December 2026.

## AI assistance disclosure

The author conceived and directed this study and takes responsibility for its content.
- **Original analysis.** The pipeline (`scripts/01–10`), its figures and a first draft were produced with Google Antigravity (Gemini).
- **Audit and revision.** The audit and re-analysis (`audit/`), the figures, the tables and the revised manuscript were produced with Anthropic Claude (Claude Code). A review by another AI reviewer (Astra) prompted the second revision (`audit/CHANGELOG.md`, G).

No AI system is an author. All data are public (NCBI, ENA, Ensembl Metazoa, UniProt, RCSB PDB, Logan v1.2).

## Licence

Code: MIT. Manuscript, figures and derived tables: CC BY 4.0. See `LICENSE`.

Cite the preprint, Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25456450](https://doi.org/10.5281/zenodo.25456450), or this repository: Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25456344](https://doi.org/10.5281/zenodo.25456344) (see `CITATION.cff`).
