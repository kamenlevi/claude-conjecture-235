# Audit change log (Conjecture #235)

This log compares the original study (Google Antigravity: `../scripts/01–10` and the first manuscript, preserved in the first git commit) with the audited and revised version (`../manuscript/manuscript.tex`, `scripts/a00–a23`). Each entry gives the problem, the fix, and the effect on the claims.

## A. Statistics and inference

1. **Species-level Fisher tests were pseudoreplicated.**
   - Species within Acariformes share ancestry, so 0/16 vs 13/14 is one inferred loss event, not 30 independent observations.
   - Fix: presence/absence is now reported as descriptive counts only, with no p-values.
   - The loss is placed on the tree by parsimony across all datasets (Fig. 1).
2. **The POLE2 decay tests were replaced** (`a02`).
   - The site-wise Mann–Whitney tests treated alignment columns as independent and drew species from one phylogeny. They are kept only as descriptive output.
   - Main test: fixed-topology branch-length comparison.
     - Pruned species tree; LG+G4 branch lengths in IQ-TREE 3.
     - Same matched species set across POLE2, POLD2, POLA2 and PSF1.
     - Acariform fragments removed; fused partners trimmed.
     - 100 site bootstraps.
   - Result: POLE2 evolves 1.9–2.0× faster in Acariformes than its B-subunit paralogs and PSF1, and no bootstrap ratio is ≤1. The excess is concentrated on the acariform stem.
3. **The entropy claim was corrected.**
   - "POLE2 is the only protein whose within-clade entropy increases" does not hold.
     - With the Dinothrombium fragment removed, raw ΔH for POLE2 is −0.015.
     - When controls are rarefied to the acariform sample size, POLE3 also shows a positive shift.
   - The original ΔH p-values (1.14e-4, 4.45e-12) could not be reproduced.
   - Rarefied ΔH with bootstrap intervals is now reported for all six proteins.
4. **POLE2 numbers were hard-coded in the original figure script.**
   - Affected: p-values 2.0e-21, 1.8e-15, 1.1e-4 (`../scripts/10`, lines 327–333) and "5 deletions" (lines 358–359).
   - All POLE2 numbers are now computed by `a02`, and `a08` draws Fig. 2 from those tables.
5. **The deletion claim gained a null model and paralog comparisons.**
   - Permutation test for overlap between deletions and 7PFO contacts: 4 of 5 deletions touch a ≤4 Å contact, expected 1.73, p ≈ 0.05.
   - Paralogs are now reported too: POLA2 has 3–5 acariform-specific deletions, POLD2 2, POLD1 1–2.
6. **The raw-read test was calibrated** (`a03`).
   - Varroa/V. jacobsoni database self-hits were removed from the positive control.
   - Expected counts are scaled by the detection efficiency of genes that are present but diverged (POLE2, POLE3, PSF1, POLD2).
   - Result: the C-terminal deficit remains, but at POLE2/POLE3-like efficiency P(0) is 0.005–0.035. The original p of 7.7e-15 overstated it.

## B. Homology searches

7. **Fused annotations were trimmed.**
   - Blomia KAJ6217613.1 (1,002 aa) and Dinothrombium RWS12041.1 are POLE2 + AGXT2 fusions.
   - Fragariocoptes KAG9508510.1 "POLE3" is 993 aa.
   - Orthologs are trimmed to the human-aligned span (±20 aa) before profiles and alignments are built.
8. **Hidden-homolog search added** (`a01`, `a01b`, `a01c`).
   - Acariform-specific and pan-chelicerate profiles, plus decoy profiles, with each sequence assigned to its best-scoring profile.
   - Acariform-query tblastn of all 17 acariform genomes.
   - Histone-fold ML trees: POLE3 vs NFYB/DR1, and POLE4/CHRAC15 vs NFYC/DRAP1. Each tree receives only the spider-mite candidates of its own fold type, because an out-of-family sequence attaches to whichever clade is least distant.
9. **Corrections found by the genome-wide scan:**
   - *Floracarus perrepae* has a partial POLE2. The original claimed "zero POLE2".
   - *Fragariocoptes setiger* has an unannotated POLE2.
   - *Polyphagotarsonemus latus* has POLE2, but no POLE3/CHRAC15 was detected.
10. **The six-frame positive controls were self-hits** (`a07`).
    - The Galendromus and Varroa genomes had been searched with their own proteins.
    - Leave-one-out and Parasitiformes-out controls show that large genes are still recovered.
    - Varroa POLE4 and Galendromus CHRAC15 are missed when only human and Solifugae queries are used. Genome-only absence of small histone folds is therefore reported as weak evidence.
11. **The six-frame "CTF18" hits are 26S proteasome Rpt AAA+ ATPases.** These 45–60 bit hits in 14/17 genomes had not been reported; they are now reported and explained.

## C. Contamination and forensics

12. **Logan re-calls** (`a04`) now apply four filters:
    - a human-contamination filter (best hit human, ≥80% aa identity);
    - a DERPC-only filter for tick "CTF8" fusion hits;
    - a completeness gate: ≥3 of 4 of POLD1/POLA1/MCM2 ≥100 bits and PSF1 ≥60 bits;
    - a depth rule for DNA datasets: contigs below 0.2× the POLD1/POLA1 contig depth are flagged as likely contaminants.
    Effects:
    - Palpigradi (0/4 gates) and Bdellidae *Neomolgus* (2/4) are uninformative for absence calls.
    - The *Mesoplophora* POLE1-N hit is a low-depth (0.05×) contig.
13. **Blomia "alveolate" tail.**
    - The blastp support was weak: the top hit is a beetle at 29% identity; the highest identity is *Malassezia* at 35%.
    - New claim: the tail is not in the *B. tropicalis* genome and is not in 4 of 5 Logan DNA assemblies (the fifth, WGS52, is human contamination). Origin unresolved.
    - None of the 22 *Blomia* Logan contigs that keep a lost-gene hit after filtering matches the *B. tropicalis* genome (blastn, E ≤ 1e-10). These include POLE1 N-terminal contigs of up to 254 bits from an ONT genome run and a metagenomic run, plus one CTF18 contig.
    - Positive control: 16 of 18 POLD1/POLA1 control contigs from the same runs match the genome at ~100% identity. The two that do not are human contigs from RNA50.
14. **The *D. farinae* POLE1 contig (NW_027461524.1) is now shown to be foreign.**
    - Its proteins are a median 43.5% identical to *D. pteronyssinus*; random *D. farinae* proteins are 77.5% identical.
    - An independent *D. farinae* WGS run has 0 POLE1 reads vs 43 POLD1 reads.
15. **CTF8–DERPC.**
    - The tick RefSeq proteins are DERPC (N-terminal) fused to CTF8 (C-terminal). The original text said "CTF8–DERPC readthrough with DERPC downstream", which is the wrong orientation.
    - The acariform contigs map only to the DERPC part.
16. **The Hypochthonius PacBio raw run (ERR15977476) failed silently** because of a wrong `_1.fastq.gz` URL. It is now reported as not tested.
17. **The single *T. urticae* "CTF18" read does not map to the *T. urticae* genome.** It is reported as a probable foreign or generic P-loop read.

## D. Microsynteny

18. **Synteny was redone with proteome-wide 1:1 RBH orthologs and a random-gene null** (`a05`).
    - Flanks bracket a random gene in only 3.5% of cases on average, so microsynteny between Parasitiformes and Acariformes is largely eroded.
    - Lost genes are bracketed in 5 of 60 source–target pairs, and retained replisome genes in only 2 of 120. Bracketing therefore cannot tell loss from retention at this distance.
    - The Blomia DCC1 "195 bp" and *T. urticae* POLE4 "15-gene span" examples do not survive RBH.
    - Synteny is now presented as weak supporting evidence only.

## E. Claims softened or removed

19. **"All 10 chelicerate orders" and "every non-acariform chelicerate order on Earth" were removed.**
    - 9 non-acariform orders were sampled.
    - Palpigradi is uninformative, and Ricinulei/Solifugae evidence is transcriptome-based.
    - Amblypygi, Thelyphonida, Schizomida, Opilioacarida and Pycnogonida were not sampled.
20. **"~410 Mya" was removed:** no dating analysis was done.
21. **"Exact single-origin dating", "decisive" and "most conclusively" were replaced** by a parsimony statement. Endeostigmata and Enarthronota lack the module, so the loss most parsimoniously predates the crown of the sampled Acariformes.
22. **"Spider mites replicate without any Pol ε subunit"** is kept for POLE1, POLE2 and POLE4 in Tetranychoidea and *Halotydeus*. POLE3 absence rests on proteomes, best-profile assignment, genome tblastn and trees. CHRAC15 is lost together with POLE3.
23. **Table 1 inconsistencies fixed.**
    - POLE1_Ncat was shown as 0/16 with the p-value for 1/16.
    - The "0.0" HMM medians were post-filter values; the raw acariform medians are 72.5 and 85.8 bits.
24. **The read count** is reported consistently as 3,387,530 acariform reads (5,958,283 including Varroa).
25. **Citations.**
    - Kesti 1999 and Dua 1999 are now cited for the essential C-terminal half of Pol2; Yeeles 2017 had been cited for it.
    - Yu 2018 (Dpb3–Dpb4 parental histone transfer) and Pepato & Klimov 2015 (Solifugae as sister to Acariformes; Endeostigmata as early-branching) were added.
    - Uncited references were removed.
26. **The disclosure names both AI systems:** Google Antigravity (Gemini) for the original analysis, Anthropic Claude for the audit and revision.

## F. Publication preparation

27. **Git history preserves the original.** The original analysis is preserved unchanged as the first git commit ("Antigravity original analysis").
28. **Original scripts are now portable.** `scripts/01–10` use repository-relative paths instead of `/Users/...`. The hmmsearch header lines in `results/diamond_tmp/*_hmm.tbl` no longer contain local paths. `scripts/09` now accepts only well-formed run accessions (`[SED]RR` + digits) before building download commands.
29. **Tables replaced.** `tables/` now holds Tables S1–S7 copied from `audit/results` by `a09`. The original Tables S1–S4 (Fisher tests, unfiltered Logan calls) are superseded and remain in git history.
30. **Promotion script.** `a10_promote_manuscript.py` moves the reviewed manuscript and figures into `manuscript/` and `figures/` and recompiles with a zero-warning check.

## G. Revision after an independent review (20 December 2026)

An independent AI review (Astra) judged the first revision "major revision, not ready for bioRxiv". Each point and its fix:

31. **Greenhalgh et al. 2020 candidates (a11, a18, a23).**
    - The 2017 *D. pteronyssinus* assembly (GCA_001901225.2) has exactly two POLE1-assignable loci and two POLE1-like RefSeq models (XP_027202875.1, XP_027200348.1).
    - Both lie on foreign scaffolds that are absent from the current assembly: one shared at 98% identity with the unplaced *D. farinae* scaffolds, one with 57.7% GC.
    - The loci hit by CTF18 queries are RFC paralogs.
    - In a POLE1 tree, all three foreign POLE1 sequences group with the gregarine *G. niphandrodes* (UFBoot 100).
    - The two TrEMBL dust-mite entries named on the conjecture page are these two models.
    - The authors' own AUGUSTUS models (g2963.t1, g2828.t1) are not public, so they could not be mapped directly; the text says so.
32. **MetaInvert (a13, a18).** POLE2 is present in MetaInvert's own *N. palustris* and *P. peltifer* assemblies and in five oribatid genomes of the panel. In a B-subunit tree, all 19 acariform candidates fall in the POLE2 clade (UFBoot 100). The MetaInvert POLE2 call is reported as a false negative.
33. **One rule for absence (a13, a17, a20, a21).**
    - A single genome scan of all 25 acariform assemblies replaces the 8- and 17-genome scans.
    - Absence is scored only where sensitivity was shown. Small histone folds are not scored in genome-only assemblies; this applies equally to *H. destructor* and *P. latus*.
    - Withheld-clade tests recover 83/83 orthologs.
    - All four Tetranychoidea now have genome scans.
    - Domain-wise searches of the untrimmed proteomes find no hidden lost-gene domain, and no acariform protein has a domain on the POLE1 C-terminal or CysB-tail profiles (per-species scores with the winning alternative family: Table S14b).
    - Completeness: NCBI BUSCO where available, contiguity and control-gene recovery (Table S8). BUSCO was not rerun on every assembly, which would take many hours; this is stated as a limitation.
34. **Numbers.**
    - Synteny: 5 lost and 10 retained genes, 54/60 and 114/120 eligible combinations, all listed (Table S15).
    - Neomolgus and Eukoenenia controls below the gate are shaded separately.
    - The 9 genome-only columns are separated from rescues in proteome species (footnote e).
    - 13 Logan survey datasets vs 9 *Blomia* forensic runs are distinguished.
    - DERPC coordinates are given.
    - Decoys: 11 decoy-only paralogs plus REV3L, RFC1 and RFC2 among the seeds.
    - Ten sampled groups, nine informative.
    - Lost-gene Logan calls use ≥ 50 bits, as computed; every 40–50-bit assignment was re-classified (a22). None is a credible acariform CTF18 or POLE1.
    - Table 1 now counts partial POLE2 detections as present (12/16 proteome species, 8/9 genomes), matching the loss mapping.
35. **Raw reads (a14).**
    - Detection efficiency is calibrated only on runs whose genomes carry the gene, so *T. urticae* is excluded for POLE2 and POLE3.
    - Results are reported as scenarios with exact intervals. POLE2-like: 5.4 expected, P(0) = 0.005, conditional 0.012. POLE3-like: 3.4, 0.035, 0.052.
    - "12 C-terminal reads" includes the 2 CysB-tail reads.
    - The conjecture page's larger raw-read search (333 million reads) is cited; ours is a secondary check.
36. **POLE2 (a15).**
    - Phrased as a tree-length ratio (2.04× POLD2), with taxa, rooting, stem definition and per-gene branch lengths.
    - Robust to two alternative topologies (1.99, 2.04), long-branch removal (2.08, 2.16) and crown only (1.80).
    - Entropy is descriptive; identity uses a leave-self-out consensus.
37. **7PFO.** Reported at 4 Å (P = 0.050) and 5 Å (P = 0.098), with the placement rule; labelled exploratory.
38. **Contamination (a12, a14, a19).**
    - *D. farinae* unplaced scaffolds: sequenced at 0.12–0.20× Illumina depth and 0.23× PacBio density; 0 of about 206 expected Hi-C ends.
    - PacBio linkage (1.9%) is at the chimera background (2.5%).
    - 205/229 of their proteins have their best hit among alveolates.
    - The neighbouring-gene matched-window null is extreme.
    - The independent run's detection power is stated (72 reads expected if conserved, 4 if POLE2-like).
    - *Blomia*: no lost-gene contig matches any of three *B. tropicalis* assemblies (16/18 controls do), and they sit at a median 0.05× of control depth.
    - The *Mesoplophora* fragment changes no conclusion.
39. **Precedent.**
    - The conjecture page's searches (96 genomes, 202 RNA runs, 333 million raw reads, TrEMBL annotations, the gregarine-like *D. farinae* gene) are described accurately.
    - The paper states that the POLE1 result is not new, lists what is new, and gives shared accessions (Table S8).
    - Kazlauskas 2020, Garbacz 2018, Poot 2000, Corona 2000, Collins 2023 and Greenhalgh 2020 were added, with the search scope and date.
40. **Loss mapping (a16, Figure 4).**
    - Dollo and Fitch parsimony on a working tree, with unknowns coded.
    - A strict rerun ignores absences from RNA-only and fragmented datasets.
    - Every lost gene maps to a single loss on the acariform stem.
    - No dating, ordering or replacement claims.
41. **Title** changed to "Comparative genomic evidence for loss of POLE1 and CTF18–RFC components in acariform mites: an independent test of Claude Conjecture #235".
42. **Reproducibility.** Tables S1–S17 (40 files) with `tables/README.md` mapping each to its script; trees in `audit/results/trees/`; every number in `manuscript_numbers.tsv`.
43. **Independent number check.** A read-only cross-check of every number in the text against the result tables found 17 problems, all fixed:
    - depth ranges, chromosome identity range and Hi-C mapping rate;
    - the single-tip losses (spiders vs harvestman vs ricinuleid; *Eremobates*);
    - the count of human-like contigs removed (four);
    - *Blomia* control genes (POLD1/POLA1 only);
    - the Logan denominator (1/6);
    - oribatid counts;
    - the CTF18 locus count (135 of 137);
    - the foreign-scaffold exclusion, now also applied in Table S2b;
    - the 2017-assembly CTF8 locus (DERPC part);
    - POLE2/POLE3/CHRAC15 absences in *Demodex* and *Eniochthonius*;
    - the BUSCO range;
    - deletion boundaries across alignment variants.

    The superseded a02 branch-length values are labelled as such in `manuscript_numbers.tsv`. Hi-C read accounting, PacBio end-alignment counts and assembly submitters are now written to result tables.

