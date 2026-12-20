#!/usr/bin/env python3
"""
Audit step 9: copy the supplementary tables cited by the revised manuscript from audit/results/ into the
top-level tables/ folder under stable names (Tables S1-S16; letters mark the parts of one table). Values are
copied unchanged; tables/README.md lists each file, its source and the script that writes it.
"""
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import ROOT, OUT, WORK

# name in tables/  ->  (source in audit/results/, script that writes it, description)
TABLES = {
    "TableS1a_presence_calls.tsv": ("TableS1_presence_calls.tsv", "a08", "presence state of every gene in every dataset (Figure 1, Table 1)"),
    "TableS1b_presence_scores_long.tsv": ("TableS1b_presence_scores_long.tsv", "a08", "score, hit and pipeline behind every cell of Table S1a"),
    "TableS2a_genome_scan_loci.tsv": ("a13_genome_loci.tsv", "a13", "every locus of the unified genome scan, with its assignment, runner-up family and filters (accepted and rejected)"),
    "TableS2b_genome_scan_calls.tsv": ("a13_genome_calls.tsv", "a13", "per-genome, per-gene call of the unified genome scan"),
    "TableS3_logan_gated_calls.tsv": ("a04_logan_decontaminated_gated.tsv", "a04", "Logan survey calls after the human and DERPC filters, with the completeness gate"),
    "TableS4a_rawread_runs.tsv": ("a14_rawread_runs.tsv", "a14", "raw-read runs, depth and per-gene read counts"),
    "TableS4b_rawread_counts_all.tsv": ("a03_rawread_counts_recomputed.tsv", "a03", "raw-read counts for all genes, including Varroa with and without Varroa proteins"),
    "TableS5a_rawread_scenarios.tsv": ("a14_rawread_scenarios.tsv", "a14", "raw-read sensitivity scenarios (efficiency, expected reads, P(0), conditional P)"),
    "TableS5b_dfarinae_run_detection_power.tsv": ("a14_dfa_run_detection_power.tsv", "a14", "detection power of the D. farinae run SRR3098964"),
    "TableS6a_pole2_topology_robustness.tsv": ("a15_pole2_topology_robustness.tsv", "a15", "POLE2/paralog tree-length ratios under three topologies and branch removals"),
    "TableS6b_pole2_taxa.tsv": ("a15_pole2_taxa.tsv", "a15", "taxa and sequences of the POLE2 rate test"),
    "TableS6c_pole2_branch_lengths.tsv": ("a15_pole2_branch_lengths_T0.tsv", "a15", "per-gene branch lengths on the working topology (stem, crown, controls)"),
    "TableS6d_site_identity_leave_self_out.tsv": ("a15_site_identity_leave_self_out.tsv", "a15", "site identity with a leave-self-out control consensus"),
    "TableS6e_pole2_7pfo_contacts.tsv": ("a15_pole2_contact_overlap_4A_5A.tsv", "a15", "overlap of acariform POLE2 deletions with 7PFO contacts at 4 and 5 A (exploratory)"),
    "TableS7a_histone_fold_tree_placements.tsv": ("a01b_tree_placements.tsv", "a01b", "placement of histone-fold candidates"),
    "TableS7b_bsubunit_and_pole1_tree_placements.tsv": ("a18_tree_placements.tsv", "a18", "B-subunit tree (POLE2 candidates) and POLE1 catalytic-half tree (foreign sequences)"),
    "TableS7c_reference_pole1_proteins.tsv": ("a18_reference_pole1_proteins.tsv", "a18", "non-animal POLE1 proteins used in the POLE1 tree"),
    "TableS8a_assemblies.tsv": ("a20_assemblies.tsv", "a20", "every assembly: accession, contiguity, NCBI BUSCO, control-gene recovery, overlap with the conjecture page"),
    "TableS8b_runs_shared_with_conjecture_page.tsv": ("a20_runs_shared_with_conjecture_page.tsv", "a20", "raw-read and Logan runs and their overlap with the conjecture page"),
    "TableS9a_dpt2017_loci.tsv": ("a11_dpt2017_loci.tsv", "a11", "POLE1, POLE4 and CTF18-RFC loci in the 2017 D. pteronyssinus assembly (Greenhalgh et al. 2020)"),
    "TableS9b_dpt2017_scaffolds.tsv": ("a11_dpt2017_scaffolds.tsv", "a11", "scaffolds carrying those loci: GC, presence in the current Dpt and in Dfa"),
    "TableS9c_trembl_dust_mite_pole1.tsv": ("a23_trembl_dust_mite_pole1.tsv", "a23", "the two TrEMBL dust-mite POLE1 entries named on the conjecture page, matched to the 2017-assembly models"),
    "TableS10a_dfarinae_sequences.tsv": ("a12_dfa_sequences.tsv", "a12", "every D. farinae sequence vs both D. pteronyssinus assemblies"),
    "TableS10b_dfarinae_protein_identity.tsv": ("a12_dfa_scaffold_protein_identity.tsv", "a12", "sister-species protein identity per scaffold"),
    "TableS10c_dfarinae_matched_window_null.tsv": ("a12_dfa_matched_window_null.tsv", "a12", "matched-window null for NW_027461524.1"),
    "TableS10d_dfarinae_illumina_depth.tsv": ("a12_dfa_illumina_depth.tsv", "a12", "Illumina depth per sequence"),
    "TableS10e_dfarinae_hic_pairs.tsv": ("a12_dfa_hic_class_pairs.tsv", "a12", "Hi-C pairs by sequence class"),
    "TableS10e2_dfarinae_hic_read_accounting.tsv": ("a12_dfa_hic_read_accounting.tsv", "a12", "Hi-C reads streamed and mapped, and unplaced-scaffold ends observed vs expected"),
    "TableS10f_dfarinae_pacbio_linkage.tsv": ("a12_dfa_pacbio_linkage_summary.tsv", "a12", "PacBio read density and linkage against the chimera background"),
    "TableS10g_foreign_protein_affinity.tsv": ("a12_foreign_protein_affinity_summary.tsv", "a12", "best-hit group of proteins on host and foreign scaffolds"),
    "TableS11_blomia_contigs_three_assemblies.tsv": ("a19_blomia_contigs_three_assemblies.tsv", "a19", "Blomia lost-gene and control contigs vs three B. tropicalis assemblies, with k-mer depth"),
    "TableS12_withheld_clade_recovery.tsv": ("a17_withheld_clade_recovery.tsv", "a17", "withheld-clade sensitivity tests, every ortholog"),
    "TableS13a_loss_mapping.tsv": ("a16_loss_mapping.tsv", "a16", "Dollo losses and Fitch steps per gene, all datasets and strict"),
    "TableS13b_species_states.tsv": ("a16_species_states.tsv", "a16", "merged per-species states used for the loss mapping"),
    "TableS14a_domainwise_lostgene_envelopes.tsv": ("a21_domainwise_lostgene_envelopes.tsv", "a21", "every domain envelope assigned to a lost-gene profile in the untrimmed acariform proteomes"),
    "TableS14b_pole1_segment_scores.tsv": ("a21_pole1_segment_scores.tsv", "a21", "per species and POLE1 segment: best domain score on the segment profile and the family that wins the same envelope"),
    "TableS15_synteny_focal_genes.tsv": ("a05_synteny_focal_genes.tsv", "a05", "microsynteny per gene, source and target"),
    "TableS16_metainvert_pole2_loci.tsv": ("a18_metainvert_pole2_loci.tsv", "a18", "B-subunit loci in the MetaInvert N. palustris and P. peltifer assemblies"),
    "TableS17a_logan_weak_hits_reclassified.tsv": ("a22_logan_weak_hits_reclassified.tsv", "a22", "every Logan contig assigned to a lost or retained gene at >= 40 bits, re-searched against the paralog-aware reference"),
    "TableS17b_logan_weak_hits_summary.tsv": ("a22_logan_weak_hits_summary.tsv", "a22", "summary of Table S17a by dataset set, gene and score band"),
}


def main():
    dst = ROOT / "tables"
    dst.mkdir(exist_ok=True)
    for old in dst.glob("TableS*.tsv"):
        if old.name not in TABLES:
            old.unlink()
    lines = ["# Supplementary tables", "",
             "Copied unchanged from `audit/results/` by `audit/scripts/a09_publish_tables.py`. "
             "Rebuild a table with `python audit/scripts/<script>.py`, then rerun a09.", "",
             "| File | Source | Script | Content |", "|---|---|---|---|"]
    for name, (src, script, desc) in TABLES.items():
        shutil.copyfile(OUT / src, dst / name)
        lines.append(f"| `{name}` | `audit/results/{src}` | `{script}` | {desc} |")
        print(f"tables/{name}  <-  audit/results/{src}")
    # trees: histone-fold trees (a01b), POLE2 rate trees on each topology/variant (a15, full-data estimate only)
    # and the placement trees (a18, already in results/trees)
    trees = OUT / "trees"
    trees.mkdir(exist_ok=True)
    for t in sorted((WORK / "a01").glob("*.treefile")):
        shutil.copyfile(t, trees / f"histone_fold_{t.name}")
    for t in sorted((WORK / "a15").glob("*_0.treefile")):
        shutil.copyfile(t, trees / f"pole2_rate_{t.name.replace('_0.treefile', '.treefile')}")
    lines += ["", "Trees (Newick) are in `audit/results/trees/`: `histone_fold_*` (a01b), `pole2_rate_*` "
              "(a15; fixed topology, branch lengths of each protein), `Bsubunit_*` and `POLE1_catalytic_placement` (a18)."]
    (dst / "README.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
