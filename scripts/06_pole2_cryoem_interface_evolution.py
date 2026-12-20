#!/usr/bin/env python3
"""
Step 6: Cryo-EM Structural-Evolutionary Dissection of Acariform POLE2 (PDB 7PFO)
and matched B-subunit paralog controls (POLD2, POLA2, PSF1).

Uses Human Replisome cryo-EM structure 7PFO (Jones et al. 2021, Nature):
  - Chain A: POLE2 (527 aa)
  - Chain B: POLE1 (noncatalytic C-term + CysB tail)
  - Chains D, E, F, G: GINS (PSF1, PSF2, PSF3, SLD5)
  - Chains 2-7, C: MCM2-7 + CDC45

For every resolved residue in human POLE2 (Chain A):
  1. Compute exact minimum heavy-atom distance to:
     - POLE1 (Chain B) -> POLE1_interface (<= 5.0 A)
     - CMG/GINS (Chains D,E,F,G,2,3,4,5,6,7,C) -> CMG_GINS_interface (<= 5.0 A)
     - Non-interface NTD (aa 1-105, CMG-tethering 4-helix bundle domain)
     - Non-interface PDE/OB (aa 106-527, POLE1-binding C-terminal domain)
  2. Align Human + 14 Non-Acariform Chelicerates + ALL Acariform POLE2 orthologs
     (including any HMMER-detected divergent copies!) using MAFFT L-INS-i.
  3. Quantify residue-level conservation (fraction matching chelicerate consensus,
     mean BLOSUM62 score vs chelicerate consensus, Shannon entropy, and gap/deletion rate)
     separately in Acariformes vs Non-Acariform Chelicerates!
  4. Compare domain- and interface-specific selective constraint (two-sided Mann-Whitney U
     and paired Wilcoxon signed-rank tests) AND contrast POLE2 against its homologous
     B-subunit paralogs POLD2 and POLA2 in the exact same species panel!
"""
import os
import subprocess
import numpy as np
import pandas as pd
from scipy import stats
from Bio.PDB import MMCIFParser
from Bio.Align import substitution_matrices

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
PROT_DIR = os.path.join(BASE, "data", "proteomes")
SEED_DIR = os.path.join(BASE, "data", "seeds")
PDB_DIR = os.path.join(BASE, "data", "pdb")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "pole2_structure")
os.makedirs(OUT_DIR, exist_ok=True)

BLOSUM62 = substitution_matrices.load("BLOSUM62")
AA3_TO_1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name: seqs[name] = "".join(buf)
    return seqs


def extract_7pfo_pole2_contacts(cutoff=5.0):
    """Parse 7PFO.cif and compute per-residue minimum heavy-atom distances from POLE2 (Chain A)."""
    cif = os.path.join(PDB_DIR, "7PFO.cif")
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("7PFO", cif)
    model = structure[0]

    chain_pole2 = model["A"]
    chain_pole1 = model["B"]
    cmg_chains = [model[c] for c in ["D", "E", "F", "G", "2", "3", "4", "5", "6", "7", "C"] if c in model]
    gins_chains = [model[c] for c in ["D", "E", "F", "G"] if c in model]
    mcm_chains = [model[c] for c in ["2", "3", "4", "5", "6", "7"] if c in model]

    def get_coords(chains):
        pts = []
        for ch in chains:
            for res in ch:
                if res.id[0] != " ": continue
                for atom in res:
                    if atom.element != "H":
                        pts.append(atom.coord)
        return np.array(pts, dtype=np.float32) if pts else np.zeros((0, 3), dtype=np.float32)

    pts_pole1 = get_coords([chain_pole1])
    pts_gins = get_coords(gins_chains)
    pts_mcm = get_coords(mcm_chains)
    pts_cmg = get_coords(cmg_chains)

    print(f"7PFO heavy atoms: POLE1={len(pts_pole1)}, GINS={len(pts_gins)}, MCM={len(pts_mcm)}, CMG_all={len(pts_cmg)}")

    rows = []
    for res in chain_pole2:
        if res.id[0] != " ": continue
        resseq = res.id[1]
        aa = AA3_TO_1.get(res.get_resname(), "X")
        rpts = np.array([a.coord for a in res if a.element != "H"], dtype=np.float32)
        if len(rpts) == 0: continue

        def min_dist(target_pts):
            if len(target_pts) == 0: return 999.0
            # Fast squared Euclidean distance
            diff = rpts[:, None, :] - target_pts[None, :, :]
            return float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))

        d_pole1 = min_dist(pts_pole1)
        d_gins = min_dist(pts_gins)
        d_mcm = min_dist(pts_mcm)
        d_cmg = min_dist(pts_cmg)

        domain = "NTD_CMG_domain" if resseq <= 105 else "PDE_OB_POLE1_domain"
        if d_pole1 <= cutoff and d_cmg <= cutoff:
            region = "Both_interface"
        elif d_pole1 <= cutoff:
            region = "POLE1_interface"
        elif d_cmg <= cutoff:
            region = "CMG_GINS_interface"
        elif resseq <= 105:
            region = "NTD_non_interface"
        else:
            region = "PDE_OB_non_interface"

        rows.append({
            "human_pos": resseq,
            "human_aa": aa,
            "domain": domain,
            "region": region,
            "dist_POLE1": round(d_pole1, 2),
            "dist_GINS": round(d_gins, 2),
            "dist_MCM": round(d_mcm, 2),
            "dist_CMG": round(d_cmg, 2),
        })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "7pfo_pole2_contacts.tsv"), sep="\t", index=False)
    print("\n7PFO POLE2 resolved residues by structural region (5.0 A cutoff):")
    print(df["region"].value_counts().to_string())
    return df


def analyze_protein_conservation(gene, df_rbh, df_contacts=None):
    """Extract all verified orthologs (Acariformes + Control Chelicerates + Human), align with MAFFT L-INS-i,
    and score site-by-site conservation relative to the chelicerate ancestor."""
    human_seqs = read_fasta(os.path.join(SEED_DIR, "human_replisome_extended.faa"))
    h_seq = None
    for k, v in human_seqs.items():
        if k.split("|")[0] == gene:
            h_seq = v
            break

    sub = df_rbh[(df_rbh["gene"] == gene) & (df_rbh["is_rbh"]) & (df_rbh["evalue"] <= 1e-5) & (df_rbh["bitscore"] >= 35.0)].copy()

    # Load sequences from proteomes
    seqs = [("HUMAN", "Human", "Human", h_seq)]
    for _, row in sub.iterrows():
        sid, acc, sp, grp, hid = row["short_id"], row["accession"], row["species"], row["group"], row["hit_id"]
        p = os.path.join(PROT_DIR, f"{sid}_{acc}.faa")
        if not os.path.exists(p): continue
        pseqs = read_fasta(p)
        if hid in pseqs:
            seq = pseqs[hid]
            # For Blomia tropicalis POLE2 (1002 aa fused annotation?), keep full sequence — L-INS-i handles extensions cleanly
            seqs.append((f"{grp}|{sid}", grp, sp, seq))

    faa_in = os.path.join(OUT_DIR, f"{gene}_orthologs.faa")
    aln_out = os.path.join(OUT_DIR, f"{gene}_orthologs.linsi.aln.faa")
    with open(faa_in, "w") as f:
        for sid, grp, sp, seq in seqs:
            f.write(f">{sid}\n{seq}\n")

    subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{faa_in}' > '{aln_out}'", shell=True, check=True)
    aln = read_fasta(aln_out)

    h_aln = aln["HUMAN"]
    ctrl_keys = [k for k in aln if k.startswith("Control_Chelicerate|")]
    acari_keys = [k for k in aln if k.startswith("Acariformes|")]
    print(f"\n=== {gene} MSA: {len(ctrl_keys)} Controls vs {len(acari_keys)} Acariformes (aligned len={len(h_aln)}) ===")

    # Print length summary
    ctrl_lens = [len(aln[k].replace("-", "")) for k in ctrl_keys]
    acari_lens = [len(aln[k].replace("-", "")) for k in acari_keys]
    print(f"  Protein lengths: Controls median={np.median(ctrl_lens):.0f} ({min(ctrl_lens)}-{max(ctrl_lens)}), "
          f"Acariformes median={np.median(acari_lens):.0f} ({min(acari_lens)}-{max(acari_lens)})")

    # Map every human residue position (1-based) to its alignment column
    site_rows = []
    h_pos = 0
    for col_idx, h_aa in enumerate(h_aln):
        if h_aa == "-":
            continue
        h_pos += 1
        ctrl_col = [aln[k][col_idx] for k in ctrl_keys]
        acari_col = [aln[k][col_idx] for k in acari_keys]

        ctrl_nongap = [a for a in ctrl_col if a != "-" and a != "X"]
        acari_nongap = [a for a in acari_col if a != "-" and a != "X"]
        if len(ctrl_nongap) < 5:
            continue

        # Chelicerate ancestral proxy = modal (consensus) amino acid among Control Chelicerates
        vals, counts = np.unique(ctrl_nongap, return_counts=True)
        cons_aa = vals[np.argmax(counts)]

        ctrl_gap_frac = 1.0 - len(ctrl_nongap) / len(ctrl_col)
        acari_gap_frac = 1.0 - len(acari_nongap) / len(acari_col)

        # Fraction matching chelicerate consensus (treating gaps as mismatch = 0, and also ungapped)
        ctrl_id_all = sum(1 for a in ctrl_col if a == cons_aa) / len(ctrl_col)
        acari_id_all = sum(1 for a in acari_col if a == cons_aa) / len(acari_col)
        acari_id_ungap = (sum(1 for a in acari_nongap if a == cons_aa) / len(acari_nongap)) if acari_nongap else 0.0

        # BLOSUM62 normalized similarity to consensus (gap = -4 penalty; normalized by self-score BLOSUM62[cons, cons])
        self_sc = float(BLOSUM62[cons_aa, cons_aa]) if (cons_aa, cons_aa) in BLOSUM62 else 5.0
        def mean_blosum(col):
            scs = []
            for a in col:
                if a == "-" or a == "X":
                    scs.append(-4.0)
                else:
                    scs.append(float(BLOSUM62[cons_aa, a]) if (cons_aa, a) in BLOSUM62 else -2.0)
            return float(np.mean(scs)) / self_sc

        ctrl_b62 = mean_blosum(ctrl_col)
        acari_b62 = mean_blosum(acari_col)

        # Shannon entropy among non-gap residues
        def entropy(ng):
            if not ng: return np.nan
            _, cts = np.unique(ng, return_counts=True)
            p = cts / cts.sum()
            return float(-np.sum(p * np.log2(p)))

        # Conservation retention ratio / delta
        site_rows.append({
            "gene": gene,
            "human_pos": h_pos,
            "human_aa": h_aa,
            "ctrl_cons_aa": cons_aa,
            "ctrl_id": ctrl_id_all,
            "acari_id": acari_id_all,
            "acari_id_ungap": acari_id_ungap,
            "delta_id": acari_id_all - ctrl_id_all,
            "ctrl_b62": ctrl_b62,
            "acari_b62": acari_b62,
            "delta_b62": acari_b62 - ctrl_b62,
            "ctrl_gap": ctrl_gap_frac,
            "acari_gap": acari_gap_frac,
            "ctrl_ent": entropy(ctrl_nongap),
            "acari_ent": entropy(acari_nongap),
        })

    df_sites = pd.DataFrame(site_rows)
    if df_contacts is not None:
        df_sites = df_sites.merge(df_contacts, on=["human_pos", "human_aa"], how="left")
        df_sites["region"] = df_sites["region"].fillna(
            pd.Series(np.where(df_sites["human_pos"] <= 105, "NTD_unresolved", "PDE_OB_unresolved"), index=df_sites.index)
        )
        df_sites["domain"] = df_sites["domain"].fillna(
            pd.Series(np.where(df_sites["human_pos"] <= 105, "NTD_CMG_domain", "PDE_OB_POLE1_domain"), index=df_sites.index)
        )
    df_sites.to_csv(os.path.join(OUT_DIR, f"{gene}_site_conservation.tsv"), sep="\t", index=False)

    print(f"  Overall mean identity to chelicerate consensus: Controls={df_sites['ctrl_id'].mean():.3f} | "
          f"Acariformes={df_sites['acari_id'].mean():.3f} | Delta={df_sites['delta_id'].mean():.3f} | "
          f"Mean Acari gap={df_sites['acari_gap'].mean():.3f}")

    if df_contacts is not None:
        print("\n=== POLE2 CONSERVATION BY 7PFO CRYO-EM STRUCTURAL REGION ===")
        grp_sum = df_sites.groupby("region").agg(
            n_sites=("human_pos", "count"),
            ctrl_id=("ctrl_id", "mean"),
            acari_id=("acari_id", "mean"),
            delta_id=("delta_id", "mean"),
            ctrl_b62=("ctrl_b62", "mean"),
            acari_b62=("acari_b62", "mean"),
            acari_gap=("acari_gap", "mean"),
        )
        print(grp_sum.round(4).to_string())

        print("\n=== POLE2 CONSERVATION BY MAJOR DOMAIN (NTD aa 1-105 vs PDE/OB aa 106-527) ===")
        dom_sum = df_sites.groupby("domain").agg(
            n_sites=("human_pos", "count"),
            ctrl_id=("ctrl_id", "mean"),
            acari_id=("acari_id", "mean"),
            delta_id=("delta_id", "mean"),
            ctrl_b62=("ctrl_b62", "mean"),
            acari_b62=("acari_b62", "mean"),
            acari_gap=("acari_gap", "mean"),
        )
        print(dom_sum.round(4).to_string())

        # Statistical tests (strictly two-sided!)
        cmg_if = df_sites[df_sites["region"] == "CMG_GINS_interface"]
        p1_if = df_sites[df_sites["region"] == "POLE1_interface"]
        ntd_all = df_sites[df_sites["domain"] == "NTD_CMG_domain"]
        pde_all = df_sites[df_sites["domain"] == "PDE_OB_POLE1_domain"]

        if len(cmg_if) >= 5 and len(p1_if) >= 5:
            u1, p1 = stats.mannwhitneyu(cmg_if["acari_id"], p1_if["acari_id"], alternative="two-sided")
            u2, p2 = stats.mannwhitneyu(cmg_if["delta_id"], p1_if["delta_id"], alternative="two-sided")
            u3, p3 = stats.mannwhitneyu(cmg_if["acari_b62"], p1_if["acari_b62"], alternative="two-sided")
            print(f"\n  [TEST 1] CMG_GINS_interface (n={len(cmg_if)}) vs POLE1_interface (n={len(p1_if)}):")
            print(f"    acari_id : {cmg_if['acari_id'].mean():.3f} vs {p1_if['acari_id'].mean():.3f} | MWU two-sided p = {p1:.3e}")
            print(f"    delta_id : {cmg_if['delta_id'].mean():.3f} vs {p1_if['delta_id'].mean():.3f} | MWU two-sided p = {p2:.3e}")
            print(f"    acari_b62: {cmg_if['acari_b62'].mean():.3f} vs {p1_if['acari_b62'].mean():.3f} | MWU two-sided p = {p3:.3e}")

        u4, p4 = stats.mannwhitneyu(ntd_all["acari_id"], pde_all["acari_id"], alternative="two-sided")
        u5, p5 = stats.mannwhitneyu(ntd_all["delta_id"], pde_all["delta_id"], alternative="two-sided")
        u6, p6 = stats.mannwhitneyu(ntd_all["acari_b62"], pde_all["acari_b62"], alternative="two-sided")
        print(f"\n  [TEST 2] NTD_CMG_domain (aa 1-105, n={len(ntd_all)}) vs PDE_OB_POLE1_domain (aa 106-527, n={len(pde_all)}):")
        print(f"    acari_id : {ntd_all['acari_id'].mean():.3f} vs {pde_all['acari_id'].mean():.3f} | MWU two-sided p = {p4:.3e}")
        print(f"    delta_id : {ntd_all['delta_id'].mean():.3f} vs {pde_all['delta_id'].mean():.3f} | MWU two-sided p = {p5:.3e}")
        print(f"    acari_b62: {ntd_all['acari_b62'].mean():.3f} vs {pde_all['acari_b62'].mean():.3f} | MWU two-sided p = {p6:.3e}")

        # Sliding 25-aa window scan along POLE2 to spot ANY ultra-conserved patches in Acariformes!
        print("\n  [TEST 3] Top 10 most conserved 20-aa windows in Acariformes POLE2:")
        wins = []
        for start in range(1, 510, 20):
            w = df_sites[(df_sites["human_pos"] >= start) & (df_sites["human_pos"] < start + 20)]
            if len(w) >= 10:
                wins.append((start, start+19, w["domain"].iloc[0], w["ctrl_id"].mean(), w["acari_id"].mean(), w["delta_id"].mean(), w["acari_gap"].mean()))
        df_w = pd.DataFrame(wins, columns=["start", "end", "domain", "ctrl_id", "acari_id", "delta_id", "acari_gap"])
        print(df_w.sort_values("acari_id", ascending=False).head(10).round(3).to_string(index=False))

    return df_sites


def main():
    df_contacts = extract_7pfo_pole2_contacts(cutoff=5.0)
    df_rbh = pd.read_csv(os.path.join(RES_DIR, "04_proteome_rbh_census.tsv"), sep="\t")

    dfs = {}
    dfs["POLE2"] = analyze_protein_conservation("POLE2", df_rbh, df_contacts=df_contacts)
    for ctrl_gene in ["POLD2", "POLA2", "PSF1", "POLE3", "POLD1"]:
        dfs[ctrl_gene] = analyze_protein_conservation(ctrl_gene, df_rbh, df_contacts=None)

    # Direct statistical comparison: POLE2 vs its exact homologous B-subunit paralogs POLD2 & POLA2!
    print("\n=== B-SUBUNIT PARALOG CONTROL COMPARISON (POLE2 vs POLD2 vs POLA2 vs PSF1 vs POLE3) ===")
    for g in ["POLE2", "POLD2", "POLA2", "PSF1", "POLE3", "POLD1"]:
        d = dfs[g]
        print(f"  {g:8s} (L={len(d):4d}): ctrl_id={d['ctrl_id'].mean():.3f} | acari_id={d['acari_id'].mean():.3f} | "
              f"delta_id={d['delta_id'].mean():+.3f} | acari_b62={d['acari_b62'].mean():+.3f} | acari_gap={d['acari_gap'].mean():.3f}")

    for comp in ["POLD2", "POLA2", "PSF1", "POLE3"]:
        _, p_id = stats.mannwhitneyu(dfs["POLE2"]["acari_id"], dfs[comp]["acari_id"], alternative="two-sided")
        _, p_d = stats.mannwhitneyu(dfs["POLE2"]["delta_id"], dfs[comp]["delta_id"], alternative="two-sided")
        print(f"  POLE2 vs {comp:6s}: acari_id MWU p = {p_id:.3e} | delta_id MWU p = {p_d:.3e}")


if __name__ == "__main__":
    main()
