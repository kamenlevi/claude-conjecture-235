#!/usr/bin/env python3
"""
Audit step 15 (review items 6-7): robustness of the POLE2 analysis.

  A. Fixed-topology branch lengths (IQ-TREE 3, LG+G4, -T 1) for POLE2, POLD2, POLA2 and PSF1 on the matched
     6 acariform + 11 control species, under three species-tree topologies (T0 = tree used in the paper,
     Solifugae sister to Acariformes and Parasitiformes sister to both; T1 = Acari monophyletic, Solifugae
     outside; T2 = Parasitiformes sister to Pseudoscorpiones), after removing the acariform taxon with the
     longest POLE2 terminal branch, and after removing the control taxon with the longest POLE2 terminal branch.
     For each variant: (acariform crown + stem) / control tree length, crown-only / control, stem length, and
     the POLE2 / comparator ratio with 100 site bootstraps.
  B. Per-gene branch lengths of every branch on T0 (Table S6b) and the four trees as Newick.
  C. Site identity with a leave-self-out control consensus (each control scored against the consensus of the
     other controls), as descriptive statistics.
  D. Deletion-contact overlap in 7PFO at 4 A and at 5 A (POLE2 residues within the cutoff of POLE1 or CMG),
     with deletions of the observed lengths placed independently and uniformly along the 527-residue chain.
Outputs: audit/results/a15_*.tsv, audit/work/a15/*.treefile
"""
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, OUT, WORK, NICE, THREADS, read_fasta, write_fasta
import a02_pole2_recompute as a02

W = WORK / "a15"
W.mkdir(parents=True, exist_ok=True)
rng = random.Random(2350)
GENES = ["POLE2", "POLD2", "POLA2", "PSF1"]
PARA = "(((Isc_sca,Rsa_san),Otu_tur),(Goc_occ,(Vde_des,Vja_jac)))"
ACARI = "(Dti_tin,(Oni_nit,((Tpu_put,Btr_tro),(Ssc_sca,(Pov_ovi,(Dfa_far,Dpt_pte))))))"
SPIDERS = "(Csc_sco,(Sdu_dum,(Pte_tep,Abr_bru)))"
TOPOLOGIES = {
    "T0_paper": a02.SPECIES_TREE,
    "T1_acari_monophyletic": f"(HUMAN,(Ttr_tri,({SPIDERS},(Lru_rup,(Csc_pse,(Pju_jud,({PARA},{ACARI})))))));",
    "T2_parasitiformes_with_pseudoscorpions": f"(HUMAN,(Ttr_tri,({SPIDERS},(Lru_rup,((Csc_pse,{PARA}),(Pju_jud,{ACARI}))))));",
}


def prune(newick, tips):
    t = Phylo.read(StringIO(newick), "newick")
    for leaf in list(t.get_terminals()):
        if leaf.name not in tips:
            t.prune(leaf)
    s = StringIO()
    Phylo.write(t, s, "newick")
    return s.getvalue().strip().replace(":0.00000", "")


def lengths(treefile, acari_tips):
    t = Phylo.read(treefile, "newick")
    t.root_with_outgroup("HUMAN")
    ca = t.common_ancestor([x for x in t.get_terminals() if x.name in acari_tips])
    crown = sum((c.branch_length or 0) for c in ca.find_clades() if c is not ca)
    stem = ca.branch_length or 0.0
    total = sum((c.branch_length or 0) for c in t.find_clades())
    human = next(x for x in t.get_terminals() if x.name == "HUMAN").branch_length or 0.0
    return crown, stem, total - crown - stem - human


def run_variant(tag, newick, alns, species, acari_tips, n_boot=100):
    tips = ["HUMAN"] + species
    tf = W / f"species_{tag}.nwk"
    tf.write_text(prune(newick, set(tips)) + "\n")
    out = {}
    for g in GENES:
        a = {("HUMAN" if k == "HUMAN" else k.split("|")[1]): v for k, v in alns[g].items()}
        a = {k: v for k, v in a.items() if k in tips}
        names = list(a)
        L = len(next(iter(a.values())))
        reps = [list(range(L))] + [[rng.randrange(L) for _ in range(L)] for _ in range(n_boot)]
        jobs = []
        for bi, cols in enumerate(reps):
            fa = W / f"{tag}_{g}_{bi}.faa"
            write_fasta(fa, [(n, "".join(a[n][c] for c in cols)) for n in names])
            jobs.append(f"{NICE} iqtree3 -s {fa} -te {tf} -m LG+G4 -T 1 --prefix {W}/{tag}_{g}_{bi} -redo -quiet")
        with ThreadPoolExecutor(max_workers=THREADS) as ex:
            list(ex.map(lambda c: subprocess.run(c, shell=True, check=True), jobs))
        vals = []
        for bi in range(len(reps)):
            cr, st, ct = lengths(W / f"{tag}_{g}_{bi}.treefile", set(acari_tips))
            vals.append(((cr + st) / ct, cr / ct, st, cr, ct))
            for ext in (".faa", ".log", ".iqtree", ".ckp.gz", ".model.gz", ".bionj", ".mldist", ".treefile"):
                p = W / f"{tag}_{g}_{bi}{ext}"
                if p.exists() and (bi > 0 or ext not in (".treefile", ".iqtree")):
                    p.unlink()
        out[g] = np.array(vals)
    rows = []
    for g in GENES:
        v = out[g]
        r = dict(variant=tag, gene=g, n_acari=len(acari_tips), n_ctrl=len(species) - len(acari_tips),
                 total_ratio=v[0, 0], total_lo=np.percentile(v[1:, 0], 2.5), total_hi=np.percentile(v[1:, 0], 97.5),
                 crown_ratio=v[0, 1], crown_lo=np.percentile(v[1:, 1], 2.5), crown_hi=np.percentile(v[1:, 1], 97.5),
                 stem=v[0, 2], crown_length=v[0, 3], control_length=v[0, 4])
        if g != "POLE2":
            p2 = out["POLE2"]
            rt, rc = p2[:, 0] / v[:, 0], p2[:, 1] / v[:, 1]
            r.update(POLE2_over_gene_total=rt[0], total_ratio_lo=np.percentile(rt[1:], 2.5),
                     total_ratio_hi=np.percentile(rt[1:], 97.5), POLE2_over_gene_crown=rc[0],
                     crown_ratio_lo=np.percentile(rc[1:], 2.5), crown_ratio_hi=np.percentile(rc[1:], 97.5),
                     boot_frac_total_le_1=float((rt[1:] <= 1).mean()), boot_frac_crown_le_1=float((rc[1:] <= 1).mean()))
        rows.append(r)
    return pd.DataFrame(rows)


def branch_table(tag, acari_tips):
    rows = []
    for g in GENES:
        t = Phylo.read(W / f"{tag}_{g}_0.treefile", "newick")
        t.root_with_outgroup("HUMAN")
        ca = t.common_ancestor([x for x in t.get_terminals() if x.name in acari_tips])
        for c in t.find_clades():
            if c is t.root:
                continue
            tips = sorted(x.name for x in c.get_terminals())
            where = "acariform stem" if c is ca else ("acariform crown" if all(x in acari_tips for x in tips) else
                                                    ("outgroup (HUMAN)" if tips == ["HUMAN"] else "control"))
            rows.append(dict(gene=g, branch="+".join(tips) if len(tips) <= 3 else f"{tips[0]}..({len(tips)} tips)",
                             n_tips=len(tips), partition=where, length=c.branch_length or 0.0))
    return pd.DataFrame(rows)


def leave_self_out_identity(alns, ctrl, acari):
    rows = []
    for g in GENES:
        aln = alns[g]
        h = aln["HUMAN"]
        cols = [i for i, c in enumerate(h) if c != "-"]
        ids_c, ids_a = [], []
        for i in cols:
            cc = {k: aln[k][i] for k in ctrl}
            if sum(x not in "-X" for x in cc.values()) < 5:
                continue
            full = [x for x in cc.values() if x not in "-X"]
            v, n = np.unique(full, return_counts=True)
            cons = v[np.argmax(n)]
            ids_a.append(np.mean([aln[k][i] == cons for k in acari]))
            loo = []
            for k in ctrl:
                rest = [aln[j][i] for j in ctrl if j != k and aln[j][i] not in "-X"]
                v2, n2 = np.unique(rest, return_counts=True)
                loo.append(aln[k][i] == v2[np.argmax(n2)])
            ids_c.append(np.mean(loo))
        rows.append(dict(gene=g, n_sites=len(ids_c), ctrl_identity_leave_self_out=np.mean(ids_c),
                         acari_identity=np.mean(ids_a), delta_identity=np.mean(ids_a) - np.mean(ids_c)))
    return pd.DataFrame(rows)


def contact_overlap(alns_matched, ctrl, acari):
    contacts = pd.read_csv(RES / "pole2_structure" / "7pfo_pole2_contacts.tsv", sep="\t").set_index("human_pos")
    d = a02.site_table(alns_matched["POLE2"], ctrl, acari)
    dels = a02.deletions(d)
    lens = [b - a + 1 for a, b in dels]
    prng = np.random.default_rng(235)
    rows = []
    for cut in (4.0, 5.0):
        flag = ((contacts.dist_POLE1 <= cut) | (contacts.dist_CMG <= cut)).reindex(range(1, 528), fill_value=False).values
        obs = sum(flag[a - 1:b].any() for a, b in dels)
        sims = np.array([sum(bool(flag[s:s + L].any()) for s, L in
                             ((prng.integers(0, 527 - L + 1), L) for L in lens)) for _ in range(20000)])
        rows.append(dict(cutoff_A=cut, deletions=";".join(f"{a}-{b}" for a, b in dels),
                         touching=";".join(f"{a}-{b}" for a, b in dels if flag[a - 1:b].any()),
                         observed=int(obs), expected=float(sims.mean()), perm_p_ge_observed=float((sims >= obs).mean()),
                         frac_residues_in_contact=float(flag.mean()),
                         placement="each deletion placed independently and uniformly along residues 1-527"))
    return pd.DataFrame(rows)


def main():
    orig = {g: read_fasta(RES / "pole2_structure" / f"{g}_orthologs.linsi.aln.faa") for g in a02.GENES}
    ac_all = {g: [k for k in orig[g] if k.startswith("Acariformes|")] for g in a02.GENES}
    ct_all = {g: [k for k in orig[g] if k.startswith("Control_Chelicerate|")] for g in a02.GENES}
    m_ac = sorted(set.intersection(*[set(v) for v in ac_all.values()]))
    m_ct = sorted(set.intersection(*[set(v) for v in ct_all.values()]))
    h = orig["POLE2"]["HUMAN"]
    hcols = [i for i, c in enumerate(h) if c != "-"]
    cov = {k: sum(orig["POLE2"][k][i] != "-" for i in hcols) / len(hcols) for k in ac_all["POLE2"]}
    m_ac2 = [k for k in m_ac if cov.get(k, 1) >= 0.70]
    keep = set(m_ac2) | set(m_ct)
    trim = {g: a02.read_fasta(a02.W / f"{g}_trim.aln") for g in a02.GENES}
    trim = {g: {k: v for k, v in a.items() if k == "HUMAN" or k in keep} for g, a in trim.items()}
    sp = [k.split("|")[1] for k in m_ct + m_ac2]
    acari_tips = [k.split("|")[1] for k in m_ac2]
    print("species:", sp, "\nacari:", acari_tips)

    res = []
    for tag, nwk in TOPOLOGIES.items():
        res.append(run_variant(tag, nwk, trim, sp, acari_tips))
    # long-branch removal on T0: longest POLE2 terminal branch among acariform / control taxa
    t = Phylo.read(W / "T0_paper_POLE2_0.treefile", "newick")
    term = {x.name: x.branch_length for x in t.get_terminals() if x.name != "HUMAN"}
    la = max(acari_tips, key=lambda k: term[k])
    lc = max([k for k in sp if k not in acari_tips], key=lambda k: term[k])
    res.append(run_variant(f"T0_minus_{la}", TOPOLOGIES["T0_paper"], trim, [s for s in sp if s != la],
                           [a for a in acari_tips if a != la]))
    res.append(run_variant(f"T0_minus_{lc}", TOPOLOGIES["T0_paper"], trim, [s for s in sp if s != lc], acari_tips))
    df = pd.concat(res)
    df.to_csv(OUT / "a15_pole2_topology_robustness.tsv", sep="\t", index=False)
    bt = branch_table("T0_paper", set(acari_tips))
    bt.to_csv(OUT / "a15_pole2_branch_lengths_T0.tsv", sep="\t", index=False)
    pd.DataFrame([dict(role="acariform" if s in acari_tips else "control", taxon=s) for s in sp]).to_csv(
        OUT / "a15_pole2_taxa.tsv", sep="\t", index=False)
    lso = leave_self_out_identity(trim, m_ct, m_ac2)
    lso.to_csv(OUT / "a15_site_identity_leave_self_out.tsv", sep="\t", index=False)
    co = contact_overlap(orig, m_ct, m_ac2)
    co.to_csv(OUT / "a15_pole2_contact_overlap_4A_5A.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(df.round(3).to_string(index=False))
    print(lso.round(3).to_string(index=False))
    print(co.to_string(index=False))


if __name__ == "__main__":
    main()
