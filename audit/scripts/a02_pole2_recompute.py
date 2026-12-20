#!/usr/bin/env python3
"""
Audit test 2: recompute every POLE2 number in the manuscript from an archived script, then test
whether it survives (a) ungapped scoring, (b) removal of fragmentary / fused annotations,
(c) sample-size-corrected entropy, and (d) a phylogenetic branch-length test that replaces the
site-wise Mann-Whitney comparisons.

Inputs (read-only): results/pole2_structure/*_orthologs.linsi.aln.faa, 7pfo_pole2_contacts.tsv,
results/04_proteome_rbh_census.tsv, results/diamond_tmp/*_fwd.tsv, data/proteomes/*.faa
Outputs: audit/results/a02_*.tsv, audit/work/a02/*
"""
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Align import substitution_matrices
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import (RES, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, manifest,
                        proteome_path, census, fwd_span, SEEDS)

W = WORK / "a02"
W.mkdir(parents=True, exist_ok=True)
GENES = ["POLE2", "POLD2", "POLA2", "PSF1", "POLE3", "POLD1"]
B62 = substitution_matrices.load("BLOSUM62")
MAN = manifest()
rng = random.Random(235)


def entropy(col):
    if not col:
        return np.nan
    _, c = np.unique(col, return_counts=True)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


def site_table(aln, ctrl, acari, min_ctrl=5):
    """Per human position: consensus of controls, identity (gaps = mismatch and ungapped), BLOSUM, gap, entropy."""
    h = aln["HUMAN"]
    rows, pos = [], 0
    for i, ha in enumerate(h):
        if ha == "-":
            continue
        pos += 1
        cc = [aln[k][i] for k in ctrl]
        ac = [aln[k][i] for k in acari]
        cng = [x for x in cc if x not in "-X"]
        ang = [x for x in ac if x not in "-X"]
        if len(cng) < min_ctrl:
            continue
        v, n = np.unique(cng, return_counts=True)
        cons = v[np.argmax(n)]
        self_sc = float(B62[cons, cons])

        def b62(col):
            return float(np.mean([-4.0 if x in "-X" else float(B62[cons, x]) for x in col])) / self_sc

        rows.append(dict(human_pos=pos, human_aa=ha, cons=cons,
                         ctrl_id=sum(x == cons for x in cc) / len(cc),
                         acari_id=sum(x == cons for x in ac) / len(ac),
                         ctrl_id_ungap=sum(x == cons for x in cng) / len(cng),
                         acari_id_ungap=(sum(x == cons for x in ang) / len(ang)) if ang else np.nan,
                         ctrl_b62=b62(cc), acari_b62=b62(ac),
                         ctrl_gap=1 - len(cng) / len(cc), acari_gap=1 - len(ang) / len(ac),
                         ctrl_ent=entropy(cng), acari_ent=entropy(ang),
                         n_acari_res=len(ang), n_ctrl_res=len(cng)))
    d = pd.DataFrame(rows)
    d["delta_id"] = d.acari_id - d.ctrl_id
    d["delta_id_ungap"] = d.acari_id_ungap - d.ctrl_id_ungap
    d["delta_ent"] = d.acari_ent - d.ctrl_ent
    return d


def rarefied_delta_h(aln, ctrl, acari, reps=200, min_res=4):
    """Delta H with controls subsampled to the acariform sample size; columns need >=min_res residues in both."""
    h = aln["HUMAN"]
    cols = [i for i, c in enumerate(h) if c != "-"]
    n = len(acari)
    out = []
    for _ in range(reps):
        sub = rng.sample(ctrl, n) if len(ctrl) > n else list(ctrl)
        vals = []
        for i in cols:
            a = [aln[k][i] for k in acari if aln[k][i] not in "-X"]
            c = [aln[k][i] for k in sub if aln[k][i] not in "-X"]
            if len(a) >= min_res and len(c) >= min_res:
                vals.append(entropy(a) - entropy(c))
        out.append(np.mean(vals))
    return float(np.mean(out)), float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def deletions(d, min_len=4, ctrl_min=0.80, acari_max=0.25):
    d = d.sort_values("human_pos")
    flag = ((1 - d.ctrl_gap) >= ctrl_min) & ((1 - d.acari_gap) <= acari_max)
    runs, cur = [], []
    for p, f in zip(d.human_pos, flag):
        if f and (not cur or p == cur[-1] + 1):
            cur.append(p)
        else:
            if len(cur) >= min_len:
                runs.append((cur[0], cur[-1]))
            cur = [p] if f else []
    if len(cur) >= min_len:
        runs.append((cur[0], cur[-1]))
    return runs


def summarize(tag, alns, ctrl_sets, acari_sets):
    rows = []
    sites = {}
    for g in GENES:
        d = site_table(alns[g], ctrl_sets[g], acari_sets[g])
        sites[g] = d
        dh, lo, hi = rarefied_delta_h(alns[g], ctrl_sets[g], acari_sets[g])
        rows.append(dict(variant=tag, gene=g, n_ctrl=len(ctrl_sets[g]), n_acari=len(acari_sets[g]),
                         n_sites=len(d), ctrl_id=d.ctrl_id.mean(), acari_id=d.acari_id.mean(),
                         delta_id=d.delta_id.mean(), delta_id_ungap=d.delta_id_ungap.mean(),
                         acari_gap=d.acari_gap.mean(), ctrl_gap=d.ctrl_gap.mean(),
                         delta_H_raw=d.delta_ent.mean(), delta_H_rarefied=dh, delta_H_rar_lo=lo, delta_H_rar_hi=hi,
                         n_deletions=len(deletions(d)) if g in ("POLE2", "PSF1", "POLE3", "POLD1", "POLD2") else np.nan))
    df = pd.DataFrame(rows)
    # site-wise MWU (descriptive; sites are not independent)
    for comp in ["POLD2", "POLA2", "PSF1"]:
        for col in ["delta_id", "delta_id_ungap", "delta_ent"]:
            a = sites["POLE2"][col].dropna()
            b = sites[comp][col].dropna()
            p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
            df.loc[(df.gene == comp), f"mwu_p_vs_POLE2_{col}"] = p
    return df, sites


def trimmed_alignment(g, keep):
    """Re-align orthologs trimmed to the span aligned to the human seed (+20 aa)."""
    c = census()
    h = None
    for k, v in read_fasta(SEEDS).items():
        if k.split("|")[0] == g:
            h = v
            break
    items = [("HUMAN", h)]
    sub = c[(c.gene == g) & c.present]
    for _, r in sub.iterrows():
        key = f"{r.group}|{r.short_id}"
        if key not in keep:
            continue
        seq = read_fasta(proteome_path(r.short_id))[r.hit_id]
        lo, hi, qlo, qhi = fwd_span(r.short_id, g, r.hit_id)
        if lo is not None:
            # keep the whole ortholog: extend by the unaligned part of the human seed (+20 aa slack);
            # this removes only fused partner genes beyond the ends of the human protein
            a = max(0, lo - 1 - (qlo - 1) - 20)
            b = min(len(seq), hi + (len(h) - qhi) + 20)
            seq = seq[a:b]
        items.append((key, seq))
    faa, aln = W / f"{g}_trim.faa", W / f"{g}_trim.aln"
    write_fasta(faa, items)
    run(f"{NICE} mafft --localpair --maxiterate 1000 --thread {THREADS} --quiet {faa} > {aln}")
    return read_fasta(aln)


# --------------------------- phylogenetic branch-length test ---------------------------------
SPECIES_TREE = ("(HUMAN,(Ttr_tri,((Csc_sco,(Sdu_dum,(Pte_tep,Abr_bru))),(Lru_rup,(Csc_pse,"
                "(((Isc_sca,Rsa_san),Otu_tur),(Goc_occ,(Vde_des,Vja_jac))),"
                "(Pju_jud,(Dti_tin,(Oni_nit,((Tpu_put,Btr_tro),(Ssc_sca,(Pov_ovi,(Dfa_far,Dpt_pte))))))))))));")


def prune_tree(tips):
    from io import StringIO
    t = Phylo.read(StringIO(SPECIES_TREE), "newick")
    for leaf in list(t.get_terminals()):
        if leaf.name not in tips:
            t.prune(leaf)
    s = StringIO()
    Phylo.write(t, s, "newick")
    return s.getvalue().strip().replace(":0.00000", "")


def clade_lengths(treefile, acari_tips):
    t = Phylo.read(treefile, "newick")
    t.root_with_outgroup("HUMAN")
    ca = t.common_ancestor([x for x in t.get_terminals() if x.name in acari_tips])
    crown = sum((c.branch_length or 0) for c in ca.find_clades() if c is not ca)
    stem = ca.branch_length or 0.0
    total = sum((c.branch_length or 0) for c in t.find_clades())
    human = next(x for x in t.get_terminals() if x.name == "HUMAN").branch_length or 0.0
    ctrl = total - crown - stem - human
    return crown, stem, ctrl


def phylo_test(alns, species, acari_tips, n_boot=100, tag="matched"):
    """Fixed-topology LG+G4 branch lengths per gene; site bootstrap for CIs of (acari crown+stem)/control."""
    tips = ["HUMAN"] + species
    tree = prune_tree(set(tips))
    tf = W / f"species_{tag}.nwk"
    tf.write_text(tree + "\n")
    res = []
    for g in ["POLE2", "POLD2", "POLA2", "PSF1"]:
        a = {("HUMAN" if k == "HUMAN" else k.split("|")[1]): v for k, v in alns[g].items()}
        a = {k: v for k, v in a.items() if k in tips}
        names = list(a)
        L = len(next(iter(a.values())))
        reps = [list(range(L))] + [[rng.randrange(L) for _ in range(L)] for _ in range(n_boot)]
        jobs = []
        for bi, cols in enumerate(reps):
            fa = W / f"bl_{tag}_{g}_{bi}.faa"
            write_fasta(fa, [(n, "".join(a[n][c] for c in cols)) for n in names])
            jobs.append(f"{NICE} iqtree3 -s {fa} -te {tf} -m LG+G4 -T 1 --prefix {W}/bl_{tag}_{g}_{bi} -redo -quiet")
        (W / f"jobs_{tag}_{g}.sh").write_text("\n".join(jobs) + "\n")
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=THREADS) as ex:
            list(ex.map(lambda c: subprocess.run(c, shell=True, check=True), jobs))
        vals = []
        for bi in range(len(reps)):
            cr, st, ct = clade_lengths(W / f"bl_{tag}_{g}_{bi}.treefile", set(acari_tips))
            vals.append(((cr + st) / ct, cr / ct, st))
            for ext in (".faa", ".log", ".iqtree", ".ckp.gz", ".model.gz", ".bionj", ".mldist"):
                p = W / f"bl_{tag}_{g}_{bi}{ext}"
                if bi > 0 and p.exists():
                    p.unlink()
        v = np.array(vals)
        res.append(dict(variant=tag, gene=g, ratio_acari_total_over_ctrl=v[0, 0],
                        ci_lo=np.percentile(v[1:, 0], 2.5), ci_hi=np.percentile(v[1:, 0], 97.5),
                        ratio_acari_crown_over_ctrl=v[0, 1], stem_length=v[0, 2], boot=v[1:, 0].tolist()))
    df = pd.DataFrame(res)
    # paired bootstrap comparison: P(POLE2 ratio <= comparator ratio) over the same number of replicates
    p2 = np.array(df.loc[df.gene == "POLE2", "boot"].iloc[0])
    for g in ["POLD2", "POLA2", "PSF1"]:
        b = np.array(df.loc[df.gene == g, "boot"].iloc[0])
        df.loc[df.gene == g, "rate_ratio_POLE2_over_gene"] = df.loc[df.gene == "POLE2", "ratio_acari_total_over_ctrl"].iloc[0] / df.loc[df.gene == g, "ratio_acari_total_over_ctrl"].iloc[0]
        r = p2 / b
        df.loc[df.gene == g, "rate_ratio_ci_lo"] = np.percentile(r, 2.5)
        df.loc[df.gene == g, "rate_ratio_ci_hi"] = np.percentile(r, 97.5)
        df.loc[df.gene == g, "boot_frac_ratio_le_1"] = float((r <= 1).mean())
    return df.drop(columns=["boot"])


def main():
    orig = {g: read_fasta(RES / "pole2_structure" / f"{g}_orthologs.linsi.aln.faa") for g in GENES}
    ac_all = {g: [k for k in orig[g] if k.startswith("Acariformes|")] for g in GENES}
    ct_all = {g: [k for k in orig[g] if k.startswith("Control_Chelicerate|")] for g in GENES}
    m_ac = sorted(set.intersection(*[set(v) for v in ac_all.values()]))
    m_ct = sorted(set.intersection(*[set(v) for v in ct_all.values()]))
    print("Matched set:", len(m_ac), "Acariformes", m_ac, "|", len(m_ct), "controls")

    # coverage of each acariform POLE2 over human columns
    h = orig["POLE2"]["HUMAN"]
    hcols = [i for i, c in enumerate(h) if c != "-"]
    cov = {k: sum(orig["POLE2"][k][i] != "-" for i in hcols) / len(hcols) for k in ac_all["POLE2"]}
    pd.Series(cov, name="POLE2_human_column_coverage").to_csv(OUT / "a02_pole2_acari_coverage.tsv", sep="\t")
    print("POLE2 coverage:", {k.split('|')[1]: round(v, 2) for k, v in cov.items()})

    all_rows = []
    # V0: original alignments, all species (what scripts/06 printed)
    d0, s0 = summarize("V0_original_all_species", orig, ct_all, ac_all)
    all_rows.append(d0)
    # V1: original alignments, matched 7 vs 11 (what the manuscript reports)
    d1, s1 = summarize("V1_original_matched", orig, {g: m_ct for g in GENES}, {g: m_ac for g in GENES})
    all_rows.append(d1)
    # V2: matched, drop acariform sequences covering <70% of human POLE2 (Dinothrombium fusion fragment)
    m_ac2 = [k for k in m_ac if cov.get(k, 1) >= 0.70]
    d2, s2 = summarize("V2_matched_no_fragments", orig, {g: m_ct for g in GENES}, {g: m_ac2 for g in GENES})
    all_rows.append(d2)
    # V3: re-aligned trimmed sequences (fused partners removed), matched set without fragments
    keep = set(m_ac2) | set(m_ct)
    trim = {g: trimmed_alignment(g, keep) for g in GENES}
    d3, s3 = summarize("V3_trimmed_realigned_no_fragments", trim, {g: m_ct for g in GENES}, {g: m_ac2 for g in GENES})
    all_rows.append(d3)
    df = pd.concat(all_rows)
    df.to_csv(OUT / "a02_pole2_vs_paralogs_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(df[["variant", "gene", "n_acari", "ctrl_id", "acari_id", "delta_id", "delta_id_ungap",
              "acari_gap", "delta_H_raw", "delta_H_rarefied", "delta_H_rar_lo", "delta_H_rar_hi"]].round(3).to_string(index=False))
    print(df[["variant", "gene"] + [c for c in df.columns if c.startswith("mwu")]].to_string(index=False))

    # 7PFO interfaces and deletions for each variant
    contacts = pd.read_csv(RES / "pole2_structure" / "7pfo_pole2_contacts.tsv", sep="\t")
    irows, drows = [], []
    for tag, s in (("V1_original_matched", s1), ("V2_matched_no_fragments", s2), ("V3_trimmed_realigned_no_fragments", s3),
                   ("V0_original_all_species", s0)):
        d = s["POLE2"].merge(contacts[["human_pos", "region", "dist_POLE1", "dist_GINS", "dist_CMG"]], on="human_pos", how="left")
        d["region"] = d.region.fillna("unresolved")
        for reg, g in d.groupby("region"):
            irows.append(dict(variant=tag, region=reg, n=len(g), acari_b62=g.acari_b62.mean(), ctrl_b62=g.ctrl_b62.mean(),
                              delta_id=g.delta_id.mean(), delta_id_ungap=g.delta_id_ungap.mean(), acari_gap=g.acari_gap.mean()))
        for lo, hi in deletions(d):
            seg = d[(d.human_pos >= lo) & (d.human_pos <= hi)]
            drows.append(dict(variant=tag, start=lo, end=hi, length=hi - lo + 1,
                              min_dist_POLE1=seg.dist_POLE1.min(), min_dist_CMG=seg.dist_CMG.min(),
                              contact_le_4A=bool(((seg.dist_POLE1 <= 4.0) | (seg.dist_CMG <= 4.0)).any())))
        for g in ["PSF1", "POLE3", "POLD1", "POLD2", "POLA2"]:
            drows.append(dict(variant=tag, start=np.nan, end=np.nan, length=np.nan, gene_control=g,
                              n_control_deletions=len(deletions(s[g]))))
    # permutation: are deletions enriched for direct (<=4 A) contacts? place deletions of the observed
    # lengths uniformly along the resolved chain and count how many touch a contact residue
    cflag = contacts.set_index("human_pos")
    cflag = ((cflag.dist_POLE1 <= 4.0) | (cflag.dist_CMG <= 4.0)).reindex(range(1, 528), fill_value=False).values
    prng = np.random.default_rng(235)
    perm_rows = []
    for tag, s in (("V1_original_matched", s1), ("V2_matched_no_fragments", s2)):
        dels = deletions(s["POLE2"])
        lens = [b - a + 1 for a, b in dels]
        obs = sum(cflag[a - 1:b].any() for a, b in dels)
        sims = []
        for _ in range(20000):
            k = 0
            for L in lens:
                st = prng.integers(0, 527 - L + 1)
                k += bool(cflag[st:st + L].any())
            sims.append(k)
        sims = np.array(sims)
        perm_rows.append(dict(variant=tag, n_deletions=len(dels), observed_touching_contact=int(obs),
                              expected=float(sims.mean()), perm_p_ge_observed=float((sims >= obs).mean()),
                              frac_residues_in_contact=float(cflag.mean())))
    pd.DataFrame(perm_rows).to_csv(OUT / "a02_pole2_deletion_contact_permutation.tsv", sep="\t", index=False)
    print(pd.DataFrame(perm_rows).to_string(index=False))

    pd.DataFrame(irows).to_csv(OUT / "a02_pole2_7pfo_interfaces.tsv", sep="\t", index=False)
    pd.DataFrame(drows).to_csv(OUT / "a02_pole2_deletions.tsv", sep="\t", index=False)
    print(pd.DataFrame(irows).round(3).to_string(index=False))
    print(pd.DataFrame(drows).to_string(index=False))

    # phylogenetic branch-length test (replaces site-wise MWU)
    sp = [k.split("|")[1] for k in m_ct + m_ac2]
    acari_tips = [k.split("|")[1] for k in m_ac2]
    ph = phylo_test(trim, sp, acari_tips, n_boot=100, tag="matched_trim")
    ph.to_csv(OUT / "a02_pole2_branch_length_test.tsv", sep="\t", index=False)
    print(ph.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
