#!/usr/bin/env python3
"""
Audit step 8: figures and supplementary tables for the revised manuscript, generated ONLY from
computed results (original results/ + audit/results/). No numbers are typed in by hand.
Outputs: audit/figures/fig1_presence_profile.{pdf,png}, fig2_pole2.{pdf,png}, fig3_rawreads_ctf8.{pdf,png}
         audit/results/TableS1_presence_calls.tsv, audit/results/manuscript_numbers.tsv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import ROOT, RES, OUT, AUD, WORK, manifest, census

FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6, "pdf.fonttype": 42})

GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8",
         "POLE2", "POLE3", "CHRAC15", "POLD1", "POLA1", "MCM2", "PSF1"]
GLAB = ["POLE1 N", "POLE1 C", "POLE1 CysB", "POLE4", "CTF18", "DCC1", "CTF8",
        "POLE2", "POLE3", "CHRAC15", "POLD1", "POLA1", "MCM2", "PSF1"]
# states: 0 absent (scored), 1 present, 2 partial/fragment, 3 uninformative (dataset fails completeness gate),
#         4 low-depth DNA contig only (<0.2x the POLD1/POLA1 contig depth of the same run; likely contaminant),
#         5 not scored (small histone fold in a genome-only assembly; genome tblastn is not sensitive enough),
#         6 present, found only in the genome (locus not in the annotated proteome),
#         7 control gene detected (>= 40 bits) but below the completeness-gate threshold (Logan)
STATE_COL = ["#f2f2f2", "#1f4e79", "#e69f00", "#ffffff", "#9ecae1", "#ffffff", "#1f4e79", "#b3b3b3"]
LOW_DEPTH = 0.2
GATE = {"POLD1": 100, "POLA1": 100, "MCM2": 100, "PSF1": 60}
SMALL_HF = ("POLE3", "POLE4", "CHRAC15")
NUMS = []
SCORES = []


def num(key, value, note=""):
    NUMS.append(dict(key=key, value=value, note=note))


def genome_calls():
    """Best passing a13 locus per (genome, gene), excluding the foreign D. farinae scaffolds (a12)."""
    loci = pd.read_csv(OUT / "a13_genome_loci.tsv", sep="\t")
    seqs = pd.read_csv(OUT / "a12_dfa_sequences.tsv", sep="\t")
    foreign = set(seqs[seqs.cls == "unplaced"].sequence)
    ok = loci[loci.passes & ~loci.scaffold.isin(foreign)]
    best = ok.sort_values("tblastn_bits", ascending=False).drop_duplicates(["genome", "assigned_gene"])
    return {(r.genome, r.assigned_gene): r for r in best.itertuples()}


def presence_matrix():
    man = manifest()
    cen = census()
    gen = genome_calls()
    logan = pd.read_csv(OUT / "a04_logan_decontaminated_gated.tsv", sep="\t")
    surv = pd.read_csv(OUT / "a04_logan_acari_lostgene_hits_after_filter.tsv", sep="\t")
    rows = []
    seen = set()
    # annotated proteomes (census RBH + profile assignment); loci found only in the genome (a13) are state 6
    for sid in man.index:
        if sid in seen or not man.loc[sid, "want_prot"]:
            continue
        seen.add(sid)
        grp = man.loc[sid, "group"]
        grp = "Control_Chelicerate" if grp == "Control_Chelicerate" else "Acariformes"
        r = dict(row=f"{man.loc[sid,'species']}", short_id=sid, clade=man.loc[sid, "suborder"], group=grp, source="proteome",
                 pipeline="proteome: reciprocal best hits + profile assignment (scripts/04, a01); genome rescue: a13")
        for g in GENES:
            c = cen[(cen.short_id == sid) & (cen.gene == g)]
            pres = bool(c.present.any())
            bits = float(c.bitscore.max()) if len(c) else 0.0
            if sid == "Dfa_far" and g == "POLE1_Ncat":
                pres = False                      # foreign scaffold NW_027461524.1 (a04 part D, a11, a12)
            st = 1 if pres else 0
            src = "proteome"
            if st == 0 and grp == "Acariformes" and (sid, g) in gen:
                gr = gen[(sid, g)]
                st = 6 if (g != "POLE2" or gr.aln_len >= 150) else 2
                bits, src = float(gr.tblastn_bits), f"genome a13 {gr.scaffold}:{gr.start}-{gr.end}"
            r[g] = st
            SCORES.append(dict(dataset=sid, source_type="proteome", gene=g, state=st, bits=bits, evidence=src))
        rows.append(r)
    # genome-only acariform assemblies: unified genome scan (a13)
    for sid in man.index:
        if sid in seen or man.loc[sid, "want_prot"] or man.loc[sid, "group"] != "Acariformes_Basal":
            continue
        seen.add(sid)
        r = dict(row=f"{man.loc[sid,'species']}", short_id=sid, clade=man.loc[sid, "suborder"], group="Acariformes",
                 source="genome", pipeline="genome: tblastn + re-assignment with paralog decoys (a13)")
        for g in GENES:
            if (sid, g) in gen:
                gr = gen[(sid, g)]
                st = 1 if (g != "POLE2" or gr.aln_len >= 150) else 2
                bits, src = float(gr.tblastn_bits), f"a13 {gr.scaffold}:{gr.start}-{gr.end}"
            else:
                st = 5 if g in SMALL_HF else 0
                bits, src = 0.0, "a13 none"
            r[g] = st
            SCORES.append(dict(dataset=sid, source_type="genome", gene=g, state=st, bits=bits, evidence=src))
        rows.append(r)
    # Logan runs (decontaminated, completeness-gated)
    for _, l in logan.iterrows():
        if str(l.label).startswith("Btr_"):
            continue
        sp = str(l.species).replace("sp. n. 1 LRB-2020", "sp.")
        r = dict(row=f"{sp} ({l.modality}, Logan)", run=l.run, short_id=l.label, clade=l.clade, source="logan",
                 group="Acariformes" if str(l.clade).startswith("Acariformes") else "Control_Chelicerate",
                 pipeline="Logan contigs: DIAMOND, human/DERPC filters, completeness gate, depth rule (scripts/09, a04)")
        for g in GENES:
            v = l[g]
            if g in GATE:
                r[g] = 1 if v >= GATE[g] else (7 if v >= 40 else 0)
            else:
                call = l.get(f"{g}_call", None)
                r[g] = {"present": 1, "absent": 0, "uninformative": 3}.get(call, 1 if v >= 40 else (0 if l.informative_for_absence else 3))
                if r[g] == 1 and l.modality in ("WGS", "HiC"):
                    sv = surv[(surv.label == l.label) & (surv.gene == g)]
                    if len(sv) and (sv.depth_ratio_vs_POLD1_POLA1 < LOW_DEPTH).all():
                        r[g] = 4
            SCORES.append(dict(dataset=l.label, source_type="logan", gene=g, state=r[g], bits=float(v), evidence=f"Logan {l.run}"))
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "TableS1_presence_calls.tsv", sep="\t", index=False)
    pd.DataFrame(SCORES).to_csv(OUT / "TableS1b_presence_scores_long.tsv", sep="\t", index=False)
    return df


def fig1(df):
    grp_order = [("Control_Chelicerate", "proteome"), ("Control_Chelicerate", "logan"),
                 ("Acariformes", "logan"), ("Acariformes", "genome"), ("Acariformes", "proteome")]
    blocks = [df[(df.group == g) & (df.source == s)] for g, s in grp_order]
    d = pd.concat(blocks)
    M = d[GENES].values.astype(int)
    fig, ax = plt.subplots(figsize=(7.4, 0.155 * len(d) + 1.4))
    ax.imshow(M, cmap=ListedColormap(STATE_COL), vmin=-0.5, vmax=7.5, aspect="auto", interpolation="none")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if M[i, j] == 3:
                ax.text(j, i, "n.i.", ha="center", va="center", fontsize=4.5, color="#555555")
            elif M[i, j] == 5:
                ax.text(j, i, "n.s.", ha="center", va="center", fontsize=4.5, color="#555555")
            elif M[i, j] == 6:
                ax.text(j, i, "g", ha="center", va="center", fontsize=5, color="white", fontweight="bold")
    ax.set_xticks(range(len(GENES)))
    ax.set_xticklabels(GLAB, rotation=50, ha="right", fontsize=6.5)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([f"{r.row}" for r in d.itertuples()], fontsize=5.2)
    ax.set_xticks(np.arange(-0.5, len(GENES), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(d), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.6)
    ax.tick_params(which="minor", length=0)
    y = -0.5
    names = ["Non-acariform chelicerates:\nannotated proteomes", "Non-acariform chelicerates:\nLogan assemblies",
             "Acariformes:\nLogan assemblies", "Acariformes:\ngenome-only (a13)", "Acariformes:\nannotated proteomes"]
    for b, nm in zip(blocks, names):
        ax.text(len(GENES) - 0.3, y + len(b) / 2, nm, fontsize=6, va="center", ha="left", rotation=0)
        y += len(b)
        ax.axhline(y, color="black", lw=0.8)
    ax.axvline(6.5, color="black", lw=0.8)
    ax.axvline(9.5, color="black", lw=0.8)
    leg = [Patch(color=STATE_COL[1], label="present (g = locus found only in the genome)"),
           Patch(color=STATE_COL[2], label="partial fragment only"),
           Patch(color=STATE_COL[4], label="low-depth DNA contig only (<0.2× control-gene depth)"),
           Patch(color=STATE_COL[7], label="control gene detected below the gate threshold"),
           Patch(facecolor=STATE_COL[0], edgecolor="#bbbbbb", label="not detected (absence scored)"),
           Patch(facecolor="white", edgecolor="#bbbbbb", label="n.i. = fails completeness gate; n.s. = not scored")]
    ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.45, -0.07), ncol=2, fontsize=6, frameon=False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig1_presence_profile.{ext}", dpi=300)
    plt.close(fig)


def fig2():
    bl = pd.read_csv(OUT / "a02_pole2_branch_length_test.tsv", sep="\t")
    sm = pd.read_csv(OUT / "a02_pole2_vs_paralogs_summary.tsv", sep="\t")
    st = pd.read_csv(OUT / "a02_pole2_deletions.tsv", sep="\t")
    contacts = pd.read_csv(RES / "pole2_structure" / "7pfo_pole2_contacts.tsv", sep="\t")
    V = "V2_matched_no_fragments"
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.45, wspace=0.42)
    a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    # A: branch-length ratio
    order = ["POLE2", "POLD2", "POLA2", "PSF1"]
    x = np.arange(len(order))
    rob = pd.read_csv(OUT / "a15_pole2_topology_robustness.tsv", sep="\t")
    t0 = rob[rob.variant == "T0_paper"].set_index("gene")
    vals = [t0.loc[g, "total_ratio"] for g in order]
    lo = [t0.loc[g, "total_lo"] for g in order]
    hi = [t0.loc[g, "total_hi"] for g in order]
    cols = ["#c0392b" if g == "POLE2" else "#4a6fa5" for g in order]
    a.bar(x, vals, color=cols, edgecolor="black", lw=0.5)
    a.errorbar(x, vals, yerr=[np.array(vals) - lo, np.array(hi) - vals], fmt="none", ecolor="black", lw=0.8, capsize=2)
    for k, (var, mk) in enumerate([("T1_acari_monophyletic", "o"), ("T2_parasitiformes_with_pseudoscorpions", "s")] +
                                  [(v, "^") for v in rob.variant.unique() if v.startswith("T0_minus")]):
        sub_ = rob[rob.variant == var].set_index("gene")
        a.scatter(x + 0.28, [sub_.loc[g, "total_ratio"] for g in order], marker=mk, s=9, color="white", edgecolor="black",
                  lw=0.5, zorder=3, label={"o": "alt. topology T1", "s": "alt. topology T2", "^": "long branch removed"}[mk] if k < 3 else None)
    a.legend(fontsize=5.5, frameon=False, loc="upper right")
    a.set_xticks(x)
    a.set_xticklabels(order)
    a.set_ylabel("Acariform / control tree length\n(fixed topology, LG+G4)")
    a.set_title("A  Branch-length ratio (95% site-bootstrap CI)", loc="left", fontsize=8, fontweight="bold")
    # B: rarefied delta H
    sub = sm[sm.variant == V].set_index("gene")
    order2 = ["POLE2", "POLE3", "POLD2", "POLA2", "PSF1", "POLD1"]
    v2 = [sub.loc[g, "delta_H_rarefied"] for g in order2]
    l2 = [sub.loc[g, "delta_H_rar_lo"] for g in order2]
    h2 = [sub.loc[g, "delta_H_rar_hi"] for g in order2]
    x2 = np.arange(len(order2))
    b.axhline(0, color="black", lw=0.6)
    b.bar(x2, v2, color=["#c0392b", "#e67e22", "#4a6fa5", "#4a6fa5", "#7f8c8d", "#7f8c8d"], edgecolor="black", lw=0.5)
    b.errorbar(x2, v2, yerr=[np.array(v2) - l2, np.array(h2) - v2], fmt="none", ecolor="black", lw=0.8, capsize=2)
    b.set_xticks(x2)
    b.set_xticklabels(order2, rotation=30)
    b.set_ylabel("ΔH, acariform − control (bits)\ncontrols rarefied")
    b.set_title("B  Within-clade entropy shift", loc="left", fontsize=8, fontweight="bold")
    # C: site profile
    import importlib.util
    spec = importlib.util.spec_from_file_location("a02", Path(__file__).resolve().parent / "a02_pole2_recompute.py")
    a02 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(a02)
    from a00_common import read_fasta
    orig = {g: read_fasta(RES / "pole2_structure" / f"{g}_orthologs.linsi.aln.faa") for g in a02.GENES}
    cov = pd.read_csv(OUT / "a02_pole2_acari_coverage.tsv", sep="\t", index_col=0).iloc[:, 0]
    # the same matched species set as variant V2 in a02 (species present in every paralog alignment)
    m_ac = set.intersection(*[{k for k in orig[g] if k.startswith("Acariformes|")} for g in a02.GENES])
    m_ct = set.intersection(*[{k for k in orig[g] if k.startswith("Control_Chelicerate|")} for g in a02.GENES])
    ac = sorted(k for k in m_ac if cov.get(k, 1) >= 0.7)
    ct = sorted(m_ct)
    s = a02.site_table(orig["POLE2"], ct, ac).sort_values("human_pos")
    win = 15
    c.plot(s.human_pos, s.ctrl_b62.rolling(win, center=True, min_periods=5).mean(), color="#1f4e79", lw=1.2,
           label=f"non-acariform chelicerates (matched set, n={len(ct)})")
    c.plot(s.human_pos, s.acari_b62.rolling(win, center=True, min_periods=5).mean(), color="#c0392b", lw=1.2,
           label=f"Acariformes (matched set, fragments excluded, n={len(ac)})")
    c.axhline(0, color="#888888", lw=0.5, ls="--")
    p1 = contacts[contacts.region.isin(["POLE1_interface", "Both_interface"])].human_pos
    cg = contacts[contacts.region.isin(["CMG_GINS_interface", "Both_interface"])].human_pos
    c.scatter(p1, np.full(len(p1), -0.72), marker="|", s=30, color="#8e44ad", lw=0.9, label="7PFO contact: POLE1 (≤5 Å)")
    c.scatter(cg, np.full(len(cg), -0.82), marker="|", s=30, color="#16a085", lw=0.9, label="7PFO contact: CMG/GINS (≤5 Å)")
    dl = st[(st.variant == V) & st.start.notna()]
    for _, r in dl.iterrows():
        c.axvspan(r.start, r.end, color="#c0392b", alpha=0.18, lw=0)
    c.set_xlim(1, 527)
    c.set_ylim(-0.9, 1.05)
    c.set_xlabel("Human POLE2 residue (PDB 7PFO chain A)")
    c.set_ylabel("Normalized BLOSUM62 to\ncontrol consensus (15-aa mean)")
    c.set_title("C  Site conservation; shaded = acariform-specific deletions (computed)", loc="left", fontsize=8, fontweight="bold")
    c.legend(fontsize=6, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig2_pole2.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig3():
    sc = pd.read_csv(OUT / "a14_rawread_scenarios.tsv", sep="\t")
    order = ["as conserved as in Varroa", "POLD2-like detection", "PSF1-like detection", "POLE2-like detection", "POLE3-like detection"]
    sc = sc.set_index("scenario").loc[order].reset_index()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1]))
    labels = ["conserved\n(Varroa rate)", "POLD2-like", "PSF1-like", "POLE2-like", "POLE3-like"]
    exp = sc.expected_Cterm.values
    lo, hi = sc.expected_lo.values, sc.expected_hi.values
    x = np.arange(len(labels))
    a.bar(x, exp, color="#4a6fa5", edgecolor="black", lw=0.5)
    a.errorbar(x[1:], exp[1:], yerr=[exp[1:] - lo[1:], hi[1:] - exp[1:]], fmt="none", ecolor="black", lw=0.6, capsize=2)
    a.set_yscale("log")
    for i, (e, p0, h) in enumerate(zip(exp, sc.poisson_p0, hi)):
        a.text(i, max(e, h) * 1.2, f"P(0)={p0:.1e}" if p0 < 1e-3 else f"P(0)={p0:.3f}", ha="center", fontsize=5.8)
    a.set_ylim(0.3, max(exp) * 5)
    a.set_xticks(x)
    a.set_xticklabels(labels, fontsize=6.5)
    a.set_ylabel("Expected POLE1 C-terminal reads\nin 4 acariform WGS runs (observed: 0)")
    a.set_title("A  Raw-read sensitivity scenarios", loc="left", fontsize=8, fontweight="bold")
    m = pd.read_csv(OUT / "a04_ctf8_derpc_tick_mapping.tsv", sep="\t")
    h = pd.read_csv(OUT / "a04_ctf8_contigs_mapping.tsv", sep="\t")
    L = 348
    b.add_patch(plt.Rectangle((1, 0.8), L, 0.4, color="#dddddd"))
    for _, rr in m[m.s.str.startswith("Isc")].iterrows():
        col = "#16a085" if "CHTF8" in rr.q else "#8e44ad"
        b.add_patch(plt.Rectangle((rr.ss, 0.8), rr.se - rr.ss, 0.4, color=col, alpha=0.8))
        is_ctf8 = "CHTF8" in rr.q
        b.text((rr.ss + rr.se) / 2, 1.42 if is_ctf8 else 1.27, "CTF8\n(human CHTF8)" if is_ctf8 else "DERPC\n(C. elegans YMH6)",
               ha="center", va="bottom", fontsize=5.8)
    yy = 0.45
    for _, rr in h[h.s.str.startswith("Isc")].iterrows():
        b.plot([rr.ss, rr.se], [yy, yy], color="#c0392b", lw=3)
        b.text(rr.se + 5, yy, rr.q.split("|")[0].replace("_CTF8_hit", "").replace("_", " ") + " (Logan contig)", fontsize=6, va="center")
        yy -= 0.25
    b.set_xlim(0, 470)
    b.set_ylim(-0.2, 1.85)
    b.set_yticks([])
    b.set_xlabel("Ixodes XP_029848686.2 residue")
    b.set_title("B  Tick 'CTF8' RefSeq = DERPC–CTF8 fusion", loc="left", fontsize=8, fontweight="bold")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig3_rawreads_ctf8.{ext}", dpi=300)
    plt.close(fig)


def numbers():
    bl = pd.read_csv(OUT / "a02_pole2_branch_length_test.tsv", sep="\t")
    for _, r in bl.iterrows():
        num(f"superseded_by_a15_branch_ratio_{r.gene}", f"{r.ratio_acari_total_over_ctrl:.2f} [{r.ci_lo:.2f}-{r.ci_hi:.2f}]")
        if r.gene != "POLE2":
            num(f"superseded_by_a15_rate_ratio_POLE2_vs_{r.gene}", f"{r.rate_ratio_POLE2_over_gene:.2f} [{r.rate_ratio_ci_lo:.2f}-{r.rate_ratio_ci_hi:.2f}]")
    sm = pd.read_csv(OUT / "a02_pole2_vs_paralogs_summary.tsv", sep="\t")
    for _, r in sm.iterrows():
        num(f"{r.variant}_{r.gene}_delta_id", round(r.delta_id, 3))
        num(f"{r.variant}_{r.gene}_delta_id_ungap", round(r.delta_id_ungap, 3))
        num(f"{r.variant}_{r.gene}_acari_gap", round(r.acari_gap, 3))
        num(f"{r.variant}_{r.gene}_dH_raw", round(r.delta_H_raw, 3))
        num(f"{r.variant}_{r.gene}_dH_rarefied", f"{r.delta_H_rarefied:.3f} [{r.delta_H_rar_lo:.3f},{r.delta_H_rar_hi:.3f}]")
    pm = pd.read_csv(OUT / "a02_pole2_deletion_contact_permutation.tsv", sep="\t")
    for _, r in pm.iterrows():
        num(f"{r.variant}_deletions_contact", f"{r.observed_touching_contact}/{r.n_deletions} (exp {r.expected:.2f}, p={r.perm_p_ge_observed:.3f})")
    cal = pd.read_csv(OUT / "a03_rawread_calibrated_tests.tsv", sep="\t")
    for _, r in cal.iterrows():
        for k in ("expected_if_conserved", "fisher_p", "expected_at_POLE2_eff", "p0_at_POLE2_eff", "expected_at_POLE3_eff", "p0_at_POLE3_eff",
                  "expected_at_PSF1_eff", "p0_at_PSF1_eff"):
            num(f"raw_{r.varroa_version}_{r.target}_{k}", f"{r[k]:.3g}")
    for _, r in bl.iterrows():
        num(f"superseded_by_a15_branch_crown_ratio_{r.gene}", f"{r.ratio_acari_crown_over_ctrl:.2f}")
        num(f"superseded_by_a15_branch_stem_length_{r.gene}", f"{r.stem_length:.2f}")
    loo = pd.read_csv(OUT / "a07_sixframe_leave_one_out.tsv", sep="\t")
    for _, r in loo.iterrows():
        num(f"loo_{r.genome}_{r.query_set}_{r.gene}", f"{r.rbh_bitscore:.0f} (self-included {r.original_self_included:.0f})")
    syn = pd.read_csv(OUT / "a05_synteny_random_null.tsv", sep="\t")
    num("synteny_null_rbh_bracketed_range", f"{syn.rbh_bracketed.min()*100:.1f}-{syn.rbh_bracketed.max()*100:.1f}% (mean {syn.rbh_bracketed.mean()*100:.1f}%)")
    num("synteny_null_focal_inside_mean", f"{syn.rbh_bracketed_focal_inside.mean()*100:.2f}%")
    foc = pd.read_csv(OUT / "a05_synteny_focal_genes.tsv", sep="\t")
    lost = foc.gene.isin(["DCC1", "POLE4", "CTF18", "CTF8", "POLE1"])
    num("synteny_lost_genes_bracketed", f"{int(foc[lost].rbh_bracketed.sum())}/{int(lost.sum())}")
    num("synteny_retained_genes_bracketed", f"{int(foc[~lost].rbh_bracketed.sum())}/{int((~lost).sum())}")
    num("synteny_retained_genes_inside_bracket", f"{int(foc[~lost].rbh_focal_inside_bracket.sum())}/{int((~lost).sum())}")
    for _, r in foc[foc.rbh_bracketed].iterrows():
        num(f"synteny_bracket_{r.gene}_{r.source}_{r.target}", f"gap {int(r.rbh_bracket_gene_gap)} genes")
    # histone-fold trees (a01b): support for each family clade (MRCA of the family's labelled sequences,
    # midpoint root) and whether any spider-mite sequence falls inside it
    from Bio import Phylo
    tetra = ("Tur_urt", "Pcr_cit", "Tev_eva", "Bob_obo")
    for name, fams in (("POLE3_vs_NFYB_DR1", ["POLE3", "NFYB", "DR1"]),
                       ("POLE4_CHRAC15_vs_NFYC_DRAP1", ["POLE4", "CHRAC15", "NFYC", "DRAP1"])):
        t = Phylo.read(AUD / "work" / "a01" / f"tree_{name}.treefile", "newick")
        t.root_at_midpoint()
        for fam in fams:
            tips = [x for x in t.get_terminals() if x.name.startswith(fam + "__") and x.name.split("__")[1] not in tetra]
            m = t.common_ancestor(tips)
            inside = [x.name for x in m.get_terminals() if x.name.split("__")[1] in tetra]
            num(f"tree_{name}_{fam}_clade", f"{len(m.get_terminals())} seqs, UFBoot {m.confidence:.0f}, spider-mite seqs inside: {len(inside)}")
            alltips = [x for x in t.get_terminals() if x.name.startswith(fam + "__")]
            m2 = t.common_ancestor(alltips)
            other = sorted({x.name.split("__")[0] for x in m2.get_terminals()} - {fam})
            num(f"tree_{name}_{fam}_clade_incl_spider_mite", f"{len(m2.get_terminals())} seqs, UFBoot {m2.confidence:.0f}, other labels inside: {','.join(other) or 'none'}")
    calls = pd.read_csv(OUT / "a13_genome_calls.tsv", sep="\t")
    for r in calls[calls.present].itertuples():
        num(f"genome_a13_{r.gene}_{r.genome}", f"{r.best_bits:.1f} bits, {r.best_locus}")
    for r in calls[calls.strongest_rejected_bits > 0].itertuples():
        if r.gene in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8"):
            num(f"genome_a13_rejected_{r.gene}_{r.genome}", f"{r.strongest_rejected_bits:.1f} bits -> {r.strongest_rejected_assigned_to}")
    extra = {
        "a11_dpt2017_loci.tsv": lambda d: [(f"dpt2017_{x.assigned_to}_{x.locus}", f"{x.tblastn_bits:.0f} bits; {x.identity_to_Dfa_XP_075591225}")
                                           for x in d[d.assigned_to.isin(["POLE1", "CTF18", "RFC1", "RFC2", "CTF8"])].itertuples()],
        "a11_dpt2017_scaffolds.tsv": lambda d: [(f"dpt2017_scaffold_{x.scaffold}", f"{x.length} bp, GC {x.gc}, in current Dpt {x.frac_in_current_Dpt}, in Dfa {x.frac_in_Dfa} at {x.pident_Dfa}%")
                                                for x in d.itertuples()],
        "a12_dfa_sequences.tsv": lambda d: [(f"dfa_seq_{x.sequence}", f"{x.length} bp, GC {x.gc}, in Dpt2017 {x.frac_in_Dpt2017} at {x.pident_Dpt2017}%, in Dpt current {x.frac_in_Dpt_current}")
                                            for x in d.itertuples()],
        "a12_dfa_matched_window_null.tsv": lambda d: [("dfa_window_null", f"obs {d.observed_median_pid[0]}; windows {d.n_windows[0]}; min {d.window_median_pid_min[0]}; p01 {d.window_median_pid_p01[0]:.1f}; frac<=obs {d.frac_windows_median_le_observed[0]}")],
        "a14_rawread_scenarios.tsv": lambda d: [(f"raw_scenario_{x.scenario}", f"E={x.expected_Cterm:.2f} [{x.expected_lo:.2f}-{x.expected_hi:.2f}], P0={x.poisson_p0:.4f}, cond={x.conditional_p_all_12_in_Varroa:.4f}, calib {x.observed}/{x.expected}")
                                                for x in d.itertuples()],
        "a15_pole2_topology_robustness.tsv": lambda d: [(f"pole2_{x.variant}_{x.gene}", f"total {x.total_ratio:.2f} [{x.total_lo:.2f}-{x.total_hi:.2f}], crown {x.crown_ratio:.2f}, stem {x.stem:.2f}"
                                                         + (f", POLE2/gene total {x.POLE2_over_gene_total:.2f} [{x.total_ratio_lo:.2f}-{x.total_ratio_hi:.2f}], crown {x.POLE2_over_gene_crown:.2f} [{x.crown_ratio_lo:.2f}-{x.crown_ratio_hi:.2f}]" if x.gene != "POLE2" else ""))
                                                        for x in d.itertuples()],
        "a15_pole2_contact_overlap_4A_5A.tsv": lambda d: [(f"pole2_contacts_{x.cutoff_A}A", f"{x.observed}/5 touching, expected {x.expected:.2f}, P={x.perm_p_ge_observed:.4f}") for x in d.itertuples()],
        "a15_site_identity_leave_self_out.tsv": lambda d: [(f"identity_lso_{x.gene}", f"ctrl {x.ctrl_identity_leave_self_out:.3f}, acari {x.acari_identity:.3f}, delta {x.delta_identity:.3f}") for x in d.itertuples()],
        "a16_loss_mapping.tsv": lambda d: [(f"loss_{x.dataset[:6]}_{x.gene}", f"Dollo {x.dollo_losses}: {x.loss_positions}; Fitch {x.fitch_steps}; acari known {x.acariform_tips_known}, present {x.acariform_tips_present}") for x in d.itertuples()],
        "a17_withheld_clade_summary.tsv": lambda d: [(f"withheld_{x.test}_{x.gene}", f"{x.recovered}/{x.orthologs}, median {x.median_target_bits:.1f} bits") for x in d.itertuples()],
        "a18_tree_placements.tsv": lambda d: [(f"tree_{i}_{x.clade if isinstance(x.clade, str) else x.foreign_sequence}", str({k: v for k, v in x._asdict().items() if k != 'Index' and str(v) != 'nan'})[:400]) for i, x in enumerate(d.itertuples())],
        "a18_metainvert_pole2_loci.tsv": lambda d: [(f"metainvert_{x.assembly}_{x.locus}", f"{x.tblastn_bits:.0f} bits, {x.aln_len} aa, assigned {x.assigned_family} ({x.assign_bits:.0f} vs {x.runner_family} {x.runner_bits:.0f})") for x in d[d.assigned_family == "POLE2"].itertuples()],
        "a12_foreign_protein_affinity_summary.tsv": lambda d: [(f"affinity_{r['set']}", str(r)) for r in d.to_dict("records")],
        "a12_dfa_hic_class_pairs.tsv": lambda d: [(f"hic_{x.class_pair}", f"{x.pairs} pairs, expected {x.expected_if_random}") for x in d.itertuples()],
        "a12_dfa_pacbio_read_classes.tsv": lambda d: [(f"pacbio_{i}", str({k: v for k, v in x._asdict().items() if k != 'Index'})[:300]) for i, x in enumerate(d.itertuples())],
        "a12_dfa_illumina_depth.tsv": lambda d: [("dfa_unplaced_rel_depth_range", f"{d[d.cls == 'unplaced'].depth_rel_to_chromosome_median.min():.3f}-{d[d.cls == 'unplaced'].depth_rel_to_chromosome_median.max():.3f}; unplaced read share {d[d.cls == 'unplaced'].numreads.sum() / d.numreads.sum():.4f}")],
        "a14_dfa_run_detection_power.tsv": lambda d: [(f"dfa_run_power_{x.scenario}_{x.segment}", f"expected {x.expected:.1f}, P0 {x.poisson_p0:.4f} (POLD1 reads {x.POLD1_reads})") for x in d.itertuples()],
        "a19_blomia_summary.tsv": lambda d: [(f"blomia_{x.kind}", str({k: v for k, v in x._asdict().items() if k != 'Index'})) for x in d.itertuples()],
        "a20_assemblies.tsv": lambda d: [(f"assembly_{x.accession}", f"{x.short_id} {x.species}; contig N50 {x.contig_n50_kb} kb; BUSCO {x.ncbi_busco_complete_pct}; controls {x.control_genes_found_by_a13}; on page {x.also_on_conjecture_page}") for x in d.itertuples()]
                                 + [("assemblies_shared_with_page", str(int(d.also_on_conjecture_page.sum())))],
        "a22_logan_weak_hits_summary.tsv": lambda d: [(f"logan_weak_{x.dataset_set}_{x.gene}_{x.band}", f"{x.contigs} contigs in {x.datasets} datasets; confirmed {x.confirmed}; {x.reassigned_to}") for x in d.itertuples()],
        "a21_domainwise_summary.tsv": lambda d: [("domainwise_lost_gene_envelopes_total", str(int(d.lost_gene_envelopes.sum())))],
        "a21_domainwise_lostgene_envelopes.tsv": lambda d: [(f"domainwise_max_{fam}", f"{g.domain_bits.max():.1f} bits ({g.species.nunique()} species)")
                                                            for fam, g in d.assign(fam=d.profile.str.replace("pan_", "").str.replace("_chelicerate", "")).groupby("fam")],
    }
    for f, fn in extra.items():
        if (OUT / f).exists():
            for k, v in fn(pd.read_csv(OUT / f, sep="\t")):
                num(k, v, f)
    # best-profile assignment of acariform proteins to lost-gene profiles (a01), against the controls
    hp = WORK / "a01" / "all_profile_hits.tsv.gz"
    if hp.exists():
        h = pd.read_csv(hp, sep="\t")
        h["fam"] = h.model.str.replace(r"^(pan|acari|ctrl)_", "", regex=True)
        h["bestfam"] = h.best_model.str.replace(r"^(pan|acari|ctrl)_", "", regex=True)
        for g in ("POLE4", "CTF18", "DCC1", "CTF8"):
            a = h[(h.group == "Acariformes") & (h.fam == g) & (h.bestfam == g)]
            c = h[(h.group != "Acariformes") & (h.fam == g) & (h.bestfam == g)].groupby("short_id").bits.max()
            num(f"profile_assigned_{g}", f"acariform max {a.bits.max() if len(a) else 0:.1f} bits ({len(a)} seqs); "
                f"control median of per-species max {c.median():.1f}", "work/a01/all_profile_hits.tsv.gz")
    pd.DataFrame(NUMS).to_csv(OUT / "manuscript_numbers.tsv", sep="\t", index=False)


def table1(df):
    """LaTeX Table 1: counts of datasets with a call of 'present' per gene and data source (computed from Table S1)."""
    cols = [("Acariformes", "proteome"), ("Acariformes", "genome"), ("Acariformes", "logan"),
            ("Control_Chelicerate", "proteome"), ("Control_Chelicerate", "logan")]
    lab = dict(zip(GENES, ["\\textit{POLE1} N-terminal", "\\textit{POLE1} C-terminal", "\\textit{POLE1} CysB tail",
                           "\\textit{POLE4}", "\\textit{CTF18}", "\\textit{DCC1}", "\\textit{CTF8}", "\\textit{POLE2}",
                           "\\textit{POLE3}", "\\textit{CHRAC15}", "\\textit{POLD1}", "\\textit{POLA1}", "\\textit{MCM2}",
                           "\\textit{PSF1}"]))
    lines = ["\\begin{tabular}{lccccc}", "\\toprule",
             " & \\multicolumn{3}{c}{Acariformes} & \\multicolumn{2}{c}{Other chelicerates} \\\\",
             "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}",
             "Gene & Proteomes & Genomes$^a$ & Logan$^b$ & Proteomes & Logan$^b$ \\\\", "\\midrule"]
    for g in GENES:
        cells = []
        for grp, src in cols:
            sub = df[(df.group == grp) & (df.source == src)]
            n_inf = int((~sub[g].isin([3, 5])).sum())
            # present: full or partial detection (states 1, 2, 6), plus control genes below the gate (7);
            # a hit supported only by a low-depth DNA contig (4) is not counted but flagged
            pres = sub[g].isin([1, 2, 6, 7] if g in GATE else [1, 2, 6])
            cell = f"{int(pres.sum())}/{n_inf}" if n_inf else "n.s."
            marks = [m for st, m in ((2, "c"), (4, "d"), (6, "e"), (7, "f")) if int((sub[g] == st).sum())]
            if int((sub[g] == 5).sum()) and n_inf:
                marks.append("g")
            if marks:
                cell += "$^{" + ",".join(marks) + "}$"
            cells.append(cell)
        lines.append(lab[g] + " & " + " & ".join(cells) + " \\\\")
        if g in ("CTF8", "CHRAC15"):
            lines.append("\\midrule")
    lines += ["\\bottomrule", "\\end{tabular}"]
    (ROOT / "manuscript" / "table1_counts.tex").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    df = presence_matrix()
    table1(df)
    fig1(df)
    import a16_loss_mapping as a16
    a16.FIG = FIG
    a16.main()
    fig2()
    fig3()
    numbers()
    print("figures and tables written")
