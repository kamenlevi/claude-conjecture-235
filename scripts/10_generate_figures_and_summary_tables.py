#!/usr/bin/env python3
"""
Step 10: Generate publication-grade figures (300 DPI PNG + vector PDF) and clean
supplementary summary tables for Conjecture #235 from verified computed TSVs.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
TAB = os.path.join(BASE, "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def make_fig1_phyloprofile():
    """Figure 1: Complete Chelicerate Replisome & CHRAC Presence/Absence + Chelicerate-HMM Conservation Matrix."""
    df_rbh = pd.read_csv(os.path.join(RES, "04_proteome_rbh_census.tsv"), sep="\t")
    df_hmm = pd.read_csv(os.path.join(RES, "04_chelicerate_hmm_proteome_scan.tsv"), sep="\t")
    df_6f = pd.read_csv(os.path.join(RES, "05_sixframe_genome_tblastn.tsv"), sep="\t")

    # Genes ordered cleanly by complex
    genes = [
        "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
        "POLE4", "CTF18", "DCC1", "CTF8",
        "POLE2", "POLE3", "CHRAC15", "BAZ1A",
        "POLD1", "POLD2", "POLA1", "POLA2", "MCM2", "PSF1", "PCNA", "RFC1"
    ]
    gene_labels = [
        "POLE1-N", "POLE1-C", "POLE1-CysB",
        "POLE4", "CTF18", "DCC1", "CTF8",
        "POLE2", "POLE3", "CHRAC15", "BAZ1A",
        "POLD1", "POLD2", "POLA1", "POLA2", "MCM2", "PSF1", "PCNA", "RFC1"
    ]

    # Order species phylogenetically: Controls (root -> Solifugae) then Acariformes (Oribatida -> Astigmata -> Prostigmata -> Tetranychoidea)
    sp_order = [
        # Controls (14)
        ("Tachypleus tridentatus",        "Xiphosura"),
        ("Centruroides sculpturatus",     "Scorpiones"),
        ("Argiope bruennichi",            "Araneae"),
        ("Parasteatoda tepidariorum",     "Araneae"),
        ("Stegodyphus dumicola",          "Araneae"),
        ("Leiobunum rupestre",            "Opiliones"),
        ("Cordylochernes scorpioides",    "Pseudoscorpiones"),
        ("Ixodes scapularis",             "Parasitiformes (Ixodida)"),
        ("Ornithodoros turicata",         "Parasitiformes (Ixodida)"),
        ("Rhipicephalus sanguineus",      "Parasitiformes (Ixodida)"),
        ("Galendromus occidentalis",      "Parasitiformes (Mesostigmata)"),
        ("Varroa destructor",             "Parasitiformes (Mesostigmata)"),
        ("Varroa jacobsoni",              "Parasitiformes (Mesostigmata)"),
        ("Paragaleodes judaicus*",        "Solifugae (sister order)"),
        # Acariformes (16 annotated)
        ("Oppia nitens",                  "Acariformes: Oribatida"),
        ("Oppiella nova",                 "Acariformes: Oribatida"),
        ("Dermatophagoides farinae†",     "Acariformes: Astigmata"),
        ("Dermatophagoides pteronyssinus","Acariformes: Astigmata"),
        ("Blomia tropicalis",             "Acariformes: Astigmata"),
        ("Sarcoptes scabiei",             "Acariformes: Astigmata"),
        ("Psoroptes ovis",                "Acariformes: Astigmata"),
        ("Tyrophagus putrescentiae",      "Acariformes: Astigmata"),
        ("Euroglyphus maynei",            "Acariformes: Astigmata"),
        ("Dinothrombium tinctorium",      "Acariformes: Parasitengona"),
        ("Leptotrombidium deliense",      "Acariformes: Parasitengona"),
        ("Fragariocoptes setiger",        "Acariformes: Eriophyoidea"),
        ("Brevipalpus obovatus",          "Acariformes: Tetranychoidea"),
        ("Panonychus citri",              "Acariformes: Tetranychoidea"),
        ("Tetranychus evansi",            "Acariformes: Tetranychoidea"),
        ("Tetranychus urticae",           "Acariformes: Tetranychoidea"),
    ]

    # Build matrix of RBH-verified bitscore normalized to control median (capped at 1.0), 0 if absent!
    # Note: for D. farinae XP_075591225.1 (confirmed gregarine NW_027461524.1), mark as contaminant (-0.15 sentinel)
    # Note: for Paragaleodes judaicus (contig annotation gap for POLE1), mark POLE1 as annotation-gap/confirmed in 3 Solifugae RNA runs!
    ctrl_med = {}
    for g in genes:
        sub = df_rbh[(df_rbh["group"] == "Control_Chelicerate") & (df_rbh["gene"] == g) & (df_rbh["is_rbh"]) & (df_rbh["bitscore"] >= 35)]
        ctrl_med[g] = sub["bitscore"].median() if len(sub) else 100.0

    mat = np.zeros((len(sp_order), len(genes)))
    raw_txt = np.full((len(sp_order), len(genes)), "", dtype=object)

    for i, (sp_disp, clade) in enumerate(sp_order):
        sp_clean = sp_disp.replace("*", "").replace("†", "")
        for j, g in enumerate(genes):
            sub = df_rbh[(df_rbh["species"] == sp_clean) & (df_rbh["gene"] == g)]
            if len(sub) == 0:
                continue
            r = sub.iloc[0]
            pres = bool(r["is_rbh"]) and (r["evalue"] <= 1e-5) and (r["bitscore"] >= 35.0)
            # Exclude confirmed gregarine contaminant in D. farinae NW_027461524.1
            if sp_clean == "Dermatophagoides farinae" and g == "POLE1_Ncat":
                mat[i, j] = -0.25
                raw_txt[i, j] = "greg."
                continue
            if pres:
                val = min(1.0, r["bitscore"] / ctrl_med[g])
                mat[i, j] = val
                if g == "POLE2" and clade.startswith("Acariformes"):
                    raw_txt[i, j] = f"{val*100:.0f}%"
            else:
                mat[i, j] = 0.0
                if sp_clean == "Paragaleodes judaicus" and g.startswith("POLE1_"):
                    raw_txt[i, j] = "RNA+"
                    mat[i, j] = 0.55  # Present in 3/3 Solifugae RNA-seq genera (Galeodes, Solpugema, Eremobates)

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(12.2, 9.8), gridspec_kw={"height_ratios": [3.0, 1.05], "hspace": 0.30}
    )

    # Custom crisp scientific colormap: absent = off-white (#F4F4F6), degraded = amber/orange, intact = deep teal/navy
    cmap = LinearSegmentedColormap.from_list(
        "replisome", ["#F5F5F7", "#FDE0A6", "#F59E0B", "#2B8CBE", "#084081"]
    )
    im = ax1.imshow(np.clip(mat, 0, 1), aspect="auto", cmap=cmap, vmin=0, vmax=1)

    # Annotate gregarine & degraded POLE2 & Solifugae RNA+
    for i in range(len(sp_order)):
        for j in range(len(genes)):
            if mat[i, j] < 0:
                ax1.add_patch(mpatches.Rectangle((j-0.5, i-0.5), 1, 1, facecolor="#FEE2E2", edgecolor="#DC2626", hatch="///", lw=0.7))
                ax1.text(j, i, "greg.", ha="center", va="center", fontsize=6.5, color="#991B1B", fontweight="bold")
            elif raw_txt[i, j] == "RNA+":
                ax1.add_patch(mpatches.Rectangle((j-0.5, i-0.5), 1, 1, facecolor="#DBEAFE", edgecolor="#2563EB", lw=0.7))
                ax1.text(j, i, "RNA+", ha="center", va="center", fontsize=6.0, color="#1E40AF", fontweight="bold")
            elif raw_txt[i, j]:
                ax1.text(j, i, raw_txt[i, j], ha="center", va="center", fontsize=6.5, color="#78350F", fontweight="bold")

    # Separator lines: Control vs Acariformes (row 13.5), Tetranychoidea (row 25.5), and gene complex boundaries!
    ax1.axhline(13.5, color="#111827", lw=2.0)
    ax1.axhline(25.5, color="#DC2626", lw=1.3, ls="--")
    for col_sep in [2.5, 6.5, 7.5, 10.5]:
        ax1.axvline(col_sep, color="#374151", lw=1.0, ls="-")

    ax1.set_xticks(range(len(genes)))
    ax1.set_xticklabels(gene_labels, fontsize=7.6, fontweight="bold", rotation=35, ha="left")
    ax1.xaxis.tick_top()
    ax1.set_yticks(range(len(sp_order)))
    ylabels = [f"{sp}  [{cl.replace('Acariformes: ', '')}]" for sp, cl in sp_order]
    ax1.set_yticklabels(ylabels, fontsize=7.3)
    for idx in range(len(sp_order)):
        if idx >= 14:
            ax1.get_yticklabels()[idx].set_color("#991B1B" if idx >= 26 else "#1F2937")
        else:
            ax1.get_yticklabels()[idx].set_color("#0F4C81")

    # Group labels on right side
    ax1.text(len(genes) - 0.35, 6.5, "Non-Acariform\nChelicerates\n(7 orders, n=14)\nINTACT Pol ε +\nCTF18-RFC",
             va="center", ha="left", fontsize=7.8, fontweight="bold", color="#0F4C81")
    ax1.text(len(genes) - 0.35, 19.5, "Acariformes\n(n=12)\nLost Pol ε +\nPOLE4 + CTF18\nDegraded POLE2",
             va="center", ha="left", fontsize=7.8, fontweight="bold", color="#92400E")
    ax1.text(len(genes) - 0.35, 27.5, "Tetranychoidea\n(n=4)\nZERO Pol ε\n(POLE1-4) &\nZERO CHRAC15",
             va="center", ha="left", fontsize=7.8, fontweight="bold", color="#991B1B")

    ax1.set_title("A. Complete 38-Gene Proteome RBH Census (30 Annotated Genomes; Normalized to Control Median Bitscore)",
                  fontsize=10, fontweight="bold", pad=36, loc="left")

    # Panel B: Six-frame tblastn across BASAL unannotated Acariformes genomes (Endeostigmata, Enarthronota, Desmonomata, Eupodoidea, Eriophyoidea, Heterostigmata) + Parasitiformes controls!
    basal_sp = [
        ("Galendromus occidentalis",   "Control: Parasitiformes"),
        ("Varroa destructor",          "Control: Parasitiformes"),
        ("Osperalycus tenerphagus",    "Basal Acariformes: Endeostigmata"),
        ("Speleorchestes sp. AD1671",  "Basal Acariformes: Endeostigmata"),
        ("Hypochthonius rufulus",      "Basal Acariformes: Enarthronota"),
        ("Archegozetes longisetosus",  "Acariformes: Desmonomata"),
        ("Nothrus palustris",          "Acariformes: Desmonomata"),
        ("Halotydeus destructor",      "Acariformes: Eupodoidea"),
        ("Aculops lycopersici",        "Acariformes: Eriophyoidea"),
        ("Floracarus perrepae",        "Acariformes: Eriophyoidea"),
        ("Polyphagotarsonemus latus",  "Acariformes: Heterostigmata"),
    ]
    genes_6f = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2", "POLE3", "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1", "PCNA"]
    g6_lbl = ["POLE1-N", "POLE1-C", "POLE1-CysB", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2", "POLE3", "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1", "PCNA"]

    # Control medians in 6-frame tblastn
    c6_med = {}
    for g in genes_6f:
        sub = df_6f[(df_6f["group"] == "Control_Chelicerate") & (df_6f["gene"] == g) & (df_6f["rbh_bitscore"] >= 35)]
        c6_med[g] = sub["rbh_bitscore"].median() if len(sub) else 200.0

    mat6 = np.zeros((len(basal_sp), len(genes_6f)))
    txt6 = np.full((len(basal_sp), len(genes_6f)), "", dtype=object)
    for i, (sp, cl) in enumerate(basal_sp):
        for j, g in enumerate(genes_6f):
            sub = df_6f[(df_6f["species"] == sp) & (df_6f["gene"] == g)]
            if len(sub) == 0: continue
            r = sub.iloc[0]
            # Exclude 2 weak 53-60 bit RFC1-like CTF18 motif hits in Eriophyoidea (vs 139-363 in controls)
            if g == "CTF18" and cl.startswith(("Basal", "Acariformes")) and r["rbh_bitscore"] < 80:
                mat6[i, j] = 0.0
                continue
            if r["rbh_bitscore"] >= 35.0 and r["rbh_evalue"] <= 1e-4:
                val = min(1.0, r["rbh_bitscore"] / c6_med[g])
                mat6[i, j] = val
                if g == "POLE2" and not cl.startswith("Control"):
                    txt6[i, j] = f"{r['rbh_bitscore']:.0f}b"

    ax2.imshow(mat6, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    for i in range(len(basal_sp)):
        for j in range(len(genes_6f)):
            if txt6[i, j]:
                ax2.text(j, i, txt6[i, j], ha="center", va="center", fontsize=6.5, color="#78350F", fontweight="bold")

    ax2.axhline(1.5, color="#111827", lw=2.0)
    for cs in [2.5, 6.5, 7.5, 9.5]:
        ax2.axvline(cs, color="#374151", lw=1.0)
    ax2.set_xticks(range(len(genes_6f)))
    ax2.set_xticklabels(g6_lbl, fontsize=7.5, fontweight="bold", rotation=30, ha="right")
    ax2.set_yticks(range(len(basal_sp)))
    ax2.set_yticklabels([f"{sp}  [{cl.replace('Basal Acariformes: ', 'Basal: ').replace('Acariformes: ', '')}]" for sp, cl in basal_sp], fontsize=7.3)
    for idx in range(len(basal_sp)):
        ax2.get_yticklabels()[idx].set_color("#0F4C81" if idx < 2 else ("#B45309" if idx < 5 else "#1F2937"))
    ax2.set_title("B. Six-Frame Genomic tblastn Scan of Basal & Unannotated Acariformes (Including Deepest Endeostigmata & Enarthronota)",
                  fontsize=10, fontweight="bold", pad=8, loc="left")

    # Colorbar
    cbar_ax = fig.add_axes([0.92, 0.35, 0.015, 0.45])
    cb = fig.colorbar(im, cax=cbar_ax)
    cb.set_label("Relative RBH Bitscore\n(fraction of control median)", fontsize=8)

    fig.subplots_adjust(left=0.25, right=0.80, top=0.84, bottom=0.09)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig1_replisome_phyloprofile.{ext}"), dpi=300)
    plt.close(fig)
    print("Saved fig1_replisome_phyloprofile.pdf/.png")


def make_fig2_pole2_cryoem():
    """Figure 2: Cryo-EM 7PFO Structural-Evolutionary Dissection of Acariform POLE2 vs Homologous B-Subunits."""
    p2 = pd.read_csv(os.path.join(RES, "pole2_structure", "POLE2_site_conservation.tsv"), sep="\t")

    # Recompute exact matched-species summary (identical 7 Acariformes vs 11 Controls)
    def read_fa(p):
        d, k, b = {}, None, []
        for l in open(p):
            l = l.strip()
            if not l: continue
            if l.startswith(">"):
                if k: d[k] = "".join(b)
                k, b = l[1:].split()[0], []
            else: b.append(l)
        if k: d[k] = "".join(b)
        return d

    genes = ["POLE2", "POLD2", "POLA2", "POLE3", "PSF1", "POLD1"]
    alns = {g: read_fa(os.path.join(RES, "pole2_structure", f"{g}_orthologs.linsi.aln.faa")) for g in genes}
    c_ac = sorted(set.intersection(*[set(k for k in alns[g] if k.startswith("Acariformes|")) for g in genes]))
    c_ct = sorted(set.intersection(*[set(k for k in alns[g] if k.startswith("Control_Chelicerate|")) for g in genes]))

    m_stats = []
    for g in genes:
        h = alns[g]["HUMAN"]
        d_ids, d_ents, a_ids = [], [], []
        for i, ha in enumerate(h):
            if ha == "-": continue
            cc = [alns[g][k][i] for k in c_ct]
            ac = [alns[g][k][i] for k in c_ac]
            cng = [x for x in cc if x not in ("-", "X")]
            ang = [x for x in ac if x not in ("-", "X")]
            if len(cng) < 5: continue
            vals, cts = np.unique(cng, return_counts=True)
            cons = vals[np.argmax(cts)]
            cid = sum(1 for x in cc if x == cons) / len(cc)
            aid = sum(1 for x in ac if x == cons) / len(ac)
            d_ids.append(aid - cid)
            a_ids.append(aid)
            def ent(ng):
                if not ng: return np.nan
                _, q = np.unique(ng, return_counts=True)
                p = q / q.sum()
                return float(-np.sum(p * np.log2(p)))
            if ang:
                d_ents.append(ent(ang) - ent(cng))
        m_stats.append({
            "gene": g,
            "delta_id_mean": np.mean(d_ids),
            "delta_id_se": np.std(d_ids) / np.sqrt(len(d_ids)),
            "delta_ent_mean": np.mean(d_ents),
            "delta_ent_se": np.std(d_ents) / np.sqrt(len(d_ents)),
        })
    df_m = pd.DataFrame(m_stats)

    fig = plt.figure(figsize=(11.5, 7.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.15, 1.0], hspace=0.38, wspace=0.28)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, :])

    # Panel A: Matched-species Delta Identity & Delta Shannon Entropy (POLE2 vs POLD2/POLA2/POLE3/PSF1/POLD1)
    x = np.arange(len(genes))
    colors = ["#DC2626" if g == "POLE2" else ("#2563EB" if g in ("POLD2", "POLA2") else "#64748B") for g in genes]
    bars = axA.bar(x, -df_m["delta_id_mean"], yerr=df_m["delta_id_se"] * 1.96, capsize=3, color=colors, edgecolor="#111827", lw=0.7, alpha=0.9)
    axA.set_xticks(x)
    axA.set_xticklabels(["POLE2\n(Pol ε B)", "POLD2\n(Pol δ B)", "POLA2\n(Pol α B)", "POLE3\n(CHRAC)", "PSF1\n(GINS)", "POLD1\n(Pol δ cat)"], fontsize=7.5)
    axA.set_ylabel("Ancestral Identity Loss (−Δ Identity)\n(Controls minus Acariformes)")
    axA.set_title("A. Matched-Species Conservation Collapse (7 Acari vs 11 Controls)", fontweight="bold", loc="left")
    axA.set_ylim(0, 0.52)
    axA.annotate("vs POLD2: p = 2.0×10⁻²¹\nvs POLA2: p = 1.8×10⁻¹⁵", xy=(0, 0.44), xytext=(1.35, 0.43),
                 fontsize=7.5, fontweight="bold", color="#991B1B",
                 arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0))
    axA.spines[["top", "right"]].set_visible(False)

    # Panel B: Within-Clade Shannon Entropy Shift (Positive = Relaxed Decay in Acariformes!)
    axB.axhline(0, color="#111827", lw=0.9)
    axB.bar(x, df_m["delta_ent_mean"], yerr=df_m["delta_ent_se"] * 1.96, capsize=3, color=colors, edgecolor="#111827", lw=0.7, alpha=0.9)
    axB.set_xticks(x)
    axB.set_xticklabels(["POLE2", "POLD2", "POLA2", "POLE3", "PSF1", "POLD1"], fontsize=7.5)
    axB.set_ylabel("Within-Clade Entropy Shift\n(ΔH = H_Acari − H_Controls, bits)")
    axB.set_title("B. Relaxed Selection Signature: Only POLE2 Gains Entropy", fontweight="bold", loc="left")
    axB.set_ylim(-0.38, 0.17)
    axB.annotate("Relaxed decay\n(ΔH = +0.066)\nvs POLD2 p=1.1×10⁻⁴", xy=(0, 0.08), xytext=(1.2, 0.06),
                 fontsize=7.3, fontweight="bold", color="#991B1B",
                 arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0))
    axB.spines[["top", "right"]].set_visible(False)

    # Panel C: Residue-by-residue conservation profile of POLE2 (1-527 aa) mapped to 7PFO interfaces + 5 acariform deletions!
    win = 15
    p2_s = p2.sort_values("human_pos")
    pos = p2_s["human_pos"].values
    ctrl_sm = pd.Series(p2_s["ctrl_b62"].values).rolling(win, center=True, min_periods=5).mean().values
    acari_sm = pd.Series(p2_s["acari_b62"].values).rolling(win, center=True, min_periods=5).mean().values

    axC.axvspan(1, 105, color="#EFF6FF", alpha=0.7, label="N-terminal CMG/GINS-binding 4-helix bundle (aa 1–105)")
    axC.axvspan(105, 527, color="#FFFBEB", alpha=0.5, label="C-terminal PDE + OB POLE1-binding scaffold (aa 106–527)")
    axC.axhline(0, color="#6B7280", lw=0.8, ls="--")
    axC.plot(pos, ctrl_sm, color="#1D4ED8", lw=1.8, label="Non-Acariform Chelicerates (n=14, 15-aa rolling mean BLOSUM62)")
    axC.plot(pos, acari_sm, color="#DC2626", lw=1.8, label="Acariformes (n=9 retaining POLE2)")
    axC.fill_between(pos, acari_sm, ctrl_sm, color="#FCA5A5", alpha=0.25)

    # Mark 7PFO interface residues as rug ticks at bottom!
    cmg_pos = p2_s[p2_s["region"] == "CMG_GINS_interface"]["human_pos"].values
    p1_pos = p2_s[p2_s["region"] == "POLE1_interface"]["human_pos"].values
    axC.scatter(cmg_pos, np.full_like(cmg_pos, -0.66, dtype=float), marker="|", s=45, color="#0284C7", lw=1.3, label="7PFO CMG/GINS contacts (≤5 Å, n=44)")
    axC.scatter(p1_pos, np.full_like(p1_pos, -0.75, dtype=float), marker="|", s=45, color="#991B1B", lw=1.3, label="7PFO POLE1 contacts (≤5 Å, n=44)")

    # Highlight the 5 Acariformes-specific structural deletions!
    dels = [(83, 97, 88, 0.90, "Δ83–97\n(POLE1 3.8Å)"), (115, 118, 122, 0.72, "Δ115–118\n(POLE1 2.9Å)"), (148, 151, 154, 0.90, "Δ148–151\n(GINS 2.9Å)"),
            (266, 272, 269, 0.78, "Δ266–272"), (453, 458, 455, 0.90, "Δ453–458\n(POLE1 3.5Å)")]
    for lo, hi, x_txt, y_txt, lbl in dels:
        axC.axvspan(lo, hi, color="#991B1B", alpha=0.25)
        axC.text(x_txt, y_txt, lbl, ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#7F1D1D")

    axC.set_xlim(1, 527)
    axC.set_ylim(-0.83, 1.09)
    axC.set_xlabel("Human POLE2 Residue Position (PDB 7PFO Chain A, 527 aa)")
    axC.set_ylabel("Normalized BLOSUM62 Similarity\nto Chelicerate Ancestral Consensus")
    axC.set_title("C. Site-by-Site Structural Erosion of Acariform POLE2 Across Both 7PFO Interfaces (4/5 Deletions Excise Direct Contact Loops)",
                  fontweight="bold", loc="left")
    axC.legend(loc="lower right", ncol=2, fontsize=7.0, frameon=True, framealpha=0.92)
    axC.spines[["top", "right"]].set_visible(False)

    fig.subplots_adjust(left=0.08, right=0.98, top=0.94, bottom=0.08)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig2_pole2_cryoem_evolution.{ext}"), dpi=300)
    plt.close(fig)
    print("Saved fig2_pole2_cryoem_evolution.pdf/.png")


def make_fig3_raw_dna_and_forensics():
    """Figure 3: Raw Unfiltered DNA WGS C-terminal Audit + Forensic Resolution of Blomia & Contamination."""
    df_raw = pd.read_csv(os.path.join(RES, "07b_clean_raw_dna_cterm_summary.tsv"), sep="\t")
    df_raw = df_raw[df_raw["reads_scanned"] > 0].copy()

    # Compute rate per 100 positive-control reads (POLD1 + POLA1 + MCM2)
    df_raw["ctrl_sum"] = df_raw["POLD1"] + df_raw["POLA1"] + df_raw["MCM2"]
    df_raw["pole1_ncat_rate"] = 100.0 * df_raw["POLE1_Ncat"] / df_raw["ctrl_sum"]
    df_raw["pole1_cterm_rate"] = 100.0 * (df_raw["POLE1_Cnoncat"] + df_raw["POLE1_CysBtail"]) / df_raw["ctrl_sum"]
    df_raw["partners_rate"] = 100.0 * (df_raw["POLE4"] + df_raw["CTF18"] + df_raw["DCC1"] + df_raw["CTF8"]) / df_raw["ctrl_sum"]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.28})

    # Panel A: Grouped bars for Varroa positive control vs 4 Acariformes raw WGS runs
    order = ["Vde_WGS", "Tur_WGS", "Dpt_WGS", "Dfa_WGS", "Btr_WGS"]
    sub = df_raw.set_index("label").loc[order].reset_index()
    x = np.arange(len(sub))
    w = 0.26
    axA.bar(x - w, sub["pole1_ncat_rate"], width=w, color="#1D4ED8", edgecolor="#111827", lw=0.7, label="POLE1 N-catalytic (1–1200)")
    axA.bar(x,     sub["pole1_cterm_rate"], width=w, color="#DC2626", edgecolor="#111827", lw=0.7, label="POLE1 C-noncat + CysB tail (1201–2286)")
    axA.bar(x + w, sub["partners_rate"], width=w, color="#D97706", edgecolor="#111827", lw=0.7, label="Partners (POLE4 + CTF18 + DCC1 + CTF8)")

    # Annotate exact raw read counts above/at zero!
    for i, r in sub.iterrows():
        c_cterm = int(r["POLE1_Cnoncat"] + r["POLE1_CysBtail"])
        c_part = int(r["POLE4"] + r["CTF18"] + r["DCC1"] + r["CTF8"])
        if i == 0:
            axA.text(i - w, r["pole1_ncat_rate"] + 1.2, f"{int(r['POLE1_Ncat'])}", ha="center", fontsize=7.5, fontweight="bold", color="#1E3A8A")
            axA.text(i,     r["pole1_cterm_rate"] + 1.2, f"{c_cterm}", ha="center", fontsize=7.5, fontweight="bold", color="#991B1B")
            axA.text(i + w, r["partners_rate"] + 1.2, f"{c_part}", ha="center", fontsize=7.5, fontweight="bold", color="#92400E")
        else:
            y_lbl = 3.2 if c_part > 0 else 1.5
            axA.text(i, y_lbl, f"0 / 0 / {c_part}\n(ctrl={int(r['ctrl_sum'])})", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#374151")

    axA.axvline(0.5, color="#374151", lw=1.0, ls="--")
    axA.set_xticks(x)
    axA.set_xticklabels([
        "Varroa destructor\n(Control WGS,\nctrl=67)",
        "T. urticae\n(WGS,\nctrl=53)",
        "D. pteronyssinus\n(WGS,\nctrl=29)",
        "D. farinae\n(WGS,\nctrl=137)",
        "B. tropicalis\n(WGS,\nctrl=280)",
    ], fontsize=7.5)
    axA.set_ylabel("Specific Raw DNA Reads per 100\nPositive-Control Reads (POLD1+POLA1+MCM2)")
    axA.set_ylim(0, 56)
    axA.set_title("A. Unfiltered Raw WGS DNA Audit: C-Noncatalytic & CysB Tail Absent", fontweight="bold", loc="left")
    axA.text(2.5, 42, "Pooled Acariformes (3.39M raw WGS reads):\n• POLE1 N-cat: 0/499 vs 23/67 (p = 1.2×10⁻²⁰)\n• POLE1 C-noncat+CysB: 0/499 vs 16/67 (p = 7.7×10⁻¹⁵)\n• Full POLE1: 0/499 vs 39/67 (p = 3.6×10⁻³³)",
             ha="center", va="top", fontsize=7.6, bbox=dict(boxstyle="round,pad=0.4", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.8))
    axA.legend(loc="upper right", fontsize=7.0, frameon=True)
    axA.spines[["top", "right"]].set_visible(False)

    # Panel B: Blomia tropicalis Forensic Dissection (Endogenous vs Alveolate POLE1-tail vs Human Contamination in PRJNA702011)
    b47 = pd.read_csv(os.path.join(RES, "logan_forensics", "Btr_RNA47_SRR13742047_matched_contigs.tsv"), sep="\t")
    b48 = pd.read_csv(os.path.join(RES, "logan_forensics", "Btr_RNA48_SRR13742048_matched_contigs.tsv"), sep="\t")
    b50 = pd.read_csv(os.path.join(RES, "logan_forensics", "Btr_RNA50_SRR13742050_matched_contigs.tsv"), sep="\t")
    b52 = pd.read_csv(os.path.join(RES, "logan_forensics", "Btr_WGS52_SRR13742052_matched_contigs.tsv"), sep="\t")
    ball = pd.concat([b47, b48, b50, b52], ignore_index=True)

    endo = ball[ball["gene"].isin(["POLD1", "POLA1", "POLE2"]) & (ball["gc_frac"] < 0.43) & (ball["pident"] < 75)]
    human_cont = ball[ball["subject"].str.contains("HUMAN") & (ball["pident"] >= 75)]
    blom_tail = ball[(ball["gene"] == "POLE1_CysBtail") & (ball["pident"] < 40)]

    axB.scatter(endo["gc_frac"]*100, endo["pident"], s=45, c="#0284C7", edgecolor="#111827", lw=0.6, alpha=0.85, label=f"Endogenous Blomia replisome (n={len(endo)})")
    axB.scatter(human_cont["gc_frac"]*100, human_cont["pident"], s=50, c="#9CA3AF", marker="^", edgecolor="#111827", lw=0.6, alpha=0.85, label=f"Human RNA/DNA contamination (n={len(human_cont)})")
    axB.scatter(blom_tail["gc_frac"]*100, blom_tail["pident"], s=110, c="#DC2626", marker="*", edgecolor="#111827", lw=0.8, zorder=5, label=f"Recurring Blomia POLE1 tail (n={len(blom_tail)})")

    axB.annotate("SRR13742047_17233 &\nSRR13742048_201313\n• 0 hits in B. tropicalis genome\n• 0 hits in 1.59M WGS reads\n• Top NR: Alveolata/Perkinsus (29–32%)",
                 xy=(45.5, 29.5), xytext=(45.0, 44.0), fontsize=7.2, fontweight="bold", color="#991B1B",
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF1F2", edgecolor="#DC2626", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0))

    axB.set_xlabel("Contig GC Content (%)")
    axB.set_ylabel("Best Alignment Identity to Chelicerate/Human DB (%)")
    axB.set_xlim(30, 74)
    axB.set_ylim(18, 108)
    axB.set_title("B. Forensic Resolution of Blomia PRJNA702011 POLE1 Contigs", fontweight="bold", loc="left")
    axB.legend(loc="lower right", fontsize=7.0, frameon=True)
    axB.spines[["top", "right"]].set_visible(False)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.90, bottom=0.16)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig3_raw_dna_and_blomia_forensics.{ext}"), dpi=300)
    plt.close(fig)
    print("Saved fig3_raw_dna_and_blomia_forensics.pdf/.png")


def export_clean_tables():
    """Export publication-ready supplementary tables S1-S4."""
    # Table S1: 30-species RBH Fisher summary
    s1 = pd.read_csv(os.path.join(RES, "04_proteome_rbh_fisher_stats.tsv"), sep="\t")
    s1.to_csv(os.path.join(TAB, "TableS1_replisome_co_loss_fisher_stats.tsv"), sep="\t", index=False)

    # Table S2: 19-genome six-frame tblastn summary
    s2 = pd.read_csv(os.path.join(RES, "05_sixframe_genome_tblastn.tsv"), sep="\t")
    s2.to_csv(os.path.join(TAB, "TableS2_sixframe_basal_genome_tblastn.tsv"), sep="\t", index=False)

    # Table S3: 22-run Logan v1.2 forensic & 10-order chelicerate summary
    s3 = pd.read_csv(os.path.join(RES, "09_logan_blomia_and_basal_summary.tsv"), sep="\t")
    s3.to_csv(os.path.join(TAB, "TableS3_logan_10order_and_blomia_forensics.tsv"), sep="\t", index=False)

    # Table S4: Raw unfiltered DNA WGS audit with exact two-sided Fisher p-values!
    df_raw = pd.read_csv(os.path.join(RES, "07b_clean_raw_dna_cterm_summary.tsv"), sep="\t")
    df_raw = df_raw[df_raw["reads_scanned"] > 0].copy()
    ac = df_raw[df_raw["clade"] != "Control_Parasitiformes"]
    ct = df_raw[df_raw["clade"] == "Control_Parasitiformes"]
    ac_ctrl = int((ac["POLD1"] + ac["POLA1"] + ac["MCM2"]).sum())
    ct_ctrl = int((ct["POLD1"] + ct["POLA1"] + ct["MCM2"]).sum())
    for name, col_list in [
        ("POLE1_Ncat", ["POLE1_Ncat"]),
        ("POLE1_Cnoncat_plus_CysBtail", ["POLE1_Cnoncat", "POLE1_CysBtail"]),
        ("POLE1_Total", ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail"]),
        ("POLE4_DCC1_CTF8", ["POLE4", "DCC1", "CTF8"]),
    ]:
        a_n = int(ac[col_list].sum().sum())
        c_n = int(ct[col_list].sum().sum())
        _, p = stats.fisher_exact([[a_n, ac_ctrl], [c_n, ct_ctrl]], alternative="two-sided")
        print(f"  RAW WGS FISHER ({name:28s}): Acari {a_n}/{ac_ctrl} vs Varroa {c_n}/{ct_ctrl} -> two-sided p = {p:.3e}")
    df_raw.to_csv(os.path.join(TAB, "TableS4_raw_wgs_dna_cterm_audit.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    make_fig1_phyloprofile()
    make_fig2_pole2_cryoem()
    make_fig3_raw_dna_and_forensics()
    export_clean_tables()
    print("\nALL FIGURES AND TABLES GENERATED CLEANLY!")
