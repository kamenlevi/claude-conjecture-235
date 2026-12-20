#!/usr/bin/env python3
"""
Audit step 16 (review item 10): map each gene separately on a working species tree.

Input: audit/results/TableS1_presence_calls.tsv (a08). Datasets of the same species are merged: present if any
dataset is present (states 1, 2, 6; state 7 for control genes), absent if at least one dataset scores it absent
(state 0) and none present, otherwise unknown (gate failures, low-depth contigs and small histone folds in
genome-only assemblies). Losses are counted under Dollo parsimony (one origin, no regain): every maximal clade
whose known tips are all absent counts as one loss. Fitch parsimony steps (unordered, unknown = any state) are
given for comparison. Two data sets: all datasets; and a strict set without RNA-only Logan datasets and without
genome-only assemblies with contig N50 < 10 kb as sources of absence (their positive calls are kept, because
RNA-seq and fragmented assemblies can miss a gene but cannot create one once contaminants are filtered).
The topology is a working hypothesis (see the manuscript); the pattern cannot date the losses or order them.
Outputs: audit/results/a16_loss_mapping.tsv, audit/results/a16_species_states.tsv, figures/fig4_loss_mapping.*
"""
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, AUD

FIG = Path(sys.argv[1]) if len(sys.argv) > 1 else AUD / "figures"
GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2", "POLE3", "CHRAC15"]
GLAB = ["POLE1 N", "POLE1 C", "POLE1 CysB", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2", "POLE3", "CHRAC15"]
LOW_N50 = {"Ote_ten", "Ssp_end"}          # genome-only assemblies with contig N50 < 10 kb (NCBI assembly reports)

TIP = {  # TableS1 short_id -> tree tip
    "Ttr_tri": "Tachypleus", "Csc_sco": "Centruroides", "Pte_tep": "Parasteatoda", "Abr_bru": "Argiope",
    "Sdu_dum": "Stegodyphus", "Lru_rup": "Leiobunum", "Csc_pse": "Cordylochernes", "Isc_sca": "Ixodes",
    "Rsa_san": "Rhipicephalus", "Otu_tur": "Ornithodoros", "Goc_occ": "Galendromus", "Vde_des": "Varroa_destructor",
    "Vja_jac": "Varroa_jacobsoni", "Pju_jud": "Paragaleodes", "Soli_Gsu": "Galeodes", "Soli_Ere": "Eremobates",
    "Soli_Sol": "Solpugema", "Rici_SRR1145743": "Ricinoides", "Rici_SRR13590368": "Cryptocellus",
    "Palp_SRR18036350": "Eukoenenia", "Ote_ten": "Osperalycus", "Ssp_end": "Speleorchestes",
    "Bdell_Nli": "Neomolgus", "Hde_des": "Halotydeus", "Tur_urt": "Tetranychus_urticae", "Tev_eva": "Tetranychus_evansi",
    "Pcr_cit": "Panonychus", "Bob_obo": "Brevipalpus", "Dti_tin": "Dinothrombium", "Lde_del": "Leptotrombidium",
    "Aly_lyc": "Aculops", "Fpe_per": "Floracarus", "Fse_set": "Fragariocoptes", "Pla_lat": "Polyphagotarsonemus",
    "Demo_Dfo": "Demodex_folliculorum", "Demo_Dbr": "Demodex_brevis", "Demo_Dca": "Demodex_canis",
    "Hru_ruf": "Hypochthonius", "Enar_Hru": "Hypochthonius", "Enar_Mpu": "Mesoplophora", "Enar_Emi": "Eniochthonius",
    "Npa_pal": "Nothrus", "Alo_lon": "Archegozetes", "Oni_nit": "Oppia", "Ono_nov": "Oppiella",
    "Tpu_put": "Tyrophagus", "Btr_tro": "Blomia", "Ssc_sca": "Sarcoptes", "Pov_ovi": "Psoroptes",
    "Ema_may": "Euroglyphus", "Dfa_far": "Dermatophagoides_farinae", "Dpt_pte": "Dermatophagoides_pteronyssinus",
}
ACARI = ("(((Osperalycus,Speleorchestes)Endeostigmata,"
         "(((Neomolgus,Halotydeus)Eupodides,((Dinothrombium,Leptotrombidium)Parasitengona,"
         "(((Tetranychus_urticae,Tetranychus_evansi),(Panonychus,Brevipalpus))Tetranychoidea,"
         "(Polyphagotarsonemus,(Demodex_folliculorum,(Demodex_brevis,Demodex_canis))Demodex))Eleutherengona)),"
         "(Aculops,(Floracarus,Fragariocoptes))Eriophyoidea)Trombidiformes,"
         "((Hypochthonius,(Mesoplophora,Eniochthonius))Enarthronota,((Nothrus,Archegozetes)Desmonomata,"
         "((Oppia,Oppiella)Brachypylina,((Tyrophagus,Blomia),((Sarcoptes,Psoroptes),(Euroglyphus,"
         "(Dermatophagoides_farinae,Dermatophagoides_pteronyssinus))))Astigmata)))Sarcoptiformes))Acariformes")
TREE = ("(Tachypleus,((Centruroides,(Stegodyphus,(Parasteatoda,Argiope)))Arachnopulmonata,(Leiobunum,"
        "((Ricinoides,Cryptocellus)Ricinulei,(Eukoenenia,(Cordylochernes,((Ixodes,Rhipicephalus),Ornithodoros),"
        "(Galendromus,(Varroa_destructor,Varroa_jacobsoni)))Parasitiformes_PS,"
        f"((Paragaleodes,(Galeodes,(Eremobates,Solpugema)))Solifugae,{ACARI})Poecilophysidea)))));")
TREE = TREE.replace("(Cordylochernes,((Ixodes", "((Cordylochernes,(((Ixodes").replace(
    "Varroa_jacobsoni)))Parasitiformes_PS,", "Varroa_jacobsoni)))Parasitiformes)),")


def merged_states(df, strict):
    rows = {}
    for r in df.itertuples():
        sid = r.short_id
        if sid not in TIP or str(r.group) not in ("Acariformes", "Control_Chelicerate"):
            continue
        weak = ("RNA" in str(r.row) and r.source == "logan") or sid in LOW_N50
        rows.setdefault(TIP[sid], []).append((r, strict and weak))
    out = {}
    for tip, rs in rows.items():
        st = {}
        for g in GENES:
            vals = [getattr(r, g) for r, _ in rs]
            scored_abs = [getattr(r, g) == 0 and not weak for r, weak in rs]
            if any(v in (1, 2, 6) for v in vals):
                st[g] = 1
            elif any(scored_abs):
                st[g] = 0
            else:
                st[g] = -1
        out[tip] = st
    return out


def dollo(tree, states, g):
    known = {t: s[g] for t, s in states.items() if s[g] >= 0}
    losses = []

    def all_absent(cl):
        k = [known[x.name] for x in cl.get_terminals() if x.name in known]
        return len(k) > 0 and all(v == 0 for v in k)

    def walk(cl, parent_absent):
        a = all_absent(cl)
        if a and not parent_absent:
            k = [x.name for x in cl.get_terminals() if x.name in known]
            losses.append(cl.name if cl.name and not cl.is_terminal() else (cl.name if cl.is_terminal() else "+".join(k)))
        for ch in cl.clades:
            walk(ch, a)
    walk(tree.root, False)
    return losses


def fitch(tree, states, g):
    steps = 0

    def f(cl):
        nonlocal steps
        if cl.is_terminal():
            s = states.get(cl.name, {}).get(g, -1)
            return {0, 1} if s < 0 else {s}
        sets = [f(c) for c in cl.clades]
        inter = set.intersection(*sets)
        if inter:
            return inter
        steps += len(sets) - 1
        return set.union(*sets)
    f(tree.root)
    return steps


def main():
    df = pd.read_csv(OUT / "TableS1_presence_calls.tsv", sep="\t")
    rows, srows = [], []
    for strict in (False, True):
        st = merged_states(df, strict)
        t = Phylo.read(StringIO(TREE), "newick")
        for leaf in list(t.get_terminals()):
            if leaf.name not in st:
                t.prune(leaf)
        for g in GENES:
            L = dollo(t, st, g)
            ac = [x.name for x in t.find_any("Acariformes").get_terminals()] if t.find_any("Acariformes") else []
            known_ac = [st[x][g] for x in ac if st[x][g] >= 0]
            rows.append(dict(dataset="strict (absences from RNA-only Logan and contig N50 <10 kb assemblies not used)" if strict else "all datasets",
                             gene=g, n_tips=len(st), acariform_tips_known=len(known_ac),
                             acariform_tips_present=int(sum(known_ac)), dollo_losses=len(L),
                             loss_positions=";".join(L), fitch_steps=fitch(t, st, g)))
        if not strict:
            for tip, s in st.items():
                srows.append(dict(tip=tip, **s))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "a16_loss_mapping.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(OUT / "a16_species_states.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(d.to_string(index=False))
    figure(pd.DataFrame(srows).set_index("tip"), d)


def figure(states, losses):
    t = Phylo.read(StringIO(TREE), "newick")
    for leaf in list(t.get_terminals()):
        if leaf.name not in states.index:
            t.prune(leaf)
    tips = [x.name for x in t.get_terminals()]
    H = 0.16 * len(tips) + 1.6
    top = 1 - 0.75 / H                 # room for the rotated gene labels
    bot = 0.45 / H                     # room for the legend
    fig = plt.figure(figsize=(7.4, H))
    axt = fig.add_axes([0.01, bot, 0.36, top - bot])
    axm = fig.add_axes([0.38, bot, 0.34, top - bot])
    # cladogram (ignore branch lengths)
    depth = {}

    def setdepth(cl, d):
        depth[cl] = d
        for c in cl.clades:
            setdepth(c, d + 1)
    setdepth(t.root, 0)
    maxd = max(depth.values())
    ypos = {x: i for i, x in enumerate(t.get_terminals())}

    def y(cl):
        if cl.is_terminal():
            return ypos[cl]
        return np.mean([y(c) for c in cl.clades])

    def xx(cl):
        return maxd if cl.is_terminal() else depth[cl]
    for cl in t.find_clades(order="preorder"):
        for c in cl.clades:
            axt.plot([xx(cl), xx(cl)], [y(cl), y(c)], color="black", lw=0.6)
            axt.plot([xx(cl), xx(c)], [y(c), y(c)], color="black", lw=0.6)
    for cl in t.find_clades():
        if cl.name and not cl.is_terminal() and cl.name in ("Acariformes", "Solifugae", "Parasitiformes", "Trombidiformes",
                                                            "Sarcoptiformes", "Tetranychoidea", "Endeostigmata", "Astigmata"):
            axt.text(xx(cl) - 0.1, y(cl) - 0.55, cl.name, fontsize=4.8, ha="right", va="bottom",
                     color="#7a0000" if cl.name == "Acariformes" else "#333333",
                     bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.9))
    for x, i in ypos.items():
        nm = x.name.replace("_", " ")
        if len(nm) > 20 and " " in nm:          # e.g. Dermatophagoides pteronyssinus -> D. pteronyssinus
            nm = nm[0] + ". " + nm.split(" ", 1)[1]
        axt.text(maxd + 0.2, i, nm, fontsize=5.2, va="center", style="italic")
    axt.set_xlim(-0.5, maxd + 7.5)
    axt.set_ylim(len(tips) - 0.5, -0.5)
    axt.axis("off")
    M = states.loc[tips, GENES].values
    cmap = ListedColormap(["#ffffff", "#f2f2f2", "#1f4e79"])
    axm.imshow(M + 1, cmap=cmap, vmin=-0.5, vmax=2.5, aspect="auto", interpolation="none")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if M[i, j] < 0:
                axm.text(j, i, "?", ha="center", va="center", fontsize=5, color="#777777")
    axm.set_xticks(range(len(GENES)))
    axm.set_xticklabels(GLAB, rotation=50, ha="right", fontsize=6)
    axm.xaxis.tick_top()
    axm.set_yticks([])
    axm.set_xticks(np.arange(-0.5, len(GENES), 1), minor=True)
    axm.set_yticks(np.arange(-0.5, len(tips), 1), minor=True)
    axm.grid(which="minor", color="#cccccc", lw=0.4)
    axm.tick_params(which="minor", length=0)
    axm.axvline(6.5, color="black", lw=0.8)
    al = losses[losses.dataset == "all datasets"].set_index("gene")
    import textwrap
    blocks = []
    for g, lab in zip(GENES, GLAB):
        pos = al.loc[g, "loss_positions"].replace("_", " ").replace(";", ", ")
        blocks.append(f"{lab}: {int(al.loc[g, 'dollo_losses'])}\n" + textwrap.fill(pos, 34, initial_indent="  ", subsequent_indent="  "))
    fig.text(0.735, (top + bot) / 2, "Dollo losses (all datasets)\n\n" + "\n".join(blocks), fontsize=4.9, va="center",
             family="DejaVu Sans", linespacing=1.25)
    leg = [Patch(color="#1f4e79", label="present"), Patch(facecolor="#f2f2f2", edgecolor="#bbbbbb", label="absent (scored)"),
           Patch(facecolor="white", edgecolor="#bbbbbb", label="? unknown / not scored")]
    axm.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=6, frameon=False)
    FIG.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig4_loss_mapping.{ext}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
