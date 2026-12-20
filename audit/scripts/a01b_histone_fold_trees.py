#!/usr/bin/env python3
"""
Audit test 1b: maximum-likelihood placement of the acariform POLE3 calls and of the spider-mite
(Tetranychoidea) histone-fold candidates among POLE3 vs NFYB/DR1 (H2B-like) and
POLE4/CHRAC15 vs NFYC/DRAP1 (H2A-like) orthologs. Uses the trimmed orthologs written by a01.
IQ-TREE 3 (LG+G4, 1000 ultrafast bootstraps). Outputs: audit/results/a01b_tree_placements.tsv
"""
import sys
from pathlib import Path

import pandas as pd
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, proteome_path

W = WORK / "a01"
TETRA = ["Tur_urt", "Tev_eva", "Pcr_cit", "Bob_obo"]


def main(only=None):
    orth = pd.read_csv(OUT / "a01_trimmed_orthologs.tsv", sep="\t")
    summ = pd.read_csv(OUT / "a01_profile_assignment_summary.tsv", sep="\t")
    cache = {}

    def seq(sid, hid, a=None, b=None):
        if sid not in cache:
            cache[sid] = read_fasta(proteome_path(sid))
        s = cache[sid][hid]
        return s[a - 1:b] if a else s

    # spider-mite candidates = best hits to the target profiles, given only to the tree of their own fold type
    # (POLE3 is NF-YB/H2B-like; POLE4 and CHRAC15 are NF-YC/H2A-like). An out-of-family sequence in a tree
    # attaches to whichever clade is least distant, which says nothing about its identity.
    def candidates(targets):
        c = set()
        for sid in TETRA:
            d = summ[(summ.short_id == sid) & (summ.target.isin(targets)) & summ.top_seq.notna()]
            c.update((sid, h) for h in d.top_seq.unique())
        return c
    trees = (("POLE3_vs_NFYB_DR1", ["POLE3", "NFYB", "DR1"], ["POLE3"]),
             ("POLE4_CHRAC15_vs_NFYC_DRAP1", ["POLE4", "CHRAC15", "NFYC", "DRAP1"], ["POLE4", "CHRAC15"]))
    if only:
        trees = [t for t in trees if t[0] == only]
    rows = []
    for name, genes, targets in trees:
        cand = candidates(targets)
        items, labels = [], {}
        for _, r in orth[orth.gene.isin(genes)].iterrows():
            k = f"{r.gene}__{r.short_id}__{r.hit_id}"
            items.append((k, seq(r.short_id, r.hit_id, int(r.trim_start), int(r.trim_end))))
        known = {(r.short_id, r.hit_id) for _, r in orth[orth.gene.isin(genes)].iterrows()}
        for sid, hid in sorted(cand):
            if (sid, hid) not in known:
                items.append((f"CAND__{sid}__{hid}", seq(sid, hid)))
        faa, aln = W / f"tree_{name}.faa", W / f"tree_{name}.aln"
        tf = W / f"tree_{name}.treefile"
        write_fasta(faa, items)
        if not (tf.exists() and aln.exists() and tf.stat().st_mtime > aln.stat().st_mtime
                and set(read_fasta(aln)) == {k for k, _ in items}):
            run(f"{NICE} mafft --localpair --maxiterate 1000 --thread {THREADS} --quiet {faa} > {aln}")
            run(f"{NICE} iqtree3 -s {aln} -m LG+G4 -B 1000 -T 1 --prefix {W/('tree_'+name)} -redo -quiet")
        t = Phylo.read(tf, "newick")
        t.root_at_midpoint()                      # unrooted ML tree: use a midpoint root for clade summaries
        # report, for every acariform sequence and every candidate, the label composition of its
        # smallest enclosing clade that contains >=3 labelled (non-acariform) sequences
        tips = t.get_terminals()
        acari_sids = set(pd.read_csv(OUT / "a01_trimmed_orthologs.tsv", sep="\t").query("group=='Acariformes'").short_id)
        for tip in tips:
            g, sid, hid = tip.name.split("__", 2)
            if not (g == "CAND" or sid in acari_sids):
                continue
            path = t.get_path(tip)
            for node in reversed(path[:-1]):
                labs = [x.name.split("__")[0] for x in node.get_terminals()
                        if x.name.split("__")[1] not in acari_sids and not x.name.startswith("CAND")]
                if len(labs) >= 3:
                    comp = pd.Series(labs).value_counts()
                    rows.append(dict(tree=name, seq=tip.name, label=g, short_id=sid,
                                     nearest_clade_majority=comp.index[0], majority_frac=round(comp.iloc[0] / comp.sum(), 2),
                                     clade_composition=";".join(f"{k}:{v}" for k, v in comp.items()),
                                     ufboot=node.confidence))
                    break
    df = pd.DataFrame(rows)
    out = OUT / "a01b_tree_placements.tsv"
    if only and out.exists():                     # merge with the other tree's rows
        old = pd.read_csv(out, sep="\t")
        df = pd.concat([old[old.tree != only], df])
    df.to_csv(out, sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
