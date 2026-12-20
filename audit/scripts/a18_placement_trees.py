#!/usr/bin/env python3
"""
Audit step 18 (review items 1, 2 and 8): phylogenetic placement.

  A. POLE2 in the MetaInvert oribatid assemblies (Collins et al. 2023 list POLE2 as missing in all oribatids):
     tblastn of the trimmed acariform POLE2 queries (a01) and human/chelicerate POLD2 and POLA2 against
     Nothrus palustris GCA_034697745.1 and Platynothrus peltifer GCA_034698185.1, with the a13 re-assignment.
  B. B-subunit tree: POLE2, POLD2 and POLA2 from human and the control chelicerates, every acariform POLE2
     ortholog (proteomes, a01) and every genome-only acariform POLE2 locus >= 150 aa (a13 and part A).
  C. POLE1 catalytic-half tree: human and chelicerate POLE1, the foreign D. farinae XP_075591225.1, the two
     POLE1 models of the 2017 D. pteronyssinus assembly (XP_027202875.1, XP_027200348.1), POLE1 of a gregarine,
     two apicomplexans, Perkinsus, a ciliate, two fungi and Dictyostelium; human POLD1 and POLA1 as outgroup.
  Trees: MAFFT (--auto), columns with >= 50% residues, IQ-TREE 3 LG+G4, 1,000 ultrafast bootstraps, single thread.
Outputs: audit/results/a18_*.tsv, audit/results/trees/*.treefile
"""
import sys
from pathlib import Path

import pandas as pd
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, DATA, read_fasta, write_fasta, run, proteome_path, census, SEEDS
import a13_genome_scan_unified as a13

W = WORK / "a18"
W.mkdir(parents=True, exist_ok=True)
TREES = OUT / "trees"
TREES.mkdir(exist_ok=True)
DL = WORK / "dl"
CTRL = ["Isc_sca", "Vde_des", "Goc_occ", "Pte_tep", "Lru_rup", "Csc_sco", "Ttr_tri", "Pju_jud"]
REFS = {"Gni": "Gregarina", "Cpa": "Cryptosporidium", "Tgo": "Toxoplasma", "Pma": "Perkinsus", "Tth": "Tetrahymena",
        "Sce": "Saccharomyces", "Afu": "Aspergillus", "Ddi": "Dictyostelium"}


def seeds():
    return {k.split("|")[0]: v for k, v in read_fasta(SEEDS).items()}


def part_a():
    s = seeds()
    q = [(f"POLE2|acari_{k}", v) for k, v in read_fasta(WORK / "a01" / "q_acari_POLE2.faa").items()]
    q += [("POLD2|HUMAN", s["POLD2"]), ("POLA2|HUMAN", s["POLA2"])]
    write_fasta(W / "q_pole2.faa", q)
    rows = []
    for sid, f in (("Npa_metainvert", next((DL / "genomes").glob("Npa_mi_*.fna"))),
                   ("Ppe_metainvert", next((DL / "genomes").glob("Ppe_mi_*.fna")))):
        db = W / f"db_{sid}"
        if not Path(str(db) + ".nsq").exists() and not Path(str(db) + ".00.nsq").exists():
            run(f"{NICE} makeblastdb -in {f} -dbtype nucl -out {db} -parse_seqids > /dev/null")
        out = W / f"tbn_{sid}.tsv"
        if not out.exists():
            run(f"{NICE} tblastn -query {W/'q_pole2.faa'} -db {db} -evalue 1e-3 -seg no -num_threads {THREADS} "
                f"-max_target_seqs 20 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {out}")
        h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
        h["sseq"] = h.sseq.str.replace("-", "").str.replace("*", "")
        h["bin"] = h.s.astype(str) + ":" + (h[["ss", "se"]].min(axis=1) // 5000).astype(str)
        tops = h.sort_values("bs", ascending=False).groupby("bin", sort=False).head(1)
        cls = a13.classify_many([(f"{sid}__{b}", x) for b, x in zip(tops.bin, tops.sseq)], f"a18_{sid}")
        for t in tops.itertuples():
            fam, bits, hit, pid, rfam, rbits = cls.get(f"{sid}__{t.bin}", ("none", 0, "", 0, "", 0))
            rows.append(dict(assembly=sid, locus=t.bin, best_query=t.q, tblastn_bits=t.bs, tblastn_evalue=t.ev,
                             aln_len=t.len, assigned_family=fam, assign_bits=bits, runner_family=rfam,
                             runner_bits=rbits, translated=t.sseq))
    d = pd.DataFrame(rows)
    d.drop(columns=["translated"]).to_csv(OUT / "a18_metainvert_pole2_loci.tsv", sep="\t", index=False)
    print(d.drop(columns=["translated"]).head(12).to_string(index=False))
    return d


def tree(name, items, outgroup_prefix):
    fa, aln, trim = W / f"{name}.faa", W / f"{name}.aln", W / f"{name}.trim.aln"
    write_fasta(fa, items)
    run(f"{NICE} mafft --auto --thread {THREADS} --quiet {fa} > {aln}")
    a = read_fasta(aln)
    L = len(next(iter(a.values())))
    cols = [i for i in range(L) if sum(v[i] != "-" for v in a.values()) >= 0.5 * len(a)]
    write_fasta(trim, [(k, "".join(v[i] for i in cols)) for k, v in a.items()])
    run(f"{NICE} iqtree3 -s {trim} -m LG+G4 -B 1000 -T 1 --prefix {W/name} -redo -quiet")
    t = Phylo.read(W / f"{name}.treefile", "newick")
    og = [x for x in t.get_terminals() if x.name.startswith(outgroup_prefix)]
    t.root_with_outgroup(og if len(og) > 1 else og[0])
    Phylo.write(t, TREES / f"{name}.treefile", "newick")
    return t, len(cols)


def clade_report(t, label_prefix, members_test):
    """Smallest clade containing every sequence whose name starts with label_prefix, its support and members."""
    tips = [x for x in t.get_terminals() if x.name.startswith(label_prefix)]
    ca = t.common_ancestor(tips)
    inside = [x.name for x in ca.get_terminals()]
    return dict(clade=label_prefix, n_tips=len(inside), ufboot=ca.confidence,
                other_labels_inside=";".join(sorted(set(n.split("__")[0] for n in inside) - {label_prefix.rstrip("_")})),
                tested_inside=";".join(n for n in inside if any(n.startswith(m) for m in members_test)))


def part_b(metainvert):
    cen = census()
    s = seeds()
    items = [(f"{g}__HUMAN", s[g]) for g in ("POLE2", "POLD2", "POLA2")]
    for sid in CTRL:
        prot = read_fasta(proteome_path(sid))
        for g in ("POLE2", "POLD2", "POLA2"):
            c = cen[(cen.short_id == sid) & (cen.gene == g) & cen.present]
            if len(c):
                items.append((f"{g}__{sid}", prot[c.hit_id.iloc[0]]))
    tr = pd.read_csv(OUT / "a01_trimmed_orthologs.tsv", sep="\t")
    for r in tr[tr.gene == "POLE2"].itertuples():
        seq = read_fasta(proteome_path(r.short_id))[r.hit_id][r.trim_start - 1:r.trim_end]
        items.append((f"acariPOLE2cand__{r.short_id}_{r.hit_id}", seq))
    loci = pd.read_csv(OUT / "a13_genome_loci.tsv", sep="\t")
    g13 = loci[(loci.assigned_gene == "POLE2") & loci.passes & (loci.aln_len >= 150)]
    have = set(tr[tr.gene == "POLE2"].short_id)
    g13 = g13[~g13.genome.isin(have)].sort_values("tblastn_bits", ascending=False).drop_duplicates("genome")
    for r in g13.itertuples():
        seq = r_translate(r)
        if seq:
            items.append((f"acariPOLE2cand__{r.genome}_genome", seq))
    for r in metainvert[(metainvert.assigned_family == "POLE2") & (metainvert.aln_len >= 150)].drop_duplicates("assembly").itertuples():
        items.append((f"acariPOLE2cand__{r.assembly}_genome", r.translated))
    t, ncol = tree("Bsubunit_POLE2_POLD2_POLA2", items, "POLA2__")
    rows = []
    pole2 = [x for x in t.get_terminals() if x.name.startswith("POLE2__")]
    cands = [x for x in t.get_terminals() if x.name.startswith("acariPOLE2cand__")]
    ca = t.common_ancestor(pole2 + cands)
    inside = [x.name for x in ca.get_terminals()]
    rows.append(dict(tree="B-subunits", alignment_columns=ncol, clade="POLE2 controls + acariform candidates",
                     n_tips=len(inside), ufboot=ca.confidence,
                     paralogs_inside=";".join(n for n in inside if n.startswith(("POLD2", "POLA2"))),
                     candidates_outside=";".join(x.name for x in cands if x.name not in inside),
                     n_candidates=len(cands)))
    caD = t.common_ancestor([x for x in t.get_terminals() if x.name.startswith("POLD2__")])
    rows.append(dict(tree="B-subunits", alignment_columns=ncol, clade="POLD2", n_tips=len(caD.get_terminals()),
                     ufboot=caD.confidence, paralogs_inside=";".join(x.name for x in caD.get_terminals()
                                                                     if not x.name.startswith("POLD2"))))
    return rows


def r_translate(r):
    tb = WORK / "a13" / f"tbn_{r.genome}.tsv"
    h = pd.read_csv(tb, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
    h["s"] = h.s.astype(str).str.replace(r"^(gb|ref|emb|dbj)\|", "", regex=True).str.strip("|")
    h = h[(h.s == r.scaffold) & (h[["ss", "se"]].min(axis=1) // 5000 == int(r.bin.split(":")[-1]))]
    if not len(h):
        return ""
    return h.sort_values("bs", ascending=False).sseq.iloc[0].replace("-", "").replace("*", "")


def part_c():
    s = seeds()
    items = [("POLE1__HUMAN", s["POLE1"][:1250]), ("OUT_POLD1__HUMAN", s["POLD1"]), ("OUT_POLA1__HUMAN", s["POLA1"])]
    cel = read_fasta(DATA / "hmms" / "POLE1_chelicerate.faa")
    for k, v in cel.items():
        if k[:7] in CTRL:
            items.append((f"POLE1__{k[:7]}", v[:1300]))
    dfa = read_fasta(proteome_path("Dfa_far"))
    k = [x for x in dfa if x.startswith("XP_075591225")][0]
    items.append(("FOREIGN__Dfa_XP_075591225.1", dfa[k]))
    ens = read_fasta(next((DL / "ens2017").glob("*.pep.all.fa")))
    for x in ("XP_027202875.1", "XP_027200348.1"):
        items.append((f"FOREIGN__Dpt2017_{x}", ens[x]))
    # POLE1 of the reference eukaryotes: best DIAMOND hit of the human catalytic half that is reciprocal
    write_fasta(W / "hs_pole1_ncat.faa", [("POLE1_Ncat", s["POLE1_Ncat"])])
    write_fasta(W / "hs_polB.faa", [(g, s[g]) for g in ("POLE1", "POLD1", "POLA1", "REV3L")])
    run(f"{NICE} diamond makedb --in {W/'hs_polB.faa'} -d {W/'hs_polB'} --quiet")
    rows = []
    for sid, nm in REFS.items():
        f = next(DL.glob(f"prot_{sid}_*.faa"))
        db = W / f"ref_{sid}"
        run(f"{NICE} diamond makedb --in {f} -d {db} --quiet")
        out = W / f"pole1_in_{sid}.tsv"
        run(f"{NICE} diamond blastp -q {W/'hs_pole1_ncat.faa'} -d {db} --sensitive -e 1e-10 -k 5 --threads {THREADS} "
            f"--quiet --outfmt 6 qseqid sseqid pident length bitscore -o {out}")
        if not out.stat().st_size:
            continue
        h = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "pid", "len", "bits"])
        prot = read_fasta(f)
        for cand in h.s:
            write_fasta(W / "tmp_rev.faa", [("c", prot[cand])])
            run(f"{NICE} diamond blastp -q {W/'tmp_rev.faa'} -d {W/'hs_polB'} --sensitive -e 1e-5 -k 1 --threads {THREADS} "
                f"--quiet --outfmt 6 qseqid sseqid bitscore -o {W/'tmp_rev.tsv'}")
            rev = open(W / "tmp_rev.tsv").read().split()
            if rev and rev[1] == "POLE1":
                items.append((f"REF__{nm}_{cand}", prot[cand][:1400]))
                rows.append(dict(reference=nm, protein=cand))
                break
    t, ncol = tree("POLE1_catalytic_placement", items, "OUT_")
    res = []
    for leaf in [x for x in t.get_terminals() if x.name.startswith("FOREIGN__")]:
        path = t.get_path(leaf)
        sister = None
        for node in reversed(path[:-1]):
            sis = [x.name for x in node.get_terminals() if not x.name.startswith("FOREIGN__")]
            if sis:
                sister = (sis, node.confidence)
                break
        res.append(dict(tree="POLE1 catalytic half", alignment_columns=ncol, foreign_sequence=leaf.name,
                        nearest_non_foreign_tips=";".join(sorted(sister[0]))[:300] if sister else "",
                        node_ufboot=sister[1] if sister else None))
    pd.DataFrame(rows).to_csv(OUT / "a18_reference_pole1_proteins.tsv", sep="\t", index=False)
    return res


def main():
    mi = part_a()
    rows = part_b(mi)
    rows += part_c()
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "a18_tree_placements.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(d.to_string(index=False))


if __name__ == "__main__":
    main()
