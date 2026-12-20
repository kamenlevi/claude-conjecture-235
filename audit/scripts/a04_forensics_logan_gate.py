#!/usr/bin/env python3
"""
Audit test 4: forensics.
  A. Logan contig hits (original scripts/09): remove human/mammalian-host contamination
     (best hit = human sequence at >=80% amino-acid identity), add a completeness gate based on
     conserved single-copy controls, and re-call presence/absence per run.
  B. Blomia POLE1 CysB-tail contigs (SRR13742047_17233, SRR13742048_201313): nucleotide and
     translated search of the B. tropicalis chromosome assembly; presence in the four Blomia DNA
     Logan assemblies.
  C. Tick "CTF8" RefSeqs XP_029848686.2 / XP_037513786.1 versus human CHTF8 (P0CG13) and DERPC
     (P0CG12); which part the Hypochthonius / Demodex contigs match.
  D. D. farinae XP_075591225.1 (POLE1_Ncat): composition and gene content of contig NW_027461524.1.
Outputs: audit/results/a04_*.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, DATA, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, genome_db, proteome_path

W = WORK / "a04"
W.mkdir(parents=True, exist_ok=True)
LF = RES / "logan_forensics"
GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1",
         "CTF8", "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1"]
CONTROLS = {"POLD1": 100, "POLA1": 100, "MCM2": 100, "PSF1": 60}
LOST = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8"]


FUSED_CTF8 = ("Isc_sca_XP_029848686.2", "Rsa_san_XP_037513786.1")   # tick DERPC-CTF8 fusions


def contig_calls(hits_path):
    """Per-contig family assignment with the original scripts/09 rule (best >=40 bits, E<=1e-4, 5-bit margin
    over a competing family), plus contamination / DERPC flags."""
    best, sec, ctf8_subj = {}, {}, {}
    for line in open(hits_path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        cid, subj = p[0], p[1]
        gene = subj.split("|")[0]
        pid, ev, bs = float(p[2]), float(p[4]), float(p[5])
        if gene == "CTF8" and bs >= 40:
            ctf8_subj.setdefault(cid, set()).add(subj.split("|", 1)[1])
        if cid not in best or bs > best[cid][1]:
            if cid in best and best[cid][0] != gene:
                sec[cid] = best[cid]
            best[cid] = (gene, bs, ev, pid, subj)
        elif gene != best[cid][0] and (cid not in sec or bs > sec[cid][1]):
            sec[cid] = (gene, bs, ev, pid, subj)
    rows = []
    for cid, (gene, bs, ev, pid, subj) in best.items():
        if gene not in GENES or bs < 40 or ev > 1e-4:
            continue
        s2 = sec.get(cid)
        if s2 is not None and not (gene.startswith("POLE1_") and s2[0].startswith("POLE1_")) and bs - s2[1] < 5:
            continue
        human = ("HUMAN" in subj) and pid >= 80
        derpc = gene == "CTF8" and ctf8_subj.get(cid, set()) and all(x in FUSED_CTF8 for x in ctf8_subj[cid])
        rows.append(dict(contig=cid, gene=gene, bitscore=bs, pident=pid, subject=subj,
                         human_like=human, derpc_only=bool(derpc)))
    return pd.DataFrame(rows)


def part_a():
    summ = pd.read_csv(RES / "09_logan_blomia_and_basal_summary.tsv", sep="\t")
    rows, removed = [], []
    for _, s in summ.iterrows():
        f = next(LF.glob(f"{s.label}_*_hits.tsv"))
        d = contig_calls(f)
        removed.append(d[(d.human_like | d.derpc_only) & d.gene.isin(LOST)].assign(label=s.label))
        clean = d[~d.human_like & ~d.derpc_only]
        row = dict(label=s.label, run=s.run, species=s.species, clade=s.clade, modality=s.modality)
        for g in GENES:
            row[f"orig_{g}"] = s[g]
            row[g] = float(clean[clean.gene == g].bitscore.max()) if (clean.gene == g).any() else 0.0
        row["controls_passed"] = int(sum(row[g] >= thr for g, thr in CONTROLS.items()))
        row["informative_for_absence"] = row["controls_passed"] >= 3
        for g in LOST + ["POLE2"]:
            row[f"{g}_call"] = ("present" if row[g] >= 50 else ("absent" if row["informative_for_absence"] else "uninformative"))
        rows.append(row)
    out = pd.DataFrame(rows)
    # sanity: unfiltered recomputation must equal the published table
    out.to_csv(OUT / "a04_logan_decontaminated_gated.tsv", sep="\t", index=False)
    rem = pd.concat(removed)
    rem.to_csv(OUT / "a04_logan_removed_hits.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    show = ["label", "controls_passed", "informative_for_absence"] + [f"{g}_call" for g in LOST + ["POLE2"]]
    print(out[show].to_string(index=False))
    print("\nRemoved lost-gene contigs (human-like >=80% aa identity, or tick DERPC-only 'CTF8' hits):")
    print(rem.groupby(["label", "gene", "human_like", "derpc_only"]).bitscore.agg(["size", "max"]).to_string())
    # remaining lost-gene hits in acariform runs, with depth/GC from the matched-contig files
    keep = []
    for _, s in summ.iterrows():
        if not str(s.clade).startswith(("Acariformes", "Blomia")):
            continue
        d = contig_calls(next(LF.glob(f"{s.label}_*_hits.tsv")))
        d = d[~d.human_like & ~d.derpc_only & d.gene.isin(LOST) & (d.bitscore >= 50)]
        mc = next(LF.glob(f"{s.label}_*_matched_contigs.tsv"), None)
        if mc is not None and len(d):
            m = pd.read_csv(mc, sep="\t")
            ctrl_depth = m[m.gene.isin(["POLD1", "POLA1"])].ka_depth.median()
            d = d.merge(m[["contig_id", "ka_depth", "gc_frac", "alen"]], left_on="contig", right_on="contig_id", how="left")
            d["depth_ratio_vs_POLD1_POLA1"] = d.ka_depth / ctrl_depth
        keep.append(d.assign(label=s.label))
    rem2 = pd.concat(keep)
    rem2.to_csv(OUT / "a04_logan_acari_lostgene_hits_after_filter.tsv", sep="\t", index=False)
    print("\nAcariform lost-gene contigs surviving the filters (>=50 bits):")
    cols = [c for c in ["label", "gene", "contig", "bitscore", "pident", "subject", "ka_depth",
                        "depth_ratio_vs_POLD1_POLA1", "gc_frac"] if c in rem2.columns]
    print(rem2[cols].sort_values(["label", "bitscore"], ascending=[True, False]).to_string(index=False))


def part_b():
    tail = read_fasta(LF / "forensic_mystery_contigs.fna")
    q = W / "blomia_tail_contigs.fna"
    write_fasta(q, [(k, v) for k, v in tail.items() if "Blomia" in k])
    pep = read_fasta(LF / "forensic_mystery_peptides.faa")
    qp = W / "blomia_tail_peptides.faa"
    write_fasta(qp, [(k, v) for k, v in pep.items() if "Blomia" in k or "Btr" in k] or list(pep.items())[:1])
    out1, out2 = W / "tail_blastn_vs_Btr_genome.tsv", W / "tail_tblastn_vs_Btr_genome.tsv"
    run(f"{NICE} blastn -task blastn -query {q} -db {genome_db('Btr_tro')} -evalue 1e-5 -outfmt "
        f"'6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {out1}")
    run(f"{NICE} tblastn -query {qp} -db {genome_db('Btr_tro')} -evalue 1e-3 -seg no -outfmt "
        f"'6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {out2}")
    rows = []
    for name, p in (("blastn_contigs_vs_genome", out1), ("tblastn_peptide_vs_genome", out2)):
        n = sum(1 for _ in open(p))
        rows.append(dict(test=name, n_hits=n, top=(open(p).readline().strip() if n else "")))
    summ = pd.read_csv(RES / "09_logan_blomia_and_basal_summary.tsv", sep="\t")
    for _, s in summ[summ.label.str.startswith("Btr_")].iterrows():
        rows.append(dict(test=f"Logan_{s.label}_{s.modality}_CysBtail_best_bits", n_hits=s.POLE1_CysBtail, top=""))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "a04_blomia_tail_checks.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    print("peptides used:", list(read_fasta(qp)))


def part_c():
    isc = read_fasta(DATA / "proteomes" / "Isc_sca_GCF_016920785.2.faa")["XP_029848686.2"]
    rsa = read_fasta(DATA / "proteomes" / "Rsa_san_GCF_013339695.2.faa")["XP_037513786.1"]
    refs = W / "ctf8_derpc_refs.faa"
    items = [("Isc_XP_029848686.2", isc), ("Rsa_XP_037513786.1", rsa)]
    for acc, nm in (("P0CG13", "HUMAN_CHTF8"), ("P0CG12", "HUMAN_DERPC"), ("P34473", "CELEG_YMH6")):
        fa = W / f"{acc}.fasta"
        if fa.exists():
            items.append((nm, list(read_fasta(fa).values())[0]))
    write_fasta(refs, items)
    o = W / "human_vs_tick.tsv"
    run(f"{NICE} blastp -query {refs} -subject {refs} -evalue 1e-3 -outfmt "
        f"'6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {o}")
    m = pd.read_csv(o, sep="\t", header=None, names="q s pid len qs qe ss se ev bs".split())
    m = m[(m.q != m.s) & m.s.str.startswith(("Isc", "Rsa")) & ~m.q.str.startswith(("Isc", "Rsa"))]
    print("Human CHTF8 / DERPC / C. elegans YMH6 mapped onto tick proteins:\n", m.to_string(index=False))
    m.to_csv(OUT / "a04_ctf8_derpc_tick_mapping.tsv", sep="\t", index=False)
    cont = read_fasta(LF / "forensic_mystery_contigs.fna")
    q = W / "ctf8_contigs.fna"
    write_fasta(q, [(k, v) for k, v in cont.items() if "CTF8" in k])
    o2 = W / "contigs_vs_refs.tsv"
    run(f"{NICE} blastx -query {q} -subject {refs} -evalue 1e-3 -outfmt "
        f"'6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {o2}")
    m2 = pd.read_csv(o2, sep="\t", header=None, names="q s pid len qs qe ss se ev bs".split()) if o2.stat().st_size else pd.DataFrame()
    print("Acariform 'CTF8' contigs (blastx) on tick / human references:\n", m2.to_string(index=False))
    m2.to_csv(OUT / "a04_ctf8_contigs_mapping.tsv", sep="\t", index=False)
    o3 = W / "hru_contig_vs_genome.tsv"
    write_fasta(W / "hru.fna", [(k, v) for k, v in cont.items() if "Hypochthonius" in k])
    run(f"{NICE} blastn -query {W/'hru.fna'} -db {genome_db('Hru_ruf')} -evalue 1e-10 -outfmt "
        f"'6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {o3}")
    print("Hypochthonius contig vs H. rufulus genome:\n", open(o3).read())


def part_d():
    g = read_fasta(DATA / "genomes" / "Dfa_far_GCF_024713945.1.fna")
    def gc(s):
        s = s.upper()
        at, gcn = s.count("A") + s.count("T"), s.count("G") + s.count("C")
        return gcn / (at + gcn) if at + gcn else float("nan")
    ctg = g.get("NW_027461524.1", "")
    tot = "".join(v for k, v in g.items() if k != "NW_027461524.1")
    prods = []
    for line in open(DATA / "gff" / "Dfa_far_GCF_024713945.1.gff"):
        p = line.split("\t")
        if len(p) > 8 and p[0] == "NW_027461524.1" and p[2] == "CDS" and "product=" in p[8]:
            prods.append(p[8].split("product=")[1].split(";")[0].strip())
    df = pd.DataFrame([dict(contig="NW_027461524.1", length=len(ctg), gc=round(gc(ctg), 4),
                            genome_rest_gc=round(gc(tot), 4), n_cds_products=len(set(prods)),
                            products="; ".join(sorted(set(prods))))])
    # (2) are the contig's proteins native? Compare each with its best hit in the sister species
    #     D. pteronyssinus, against the same statistic for 500 random D. farinae proteins.
    pids = set()
    for line in open(DATA / "gff" / "Dfa_far_GCF_024713945.1.gff"):
        q = line.split("\t")
        if len(q) > 8 and q[0] == "NW_027461524.1" and q[2] == "CDS" and "protein_id=" in q[8]:
            pids.add(q[8].split("protein_id=")[1].split(";")[0].strip())
    dfa = read_fasta(proteome_path("Dfa_far"))
    key = {k.split()[0]: k for k in dfa}
    W4 = WORK / "a04"
    import random
    random.seed(7)
    others = [k for k in key if k not in pids]
    rnd = random.sample(others, 500)
    write_fasta(W4 / "dfa_contig_q.faa", [(f"contig|{k}", dfa[key[k]]) for k in sorted(pids) if k in key] +
                [(f"random|{k}", dfa[key[k]]) for k in rnd])
    run(f"{NICE} diamond makedb --in {proteome_path('Dpt_pte')} -d {W4/'dpt.dmnd'} --quiet")
    run(f"{NICE} diamond blastp -q {W4/'dfa_contig_q.faa'} -d {W4/'dpt.dmnd'} --sensitive -e 1e-5 -k 1 "
        f"--threads {THREADS} --quiet --outfmt 6 qseqid sseqid pident length bitscore -o {W4/'dfa_contig_vs_dpt.tsv'}")
    h = pd.read_csv(W4 / "dfa_contig_vs_dpt.tsv", sep="\t", header=None, names=["q", "s", "pid", "len", "bits"])
    h["set"] = h.q.str.split("|").str[0]
    n_contig = sum(1 for k in pids if k in key)
    n_hit_contig = int((h.set == "contig").sum())
    rnd_pid = h[h.set == "random"].pid
    con_pid = h[h.set == "contig"].pid
    df["n_contig_proteins"] = n_contig
    df["contig_proteins_with_Dpt_hit"] = n_hit_contig
    df["contig_median_pid_to_Dpt"] = round(float(con_pid.median()), 1) if len(con_pid) else float("nan")
    df["random_Dfa_median_pid_to_Dpt"] = round(float(rnd_pid.median()), 1)
    df["random_Dfa_frac_with_Dpt_hit"] = round(len(rnd_pid) / 500, 3)
    df["random_Dfa_pid_5th_percentile"] = round(float(rnd_pid.quantile(0.05)), 1)
    # (3) raw WGS reads of an independent D. farinae sample (SRR3098964): POLE1 vs POLD1 read counts
    rc = pd.read_csv(OUT / "a03_rawread_counts_recomputed.tsv", sep="\t")
    r = rc[(rc.label == "Dfa_WGS") & (rc.version == "original")].iloc[0]
    df["SRR3098964_POLD1_reads"] = int(r.POLD1)
    df["SRR3098964_POLE1_reads"] = int(r.POLE1_all)
    h.to_csv(OUT / "a04_dfarinae_contig_vs_Dpt.tsv", sep="\t", index=False)
    df.to_csv(OUT / "a04_dfarinae_pole1_contig.tsv", sep="\t", index=False)
    print(df.drop(columns=["products"]).T.to_string())
    print(h[h.set == "contig"].to_string(index=False))


def part_e():
    """Every Blomia Logan contig that survives the filters with a lost-gene hit, and the best POLD1/POLA1/MCM2/PSF1
    contig of each Blomia run (positive controls), searched against the B. tropicalis genome (blastn, E<=1e-10)."""
    import glob
    surv = pd.read_csv(OUT / "a04_logan_acari_lostgene_hits_after_filter.tsv", sep="\t")
    surv = surv[surv.label.str.startswith("Btr_")]
    seqs, ctrl = {}, []
    for f in glob.glob(str(RES / "logan_forensics" / "Btr_*_matched_contigs.tsv")):
        m = pd.read_csv(f, sep="\t")
        seqs.update(dict(zip(m.contig_id, m.nt_seq)))
        c = m[m.gene.isin(["POLD1", "POLA1", "MCM2", "PSF1"])].sort_values("bitscore", ascending=False).groupby("gene").head(1)
        ctrl += [(f"control|{r.label}|{r.gene}|{r.contig_id}", r.nt_seq) for _, r in c.iterrows()]
    lost = [(f"lostgene|{r.label}|{r.gene}|{r.contig}", seqs[r.contig]) for _, r in surv.iterrows() if r.contig in seqs]
    W4 = WORK / "a04"
    write_fasta(W4 / "btr_logan_contigs.fna", lost + ctrl)
    run(f"{NICE} blastn -query {W4/'btr_logan_contigs.fna'} -db {genome_db('Btr_tro')} -evalue 1e-10 -max_target_seqs 5 "
        f"-num_threads {THREADS} -outfmt '6 qseqid sseqid pident length qlen evalue' -out {W4/'btr_logan_contigs_vs_genome.tsv'}")
    hits = {}
    for line in open(W4 / "btr_logan_contigs_vs_genome.tsv"):
        q, sseq, pid, ln, ql, ev = line.split("\t")
        if q not in hits or float(ln) > hits[q][2]:
            hits[q] = (sseq, float(pid), float(ln), int(ql))
    rows = []
    for k, _ in lost + ctrl:
        kind, label, gene, contig = k.split("|")
        h = hits.get(k)
        rows.append(dict(kind=kind, label=label, gene=gene, contig=contig, genome_hit=h[0] if h else "",
                         pident=h[1] if h else 0.0, aln_len=h[2] if h else 0, contig_len=h[3] if h else 0))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "a04_blomia_logan_contigs_vs_genome.tsv", sep="\t", index=False)
    print(df.groupby("kind").apply(lambda d: f"{(d.genome_hit != '').sum()}/{len(d)} hit the B. tropicalis genome").to_string())


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
