#!/usr/bin/env python3
"""
Audit step 11 (review item 1): trace the POLE1 and CTF18 orthogroup members reported for Dermatophagoides
pteronyssinus by Greenhalgh et al. 2020 (OrthoFinder; genes g2963.t1 and g2828.t1 of assembly ASM190122v2,
GCA_001901225.2) back to that assembly.

  1. tblastn of human POLE1 (three segments), POLE4 and CTF18-RFC seeds plus Galendromus/Varroa/Ixodes
     orthologs against ASM190122v2;
  2. every locus (5-kb bin) is translated and re-assigned by DIAMOND against human seeds with paralog decoys,
     the chelicerate ortholog sets and the full Ixodes scapularis proteome (label "other" = no replisome family);
  3. scaffolds carrying a POLE1- or CTF18-assigned locus are characterised: length, GC, blastn coverage in the
     current D. pteronyssinus assembly (GCF_027571235.1) and in the D. farinae assembly (GCF_024713945.1).
Outputs: audit/results/a11_dpt2017_loci.tsv, audit/results/a11_dpt2017_scaffolds.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, genome_db, proteome_path, SEEDS, DATA

W = WORK / "a11"
W.mkdir(parents=True, exist_ok=True)
ASM = WORK / "dl" / "dpt2017" / "ncbi_dataset" / "data" / "GCA_001901225.2" / "GCA_001901225.2_ASM190122v2_genomic.fna"
TARGETS = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8"]


def build_refs():
    items = [(f"{k.split('|')[0]}|human", v) for k, v in read_fasta(SEEDS).items()]
    for f in sorted((DATA / "hmms").glob("*_chelicerate.faa")):
        g = f.name.replace("_chelicerate.faa", "")
        items += [(f"{g}|{k}", v) for k, v in read_fasta(f).items()]
    items += [(f"other|Isc_{k}", v) for k, v in read_fasta(proteome_path("Isc_sca")).items()]
    write_fasta(W / "ref_classify_full.faa", items)
    run(f"{NICE} diamond makedb --in {W/'ref_classify_full.faa'} -d {W/'ref_classify_full'} --quiet")


def queries():
    s = read_fasta(SEEDS)
    items = [(k, v) for k, v in s.items() if k.split("|")[0] in TARGETS]
    for g in ["POLE1", "CTF18", "DCC1", "CTF8", "POLE4"]:
        for k, v in read_fasta(DATA / "hmms" / f"{g}_chelicerate.faa").items():
            if any(t in k for t in ("Isc_sca", "Vde_des", "Goc_occ")):
                items.append((f"{g}|{k}", v))
    write_fasta(W / "q_dpt2017.faa", items)


def classify(seq, tag):
    fq, cls = W / f"tmp_{tag}.faa", W / f"tmp_{tag}.tsv"
    write_fasta(fq, [("q", seq)])
    run(f"{NICE} diamond blastp -q {fq} -d {W/'ref_classify_full'} --ultra-sensitive -e 10 -k 25 "
        f"--threads {THREADS} --quiet --outfmt 6 sseqid bitscore pident -o {cls}")
    if not cls.stat().st_size:
        return "none", 0.0, "", 0.0, 0.0
    h = pd.read_csv(cls, sep="\t", header=None, names=["s", "bits", "pid"])
    h["fam"] = h.s.str.split("|").str[0].str.replace(r"_(Ncat|Cnoncat|CysBtail|Ctail)$", "", regex=True)
    h = h.sort_values(["bits", "fam"], ascending=[False, True])
    lab = h[h.fam != "other"]
    best_lab = lab.iloc[0] if len(lab) else None
    best_other = h[h.fam == "other"].iloc[0] if (h.fam == "other").any() else None
    if best_lab is None or (best_other is not None and best_other.bits > best_lab.bits + 5):
        return "other", float(best_other.bits), best_other.s, float(best_other.pid), \
            float(best_lab.bits) if best_lab is not None else 0.0
    runner = lab[lab.fam != best_lab.fam]
    return best_lab.fam, float(best_lab.bits), best_lab.s, float(best_lab.pid), \
        float(runner.iloc[0].bits) if len(runner) else 0.0


def gc(s):
    s = s.upper()
    n = len(s) - s.count("N")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def blastn_cov(fa, db, tag):
    out = W / f"bn_{tag}.tsv"
    run(f"{NICE} blastn -query {fa} -db {db} -evalue 1e-20 -max_target_seqs 50 -num_threads {THREADS} "
        f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {out}")
    if not out.stat().st_size:
        return {}
    h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs".split())
    res = {}
    for q, g in h.groupby("q"):
        cov = set()
        for a, b in zip(g.qs, g.qe):
            cov.update(range(min(a, b), max(a, b) + 1))
        top = g.groupby("s").len.sum().sort_values(ascending=False)
        wid = (g.pid * g.len).sum() / g.len.sum()
        res[q] = (len(cov), wid, ";".join(top.index[:4]))
    return res


def main():
    if not (W / "ref_classify_full.dmnd").exists():
        build_refs()
    queries()
    db = W / "dpt2017"
    if not Path(str(db) + ".nsq").exists():
        run(f"{NICE} makeblastdb -in {ASM} -dbtype nucl -out {db} -parse_seqids")
    tbn = W / "tbn_dpt2017.tsv"
    if not tbn.exists():
        run(f"{NICE} tblastn -query {W/'q_dpt2017.faa'} -db {db} -evalue 1e-3 -seg no -num_threads {THREADS} "
            f"-max_target_seqs 20 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {tbn}")
    h = pd.read_csv(tbn, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
    h["gene"] = h.q.str.split("|").str[0]
    h["s"] = h.s.str.replace("gb|", "", regex=False).str.strip("|")
    h["sseq"] = h.sseq.str.replace("-", "").str.replace("*", "")
    h["bin"] = h.s + ":" + (h[["ss", "se"]].min(axis=1) // 5000).astype(str)
    rows = []
    for i, (b, grp) in enumerate(h.sort_values("bs", ascending=False).groupby("bin", sort=False)):
        top = grp.iloc[0]
        fam, bits, hit, pid, runner = classify(top.sseq, i)
        rows.append(dict(locus=b, scaffold=top.s, start=int(min(top.ss, top.se)), end=int(max(top.ss, top.se)),
                         best_query=top.q, query_gene=top.gene, tblastn_bits=top.bs, tblastn_evalue=top.ev,
                         aln_len=top.len, assigned_to=fam, assign_bits=bits, assign_hit=hit, assign_pident=pid,
                         best_other_family_bits=runner, translated=top.sseq))
    loci = pd.DataFrame(rows).sort_values("tblastn_bits", ascending=False)
    # scaffolds that carry a POLE1/CTF18-assigned locus, plus all POLE1-query loci >= 100 bits
    keep = loci[(loci.assigned_to.isin(["POLE1", "CTF18", "DCC1", "CTF8", "POLE4"])) |
                ((loci.query_gene.str.startswith("POLE1")) & (loci.tblastn_bits >= 100))].scaffold.unique()
    g = read_fasta(ASM)
    asm_gc = sum(len(v) * gc(v) for v in g.values()) / sum(len(v) for v in g.values())
    fa = W / "dpt2017_candidate_scaffolds.fna"
    write_fasta(fa, [(s, g[s]) for s in keep])
    cur = blastn_cov(fa, genome_db("Dpt_pte"), "curDpt")
    dfa = blastn_cov(fa, genome_db("Dfa_far"), "Dfa")
    srows = []
    for s in keep:
        c1, c2 = cur.get(s, (0, float("nan"), "")), dfa.get(s, (0, float("nan"), ""))
        srows.append(dict(scaffold=s, length=len(g[s]), gc=round(gc(g[s]), 4), assembly_gc=round(asm_gc, 4),
                          loci=";".join(f"{r.assigned_to}:{r.start}-{r.end}" for r in loci[loci.scaffold == s].itertuples()
                                        if r.assigned_to in ("POLE1", "CTF18", "DCC1", "CTF8", "POLE4", "RFC1", "POLA1", "POLD1", "REV3L")),
                          cov_in_current_Dpt_bp=c1[0], frac_in_current_Dpt=round(c1[0] / len(g[s]), 4),
                          pident_current_Dpt=round(c1[1], 2), cov_in_Dfa_bp=c2[0], frac_in_Dfa=round(c2[0] / len(g[s]), 4),
                          pident_Dfa=round(c2[1], 2), Dfa_scaffolds=c2[2]))
    sc = pd.DataFrame(srows)
    # identity of each POLE1-assigned locus to the foreign D. farinae POLE1 annotation (XP_075591225.1)
    p = read_fasta(proteome_path("Dfa_far"))
    k = [x for x in p if x.startswith("XP_075591225")][0]
    write_fasta(W / "dfa_foreign_pole1.faa", [(k, p[k])])
    ids = []
    for r in loci[loci.assigned_to == "POLE1"].itertuples():
        write_fasta(W / "tmp_l.faa", [("l", r.translated)])
        o = subprocess_out(f"blastp -query {W/'tmp_l.faa'} -subject {W/'dfa_foreign_pole1.faa'} -outfmt '6 pident length bitscore' -max_hsps 1")
        ids.append(o.split("\t")[0] + "% over " + o.split("\t")[1] + " aa" if o else "no hit")
    loci["identity_to_Dfa_XP_075591225"] = ""
    loci.loc[loci.assigned_to == "POLE1", "identity_to_Dfa_XP_075591225"] = ids
    loci.drop(columns=["translated"]).to_csv(OUT / "a11_dpt2017_loci.tsv", sep="\t", index=False)
    sc.to_csv(OUT / "a11_dpt2017_scaffolds.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(loci.drop(columns=["translated", "assign_hit"]).head(25).to_string(index=False))
    print(sc.to_string(index=False))


def subprocess_out(cmd):
    import subprocess
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip().split("\n")[0]


if __name__ == "__main__":
    main()
