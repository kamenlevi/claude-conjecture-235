#!/usr/bin/env python3
"""
Audit step 13 (review items 2-4): one genome pipeline for every genome cell.

All 25 acariform assemblies (the 9 genome-only assemblies and the genomes behind all 16 annotated proteomes)
are searched with tblastn (E <= 1e-3, SEG off) using
  * lost-gene queries: human POLE1 (three segments), POLE4, CTF18, DCC1 and CTF8 plus five or six non-acariform
    chelicerate orthologs each (tick CTF8 proteins are excluded because they are DERPC-CTF8 fusions);
  * retained-gene queries: the trimmed acariform POLE2, POLE3 and CHRAC15 orthologs of a01;
  * control queries: human and Ixodes POLD1, POLA1, MCM2 and PSF1.
Hits are binned per 5 kb of each scaffold; the best HSP of each bin is translated and re-assigned by DIAMOND
(ultra-sensitive) against one reference set: human seeds with paralog decoys, the chelicerate ortholog sets,
the acariform and control histone-fold and B-subunit sets of a01, the DERPC and CTF8 parts of the tick fusions
as separate families, and the whole Ixodes scapularis proteome as "other" (e.g. proteasome Rpt subunits).
A gene is called present in a genome if a bin is assigned to it with tblastn E <= 1e-5, >= 40 bits and a
margin of >= 5 bits over the best other labelled family (the Ixodes background vetoes an assignment only when it
scores > 5 bits higher), and its best reference is not a human protein at >= 80% identity (human filter). POLE1 bins are further assigned to the segment they align to.
Outputs: audit/results/a13_genome_loci.tsv (every bin), audit/results/a13_genome_calls.tsv (best per gene).
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, genome_db, manifest, proteome_path, SEEDS, DATA

W = WORK / "a13"
W.mkdir(parents=True, exist_ok=True)
NEW = WORK / "dl" / "genomes"
MAN = manifest()
ACARI = [s for s in MAN.index if str(MAN.loc[s, "group"]).startswith("Acariformes")]
ACARI = list(dict.fromkeys(ACARI))
LOST = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8"]
RETAINED = ["POLE2", "POLE3", "CHRAC15"]
CONTROLS = ["POLD1", "POLA1", "MCM2", "PSF1"]
PICK = {"POLE1": ["Isc_sca", "Vde_des", "Goc_occ", "Pte_tep", "Lru_rup"],
        "POLE4": ["Isc_sca", "Vde_des", "Goc_occ", "Pte_tep", "Lru_rup", "Pju_jud"],
        "CTF18": ["Isc_sca", "Vde_des", "Goc_occ", "Pte_tep", "Lru_rup"],
        "DCC1": ["Isc_sca", "Vde_des", "Goc_occ", "Pte_tep", "Pju_jud"],
        "CTF8": ["Vde_des", "Goc_occ", "Pte_tep", "Pju_jud", "Csc_sco"],
        "POLD1": ["Isc_sca"], "POLA1": ["Isc_sca"], "MCM2": ["Isc_sca"], "PSF1": ["Isc_sca"]}
TICK_FUSIONS = ("Isc_sca", "Rsa_san", "Otu_tur")      # CTF8 RefSeq models that are DERPC-CTF8 fusions


def db_for(sid):
    old = genome_db(sid)
    if Path(str(old) + ".nsq").exists() or Path(str(old) + ".00.nsq").exists():
        return old
    fna = next(NEW.glob(f"{sid}_*.fna"))
    db = W / f"db_{sid}"
    if not (Path(str(db) + ".nsq").exists() or Path(str(db) + ".00.nsq").exists()):
        run(f"{NICE} makeblastdb -in {fna} -dbtype nucl -out {db} -parse_seqids > /dev/null")
    return db


def build_queries():
    s = read_fasta(SEEDS)
    items = [(f"{k.split('|')[0]}|HUMAN", v) for k, v in s.items() if k.split("|")[0] in LOST + CONTROLS]
    for g, sp in PICK.items():
        items += [(f"{g}|{k}", v) for k, v in read_fasta(DATA / "hmms" / f"{g}_chelicerate.faa").items() if k[:7] in sp]
    for g in RETAINED:
        items += [(f"{g}|acari_{k}", v) for k, v in read_fasta(WORK / "a01" / f"q_acari_{g}.faa").items()]
    write_fasta(W / "queries.faa", items)


def build_refs():
    items = [(f"{k.split('|')[0]}|human", v) for k, v in read_fasta(SEEDS).items()]
    for f in sorted((DATA / "hmms").glob("*_chelicerate.faa")):
        g = f.name.replace("_chelicerate.faa", "")
        for k, v in read_fasta(f).items():
            if g == "CTF8" and k.startswith(TICK_FUSIONS) and len(v) > 250:
                items += [(f"DERPC|{k}_1-232", v[:232]), (f"CTF8|{k}_233-end", v[232:])]
            else:
                items.append((f"{g}|{k}", v))
    items += [(f"{k.split('|')[0]}|a01_{k}", v) for k, v in read_fasta(WORK / "a01" / "ref_classify.faa").items()]
    # Ixodes background ("other"): drop proteins already present as labelled references (else they tie with
    # themselves and zero the assignment margin)
    labelled = {k.split("|", 1)[1].replace("a01_", "") for k, _ in items}
    labelled_ids = {x.split("Isc_sca_", 1)[1].split("_")[0] if "Isc_sca_" in x else x for x in labelled}
    labelled_seqs = {v for _, v in items}
    items += [(f"other|Isc_{k}", v) for k, v in read_fasta(proteome_path("Isc_sca")).items()
              if k not in labelled_ids and v not in labelled_seqs]
    write_fasta(W / "ref.faa", items)
    run(f"{NICE} diamond makedb --in {W/'ref.faa'} -d {W/'ref'} --quiet")
    seg = [(k.split("|")[0], v) for k, v in read_fasta(SEEDS).items() if k.split("|")[0] in LOST[:3]]
    write_fasta(W / "pole1_segments.faa", seg)
    run(f"{NICE} diamond makedb --in {W/'pole1_segments.faa'} -d {W/'pole1_segments'} --quiet")


def classify_many(seqs, tag):
    """seqs: list of (id, aa). Returns {id: (family, bits, hit, pident, runner_family, runner_bits)}."""
    fq, cls = W / f"cls_{tag}.faa", W / f"cls_{tag}.tsv"
    write_fasta(fq, seqs)
    run(f"{NICE} diamond blastp -q {fq} -d {W/'ref'} --ultra-sensitive -e 10 -k 50 --threads {THREADS} --quiet "
        f"--outfmt 6 qseqid sseqid bitscore pident -o {cls}")
    res = {}
    if not cls.stat().st_size:
        return res
    h = pd.read_csv(cls, sep="\t", header=None, names=["q", "s", "bits", "pid"])
    h["fam"] = h.s.str.split("|").str[0].str.replace(r"_(Ncat|Cnoncat|CysBtail|Ctail)$", "", regex=True)
    for q, g in h.groupby("q"):
        g = g.sort_values(["bits", "fam"], ascending=[False, True])
        fam_best = g.groupby("fam", sort=False).bits.max().sort_values(ascending=False)
        lab = fam_best.drop("other", errors="ignore")
        if len(lab) == 0 or ("other" in fam_best and fam_best["other"] > lab.iloc[0] + 5):
            top, runner = "other", (lab.index[0] if len(lab) else "")
            res[q] = ("other", float(fam_best["other"]), "", 0.0, runner, float(lab.iloc[0]) if len(lab) else 0.0)
        else:
            top = lab.index[0]
            row = g[g.fam == top].iloc[0]
            # the margin is measured against the best other labelled family; the Ixodes background ("other")
            # only vetoes an assignment when it scores > 5 bits higher (it contains isoforms of labelled genes)
            rest = lab.drop(top)
            res[q] = (top, float(lab.iloc[0]), row.s, float(row.pid),
                      rest.index[0] if len(rest) else "", float(rest.iloc[0]) if len(rest) else 0.0)
    return res


def pole1_segment(seqs, tag):
    fq, out = W / f"seg_{tag}.faa", W / f"seg_{tag}.tsv"
    write_fasta(fq, seqs)
    run(f"{NICE} diamond blastp -q {fq} -d {W/'pole1_segments'} --ultra-sensitive -e 10 -k 3 --threads {THREADS} "
        f"--quiet --outfmt 6 qseqid sseqid bitscore -o {out}")
    if not out.stat().st_size:
        return {}
    h = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "bits"]).sort_values("bits", ascending=False)
    return h.groupby("q").s.first().to_dict()


def main():
    build_queries()
    if not (W / "ref.dmnd").exists():
        build_refs()
    rows = []
    for sid in ACARI:
        out = W / f"tbn_{sid}.tsv"
        if not out.exists() or out.stat().st_mtime < (W / "queries.faa").stat().st_mtime - 3600 * 24 * 365:
            if not out.exists():
                run(f"{NICE} tblastn -query {W/'queries.faa'} -db {db_for(sid)} -evalue 1e-3 -seg no -num_threads {THREADS} "
                    f"-max_target_seqs 20 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {out}")
        if out.stat().st_size == 0:
            continue
        h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
        h["qgene"] = h.q.str.split("|").str[0]
        h["s"] = h.s.astype(str).str.replace(r"^(gb|ref|emb|dbj)\|", "", regex=True).str.strip("|")
        h["sseq"] = h.sseq.str.replace("-", "").str.replace("*", "")
        h["bin"] = h.s + ":" + (h[["ss", "se"]].min(axis=1) // 5000).astype(str)
        tops = h.sort_values("bs", ascending=False).groupby("bin", sort=False).head(1)
        seqs = [(f"{sid}__{b}", sq) for b, sq in zip(tops.bin, tops.sseq) if len(sq) >= 15]
        cls = classify_many(seqs, sid)
        p1 = [(k, sq) for k, sq in seqs if cls.get(k, ("",))[0] == "POLE1"]
        segs = pole1_segment(p1, sid) if p1 else {}
        qgenes = h.groupby("bin").qgene.agg(lambda x: ",".join(sorted(set(x))))
        for t in tops.itertuples():
            k = f"{sid}__{t.bin}"
            fam, bits, hit, pid, rfam, rbits = cls.get(k, ("none", 0.0, "", 0.0, "", 0.0))
            gene = segs.get(k, "POLE1_Ncat") if fam == "POLE1" else fam
            rows.append(dict(genome=sid, accession=MAN.loc[sid, "accession"] if not isinstance(MAN.loc[sid, "accession"], pd.Series)
                             else MAN.loc[sid, "accession"].iloc[0], bin=t.bin, scaffold=t.s, start=int(min(t.ss, t.se)),
                             end=int(max(t.ss, t.se)), best_query=t.q, query_genes=qgenes[t.bin], tblastn_bits=t.bs,
                             tblastn_evalue=t.ev, aln_len=t.len, assigned_family=fam, assigned_gene=gene, assign_bits=bits,
                             assign_hit=hit, assign_pident=pid, runner_family=rfam, runner_bits=rbits))
    loci = pd.DataFrame(rows)
    finalize(loci)


def finalize(loci):
    """Filters and per-genome calls. Run alone with: python -c 'import a13_genome_scan_unified as a; a.refinalize()'."""
    # human filter (as for Logan contigs): best reference = human protein at >= 80% identity
    loci["human_like"] = loci.assign_hit.fillna("").str.endswith("|human") & (loci.assign_pident >= 80)
    # scaffolds of the foreign genome in the D. farinae assembly (a12: the 11 unplaced scaffolds)
    seqs = pd.read_csv(OUT / "a12_dfa_sequences.tsv", sep="\t")
    foreign = set(seqs[seqs.cls == "unplaced"].sequence)
    loci["foreign_scaffold"] = (loci.genome == "Dfa_far") & loci.scaffold.isin(foreign)
    loci["passes"] = ((loci.tblastn_evalue <= 1e-5) & (loci.tblastn_bits >= 40) &
                      (loci.assign_bits - loci.runner_bits >= 5) & ~loci.human_like & ~loci.foreign_scaffold)
    loci.to_csv(OUT / "a13_genome_loci.tsv", sep="\t", index=False)
    genes = LOST + RETAINED + CONTROLS
    calls = []
    for sid in ACARI:
        for g in genes:
            sub = loci[(loci.genome == sid) & (loci.assigned_gene == g) & loci.passes].sort_values("tblastn_bits", ascending=False)
            near = loci[(loci.genome == sid) & (loci.query_genes.str.contains(g.split("_")[0])) & ~loci.index.isin(sub.index)]
            near = near.sort_values("tblastn_bits", ascending=False)
            calls.append(dict(genome=sid, gene=g, present=len(sub) > 0,
                              best_bits=float(sub.tblastn_bits.iloc[0]) if len(sub) else 0.0,
                              best_locus=f"{sub.scaffold.iloc[0]}:{sub.start.iloc[0]}-{sub.end.iloc[0]}" if len(sub) else "",
                              n_loci=len(sub),
                              strongest_rejected_bits=float(near.tblastn_bits.iloc[0]) if len(near) else 0.0,
                              strongest_rejected_assigned_to=near.assigned_family.iloc[0] if len(near) else ""))
    calls = pd.DataFrame(calls)
    calls.to_csv(OUT / "a13_genome_calls.tsv", sep="\t", index=False)
    piv = calls.pivot(index="genome", columns="gene", values="best_bits").reindex(index=ACARI, columns=genes)
    pd.set_option("display.width", 250)
    print(piv.round(0).to_string())



def refinalize():
    finalize(pd.read_csv(OUT / "a13_genome_loci.tsv", sep="\t"))


if __name__ == "__main__":
    main()
