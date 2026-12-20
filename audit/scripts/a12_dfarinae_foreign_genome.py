#!/usr/bin/env python3
"""
Audit step 12 (review items 3 and 8): is the D. farinae POLE1 scaffold (NW_027461524.1) foreign, and what is it?

  A. Every sequence of the D. farinae assembly (GCF_024713945.1): length, GC, and blastn coverage/identity in the
     2017 D. pteronyssinus assembly (ASM190122v2) and in the current D. pteronyssinus assembly (GCF_027571235.1).
  B. Sister-species identity of every annotated D. farinae protein (DIAMOND vs D. pteronyssinus proteome);
     per scaffold, and a matched-window null: the median identity of every run of n consecutive genes on the
     ten chromosomes (n = number of proteins on NW_027461524.1).
  C. Proposed source: proteins of the unplaced scaffolds and of the two foreign 2017 scaffolds, searched against
     4 chelicerates, 5 alveolates (incl. the gregarine Gregarina niphandrodes), 2 fungi and Dictyostelium.
  D. Reads of the assembly's own BioProject (PRJNA756521): the first ~1.5 M Illumina WGS pairs, ~1.5 M Hi-C
     pairs and ~150 MB of PacBio reads (streamed from ENA) are mapped with minimap2; depth per sequence,
     Hi-C pairs linking sequence classes, and PacBio reads aligned to both classes.
Outputs: audit/results/a12_*.tsv
"""
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, DATA, read_fasta, write_fasta, run, genome_db, proteome_path

W = WORK / "a12"
W.mkdir(parents=True, exist_ok=True)
DFA = DATA / "genomes" / "Dfa_far_GCF_024713945.1.fna"
GFF = DATA / "gff" / "Dfa_far_GCF_024713945.1.gff"
DPT2017_DB = WORK / "a11" / "dpt2017"
ENS2017 = next((WORK / "dl" / "ens2017").glob("*.pep.all.fa"))
REFS = {"chelicerate": ["Dpt_pte", "Tur_urt", "Isc_sca", "Pte_tep"]}
EXTRA = {"Gregarina niphandrodes": "Gni", "Cryptosporidium parvum": "Cpa", "Toxoplasma gondii": "Tgo",
         "Perkinsus marinus": "Pma", "Tetrahymena thermophila": "Tth", "Saccharomyces cerevisiae": "Sce",
         "Aspergillus fumigatus": "Afu", "Dictyostelium discoideum": "Ddi"}
GROUP = {"Gni": "alveolate_gregarine", "Cpa": "alveolate_apicomplexan", "Tgo": "alveolate_apicomplexan",
         "Pma": "alveolate_perkinsid", "Tth": "alveolate_ciliate", "Sce": "fungus", "Afu": "fungus",
         "Ddi": "amoebozoan"}            # no spaces: DIAMOND truncates subject IDs at the first space
ENA = {"wgs": ("SRR15535177", 2), "hic": ("SRR15535175", 2), "pacbio": ("SRR15968095", 1)}
BYTES = {"wgs": 160_000_000, "hic": 160_000_000, "pacbio": 150_000_000}


def gc(s):
    s = s.upper()
    n = len(s) - s.count("N")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def cls(name):
    return "mitochondrion" if name.startswith("NC_013184") else ("chromosome" if name.startswith("NC_") else "unplaced")


def blast_cov(query, db, tag):
    out = W / f"bn_{tag}.tsv"
    if not out.exists():
        run(f"{NICE} blastn -query {query} -db {db} -evalue 1e-20 -max_target_seqs 50 -num_threads {THREADS} "
            f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out {out}")
    if not out.stat().st_size:
        return {}
    h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs".split())
    res = {}
    for q, g in h.groupby("q"):
        cov = np.zeros(int(max(g.qs.max(), g.qe.max())) + 1, dtype=bool)
        for a, b in zip(g.qs, g.qe):
            cov[min(a, b):max(a, b) + 1] = True
        res[q] = (int(cov.sum()), float((g.pid * g.len).sum() / g.len.sum()),
                  ";".join(g.groupby("s").len.sum().sort_values(ascending=False).index[:3]))
    return res


def part_a(genome):
    # host baseline: the first 2 Mb of two chromosomes; all unplaced scaffolds; the mitochondrion
    items = [(k, v) for k, v in genome.items() if cls(k) != "chromosome"]
    items += [(f"{k}_0-2Mb", genome[k][:2_000_000]) for k in ("NC_134677.1", "NC_134681.1")]
    q = W / "dfa_query_seqs.fna"
    write_fasta(q, items)
    r17 = blast_cov(q, DPT2017_DB, "vs_dpt2017")
    rcur = blast_cov(q, genome_db("Dpt_pte"), "vs_dptcur")
    rows = []
    for k, v in items:
        a, b = r17.get(k, (0, np.nan, "")), rcur.get(k, (0, np.nan, ""))
        rows.append(dict(sequence=k, cls=cls(k.split("_0-")[0]), length=len(v), gc=round(gc(v), 4),
                         frac_in_Dpt2017=round(a[0] / len(v), 3), pident_Dpt2017=round(a[1], 2), Dpt2017_scaffolds=a[2],
                         frac_in_Dpt_current=round(b[0] / len(v), 3), pident_Dpt_current=round(b[1], 2)))
    chrom_gc = [gc(v) for k, v in genome.items() if cls(k) == "chromosome"]
    df = pd.DataFrame(rows)
    df["chromosome_gc_range"] = f"{min(chrom_gc):.4f}-{max(chrom_gc):.4f}"
    df.to_csv(OUT / "a12_dfa_sequences.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    return df


def gff_proteins():
    rows, seen = [], set()
    for line in open(GFF):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "CDS" or "protein_id=" not in p[8]:
            continue
        pid = p[8].split("protein_id=")[1].split(";")[0]
        gene = p[8].split("gene=")[1].split(";")[0] if "gene=" in p[8] else pid
        if pid in seen:
            continue
        seen.add(pid)
        rows.append(dict(protein=pid, gene=gene, seqid=p[0], start=int(p[3])))
    d = pd.DataFrame(rows)
    return d.sort_values(["seqid", "start"]).drop_duplicates("gene")


def part_b(prot):
    dfa = read_fasta(proteome_path("Dfa_far"))
    q = W / "dfa_longest.faa"
    write_fasta(q, [(p, dfa[p]) for p in prot.protein if p in dfa])
    out = W / "dfa_vs_dpt.tsv"
    if not out.exists():
        dpt = W / "dpt.dmnd"
        run(f"{NICE} diamond makedb --in {proteome_path('Dpt_pte')} -d {dpt} --quiet")
        run(f"{NICE} diamond blastp -q {q} -d {dpt} --sensitive -e 1e-5 -k 1 --threads {THREADS} --quiet "
            f"--outfmt 6 qseqid sseqid pident length bitscore -o {out}")
    h = pd.read_csv(out, sep="\t", header=None, names=["protein", "s", "pid", "len", "bits"]).drop_duplicates("protein")
    prot = prot.merge(h[["protein", "pid"]], on="protein", how="left")
    prot["cls"] = prot.seqid.map(cls)
    per = (prot.groupby("seqid").agg(cls=("cls", "first"), n_proteins=("protein", "size"),
                                     frac_with_Dpt_hit=("pid", lambda x: x.notna().mean()),
                                     median_pid_to_Dpt=("pid", "median")).reset_index())
    focal = prot[prot.seqid == "NW_027461524.1"]
    n = len(focal)
    obs_med, obs_hit = float(focal.pid.median()), float(focal.pid.notna().mean())
    meds, hits = [], []
    for s, g in prot[prot.cls == "chromosome"].groupby("seqid"):
        v = g.pid.values
        for i in range(0, len(v) - n + 1):
            w = v[i:i + n]
            hits.append(np.mean(~np.isnan(w)))
            meds.append(np.nanmedian(w) if np.any(~np.isnan(w)) else np.nan)
    meds, hits = np.array(meds), np.array(hits)
    null = pd.DataFrame([dict(focal="NW_027461524.1", n_genes=n, observed_median_pid=obs_med,
                              observed_frac_with_hit=obs_hit, n_windows=len(meds),
                              window_median_pid_min=np.nanmin(meds), window_median_pid_p01=np.nanpercentile(meds, 1),
                              window_median_pid_median=np.nanmedian(meds),
                              frac_windows_median_le_observed=float(np.nanmean(meds <= obs_med)),
                              window_frac_hit_min=hits.min(), frac_windows_hit_le_observed=float(np.mean(hits <= obs_hit)))])
    per.to_csv(OUT / "a12_dfa_scaffold_protein_identity.tsv", sep="\t", index=False)
    null.to_csv(OUT / "a12_dfa_matched_window_null.tsv", sep="\t", index=False)
    print(per.to_string(index=False))
    print(null.T.to_string())
    return prot


def part_c(prot):
    dl = WORK / "dl"
    items = []
    for sid in REFS["chelicerate"]:
        items += [(f"chelicerate|{sid}|{k}", v) for k, v in read_fasta(proteome_path(sid)).items()]
    for name, sid in EXTRA.items():
        f = next(dl.glob(f"prot_{sid}_*.faa"))
        items += [(f"{GROUP[sid]}|{sid}|{k}", v) for k, v in read_fasta(f).items()]
    db = W / "source_ref"
    if not Path(str(db) + ".dmnd").exists():
        write_fasta(W / "source_ref.faa", items)
        run(f"{NICE} diamond makedb --in {W/'source_ref.faa'} -d {db} --quiet")
    dfa = read_fasta(proteome_path("Dfa_far"))
    qs = [(f"Dfa|{r.seqid}|{r.protein}", dfa[r.protein]) for r in prot.itertuples()
          if r.cls == "unplaced" and r.protein in dfa]
    ens = {}
    for line in open(ENS2017):
        if line.startswith(">"):
            f = line[1:].split()
            ens[f[0]] = f[2].split(":")[2]
    e = read_fasta(ENS2017)
    qs += [(f"Dpt2017|{ens[k]}|{k}", v) for k, v in e.items() if ens.get(k) in ("MQNO02000005.1", "MQNO02000008.1")]
    # host controls: 300 random chromosome proteins
    host = prot[prot.cls == "chromosome"].sample(300, random_state=235)
    qs += [(f"Dfa_host|{r.seqid}|{r.protein}", dfa[r.protein]) for r in host.itertuples() if r.protein in dfa]
    q = W / "source_queries.faa"
    write_fasta(q, qs)
    out = W / "source_hits.tsv"
    if not out.exists():
        run(f"{NICE} diamond blastp -q {q} -d {db} --sensitive -e 1e-5 -k 25 --threads {THREADS} --quiet "
            f"--outfmt 6 qseqid sseqid pident length bitscore -o {out}")
    h = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "pid", "len", "bits"])
    h = h[~h.s.str.startswith("chelicerate|Dpt_pte")] if False else h
    h["grp"] = h.s.str.split("|").str[0]
    h["src"] = h.q.str.split("|").str[0] + "|" + h.q.str.split("|").str[1]
    best = h.sort_values("bits", ascending=False).drop_duplicates("q")
    # best non-chelicerate vs best chelicerate per query
    bc = h[h.grp == "chelicerate"].sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    bn = h[h.grp != "chelicerate"].sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    rows = []
    for q, _ in qs:
        src = "|".join(q.split("|")[:2])
        b = best[best.q == q]
        rows.append(dict(query=q, source=src, best_group=b.grp.iloc[0] if len(b) else "no hit",
                         best_bits=float(b.bits.iloc[0]) if len(b) else 0.0,
                         best_chelicerate_bits=float(bc.bits.get(q, 0.0)), best_chelicerate_pid=float(bc.pid.get(q, np.nan)),
                         best_nonchelicerate_bits=float(bn.bits.get(q, 0.0)), best_nonchelicerate_pid=float(bn.pid.get(q, np.nan)),
                         best_nonchelicerate_group=bn.grp.get(q, "")))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "a12_foreign_protein_affinity.tsv", sep="\t", index=False)
    d["set"] = [x if not x.startswith("Dpt2017") else x for x in d.source]
    d.loc[d.source.str.startswith("Dfa|NW"), "set"] = "Dfa_unplaced"
    d.loc[d.source.str.startswith("Dfa_host"), "set"] = "Dfa_chromosomes"
    summ = d.groupby(["set", "best_group"]).size().unstack(fill_value=0)
    summ["median_chelicerate_pid"] = d.groupby("set").best_chelicerate_pid.median()
    summ.to_csv(OUT / "a12_foreign_protein_affinity_summary.tsv", sep="\t")
    print(summ.to_string())


def stream(kind):
    acc, nfiles = ENA[kind]
    outs = []
    for i in range(1, nfiles + 1):
        out = W / f"{kind}_{i}.fq"
        if out.exists() and out.stat().st_size > 0:
            outs.append(out)
            continue
        suffix = f"_{i}" if nfiles == 2 else "_subreads"
        url = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{acc[:6]}/0{acc[-2:]}/{acc}/{acc}{suffix}.fastq.gz"
        for _attempt in range(3):
            run(f"{NICE} curl -sL --retry 3 -r 0-{BYTES[kind]} '{url}' -o {out}.gz", check=False)
            if Path(f"{out}.gz").exists() and Path(f"{out}.gz").stat().st_size > BYTES[kind] * 0.9:
                break
        run(f"(gzip -dc {out}.gz 2>/dev/null || true) > {out}.raw")
        Path(f"{out}.gz").unlink()
        # keep complete 4-line records only
        with open(f"{out}.raw") as f, open(out, "w") as g:
            buf = []
            for line in f:
                buf.append(line)
                if len(buf) == 4:
                    if buf[0].startswith("@") and buf[2].startswith("+") and len(buf[1]) == len(buf[3]):
                        g.writelines(buf)
                    buf = []
        Path(f"{out}.raw").unlink()
        outs.append(out)
    if nfiles == 2:   # equalise mate counts
        n = min(sum(1 for _ in open(o)) for o in outs) // 4 * 4
        for o in outs:
            subprocess.run(f"head -n {n} {o} > {o}.t && mv {o}.t {o}", shell=True, check=True)
    return outs


def part_d(genome):
    idx = W / "dfa.mmi"
    if not idx.exists():
        run(f"{NICE} minimap2 -d {idx} {DFA} 2> /dev/null")
    seqclass = {k: cls(k) for k in genome}
    rows = []
    # depth from Illumina WGS
    r1, r2 = stream("wgs")
    bam = W / "wgs.bam"
    if not bam.exists():
        run(f"{NICE} minimap2 -ax sr -t {THREADS} {idx} {r1} {r2} 2> /dev/null | samtools sort -@2 -o {bam} - && samtools index {bam}")
    cov = subprocess.run(f"samtools coverage -q 20 {bam}", shell=True, capture_output=True, text=True).stdout
    c = pd.read_csv(pd.io.common.StringIO(cov), sep="\t")
    c["cls"] = c["#rname"].map(seqclass)
    host_med = float(c[c.cls == "chromosome"].meandepth.median())
    c["depth_rel_to_chromosome_median"] = c.meandepth / host_med
    c[["#rname", "cls", "endpos", "numreads", "coverage", "meandepth", "depth_rel_to_chromosome_median"]].to_csv(
        OUT / "a12_dfa_illumina_depth.tsv", sep="\t", index=False)
    print(c[["#rname", "cls", "numreads", "meandepth", "depth_rel_to_chromosome_median"]].to_string(index=False))
    # Hi-C: map mates separately, MAPQ >= 20, count class pairs
    h1, h2 = stream("hic")
    pairs = {}
    for i, fq in ((1, h1), (2, h2)):
        sam = W / f"hic_{i}.tsv"
        if not sam.exists():
            run(f"{NICE} minimap2 -ax sr -t {THREADS} {idx} {fq} 2> /dev/null | samtools view -F 0x904 -q 20 - | cut -f1,3 > {sam}")
        pairs[i] = dict(l.rstrip().split("\t") for l in open(sam))
    both = set(pairs[1]) & set(pairs[2])
    cnt = Counter()
    nw_partner = defaultdict(Counter)
    for q in both:
        a, b = pairs[1][q], pairs[2][q]
        ca, cb = seqclass[a], seqclass[b]
        cnt[tuple(sorted((ca, cb)))] += 1
        if ca == "unplaced" or cb == "unplaced":
            nw = a if ca == "unplaced" else b
            other = b if nw == a else a
            nw_partner[nw]["same scaffold" if other == nw else seqclass[other]] += 1
    tot = sum(cnt.values())
    ends = Counter()
    for (x, y), n in cnt.items():
        ends[x] += n
        ends[y] += n
    rows = []
    for (x, y), n in sorted(cnt.items()):
        exp = (ends[x] / (2 * tot)) * (ends[y] / (2 * tot)) * tot * (1 if x == y else 2)
        rows.append(dict(class_pair=f"{x}-{y}", pairs=n, expected_if_random=round(exp, 1), obs_over_exp=round(n / exp, 4)))
    hic = pd.DataFrame(rows)
    # read accounting: reads streamed per mate, reads mapped at MAPQ >= 20, and the WGS share of the unplaced scaffolds
    n_reads = {i: sum(1 for _ in open(fq)) // 4 for i, fq in ((1, h1), (2, h2))}
    wgs = pd.read_csv(OUT / "a12_dfa_illumina_depth.tsv", sep="\t")
    share = wgs[wgs.cls == "unplaced"].numreads.sum() / wgs.numreads.sum()
    n_pairs = sum(cnt.values())
    unpl_ends = sum(n * ((x == "unplaced") + (y == "unplaced")) for (x, y), n in cnt.items())
    pd.DataFrame([dict(reads_mate1=n_reads[1], reads_mate2=n_reads[2], mapq20_mate1=len(pairs[1]), mapq20_mate2=len(pairs[2]),
                       frac_mate1_mapq20=len(pairs[1]) / n_reads[1], pairs_both_mapq20=n_pairs, unplaced_ends_observed=unpl_ends,
                       wgs_unplaced_read_share=share, unplaced_ends_expected_from_wgs=2 * n_pairs * share)]).to_csv(
        OUT / "a12_dfa_hic_read_accounting.tsv", sep="\t", index=False)
    hic.to_csv(OUT / "a12_dfa_hic_class_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(nw_partner).T.fillna(0).astype(int).to_csv(OUT / "a12_dfa_hic_unplaced_partners.tsv", sep="\t")
    print(hic.to_string(index=False))
    print(pd.DataFrame(nw_partner).T.fillna(0).astype(int).to_string())
    # PacBio: reads aligned (MAPQ >= 20) to both a chromosome and an unplaced scaffold
    (pb,) = stream("pacbio")
    paf = W / "pacbio.paf"
    if not paf.exists():
        run(f"{NICE} minimap2 -x map-pb -t {THREADS} {idx} {pb} 2> /dev/null > {paf}")
    p = pd.read_csv(paf, sep="\t", header=None, usecols=range(12),
                    names="q ql qs qe strand t tl ts te nm alen mapq".split())
    p = p[(p.mapq >= 20) & (p.alen >= 1000)]
    p["cls"] = p.t.map(seqclass)
    by = p.groupby("q").cls.agg(lambda x: tuple(sorted(set(x))))
    pbs = by.value_counts().rename_axis("classes").reset_index(name="reads")
    pbs["classes"] = pbs.classes.map(lambda t: "+".join(t))
    nwreads = p[p.cls == "unplaced"].groupby("t").q.nunique().rename("pacbio_reads")
    pbs.to_csv(OUT / "a12_dfa_pacbio_read_classes.tsv", sep="\t", index=False)
    nwreads.to_csv(OUT / "a12_dfa_pacbio_unplaced_reads.tsv", sep="\t")
    print(pbs.to_string(index=False))
    # linkage against the chimera background: reads that join two different chromosomes; and whether the unplaced
    # part of a linking read is internal (> 2 kb from both scaffold ends) or in a scaffold-end repeat
    chrom_reads = p[p.cls == "chromosome"].groupby("q").t.nunique()
    unp = set(p[p.cls == "unplaced"].q)
    link = unp & set(p[p.cls == "chromosome"].q)
    x = p[p.q.isin(link) & (p.cls == "unplaced")]
    internal = x[(x.ts > 2000) & (x.te < x.tl - 2000)].q.nunique()
    L = {c: sum(len(genome[k]) for k in genome if seqclass[k] == c) for c in ("chromosome", "unplaced")}
    n_chr = len(chrom_reads)
    summ = pd.DataFrame([dict(
        pacbio_reads_on_chromosomes=n_chr, reads_joining_two_chromosomes=int((chrom_reads >= 2).sum()),
        frac_joining_two_chromosomes=float((chrom_reads >= 2).mean()), pacbio_reads_on_unplaced=len(unp),
        unplaced_reads_also_on_a_chromosome=len(link), frac_unplaced_linking=len(link) / len(unp) if unp else float("nan"),
        linking_reads_with_internal_unplaced_alignment=int(internal),
        linking_reads_within_2kb_of_scaffold_end=len(link) - int(internal),
        linking_end_alignments_on=";".join(sorted(set(x[~((x.ts > 2000) & (x.te < x.tl - 2000))].t))),
        unplaced_relative_read_density=(len(unp) / L["unplaced"]) / (n_chr / L["chromosome"]))])
    summ.to_csv(OUT / "a12_dfa_pacbio_linkage_summary.tsv", sep="\t", index=False)
    print(summ.T.to_string())


def main():
    genome = read_fasta(DFA)
    part_a(genome)
    prot = gff_proteins()
    prot = part_b(prot)
    part_c(prot)
    part_d(genome)


if __name__ == "__main__":
    main()
