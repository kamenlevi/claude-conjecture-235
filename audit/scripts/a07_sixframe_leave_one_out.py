#!/usr/bin/env python3
"""
Audit test 7: leave-one-out positive controls for the six-frame tblastn genome scan (original scripts/05).
The original query set contained Galendromus and Varroa proteins, and the Galendromus and Varroa
genomes were then used as "positive controls" (self-hits, e.g. POLE2 1,102-1,103 bits).
Here the two Mesostigmata genomes are searched with query sets that exclude
  (a) the genome's own species ("self_out": human + Solifugae + Ixodes + the other mesostigmatid), and
  (b) all Parasitiformes ("parasitiformes_out": human + Solifugae only),
and every HSP is re-assigned by reverse DIAMOND against the human seeds + paralog decoys.
Outputs: audit/results/a07_sixframe_leave_one_out.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import DATA, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, genome_db, SEEDS, RES

W = WORK / "a07"
W.mkdir(parents=True, exist_ok=True)
GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1", "CTF8",
         "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1"]
SETS = {"Goc_occ": {"self_out": ("HUMAN_", "Pju_jud_", "Isc_sca_", "Vde_des_"), "parasitiformes_out": ("HUMAN_", "Pju_jud_")},
        "Vde_des": {"self_out": ("HUMAN_", "Pju_jud_", "Isc_sca_", "Goc_occ_"), "parasitiformes_out": ("HUMAN_", "Pju_jud_")}}


def queries(prefixes, tag):
    items = []
    for g in GENES:
        f = DATA / "hmms" / f"{g}_chelicerate.faa"
        seqs = read_fasta(f)
        for pref in prefixes:
            for k, v in seqs.items():
                if k.startswith(pref):
                    if g == "CTF8" and len(v) > 200:      # skip tick DERPC-CTF8 fusions
                        continue
                    items.append((f"{g}|{k}", v))
                    break
    q = W / f"q_{tag}.faa"
    write_fasta(q, items)
    return q


def main():
    run(f"{NICE} diamond makedb --in {SEEDS} -d {W/'seeds.dmnd'} --quiet")
    rows = []
    orig = pd.read_csv(RES / "05_sixframe_genome_tblastn.tsv", sep="\t")
    for gsid, sets in SETS.items():
        for tag, prefixes in sets.items():
            q = queries(prefixes, f"{gsid}_{tag}")
            out = W / f"tbn_{gsid}_{tag}.tsv"
            if not out.exists():
                run(f"{NICE} tblastn -query {q} -db {genome_db(gsid)} -evalue 1e-3 -seg no -num_threads {THREADS} "
                    f"-max_target_seqs 10 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {out}")
            h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
            h["gene"] = h.q.str.split("|").str[0]
            h["sseq"] = h.sseq.str.replace("-", "").str.replace("*", "X")
            top = h.sort_values("bs", ascending=False).groupby("gene").head(5).reset_index(drop=True)
            fa = W / f"rev_{gsid}_{tag}.faa"
            write_fasta(fa, [(f"c{i}", r.sseq) for i, r in top.iterrows()])
            rv = W / f"rev_{gsid}_{tag}.tsv"
            run(f"{NICE} diamond blastp -q {fa} -d {W/'seeds.dmnd'} --ultra-sensitive -e 1 -k 10 --threads {THREADS} --quiet "
                f"--outfmt 6 qseqid sseqid bitscore -o {rv}")
            rb = {}
            for line in open(rv):
                c, s, b = line.rstrip().split("\t")
                gg = s.split("|")[0]
                if gg in ("POLA1_Ctail", "POLD1_Ctail"):
                    continue
                if gg.startswith("POLE1"):                 # whole-protein and domain seeds both count as POLE1
                    gg = "POLE1"
                if c not in rb or float(b) > rb[c][1]:
                    rb[c] = (gg, float(b))
            for g in GENES:
                t = top[top.gene == g]
                ok = []
                for i, r in t.iterrows():
                    rev = rb.get(f"c{i}", ("NONE", 0))[0]
                    base = "POLE1" if g.startswith("POLE1_") else g
                    if rev == base:
                        ok.append(r.bs)
                o = orig[(orig.short_id == gsid) & (orig.gene == g)]
                rows.append(dict(genome=gsid, query_set=tag, gene=g, rbh_bitscore=max(ok) if ok else 0.0,
                                 original_self_included=float(o.rbh_bitscore.iloc[0]) if len(o) else float("nan")))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "a07_sixframe_leave_one_out.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(df.pivot_table(index="gene", columns=["genome", "query_set"], values="rbh_bitscore").round(0).to_string())
    print(df[df.query_set == "self_out"].pivot_table(index="gene", columns="genome", values="original_self_included").round(0).to_string())


if __name__ == "__main__":
    main()
