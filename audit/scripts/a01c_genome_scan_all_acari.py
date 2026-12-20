#!/usr/bin/env python3
"""
Audit test 1c: tblastn of trimmed acariform POLE2 / POLE3 / CHRAC15 queries (written by a01) against
ALL 17 acariform genome assemblies, with every locus re-assigned to POLE2 vs POLD2/POLA2 or to
POLE3/CHRAC15 vs NFYB/DR1/NFYC/DRAP1 (reference set from a01). Extends a01 (which scanned 8 genomes).
Output: audit/results/a01c_genome_tblastn_all_acari.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, write_fasta, run, genome_db, manifest

W = WORK / "a01"
MAN = manifest()
GENOMES = [s for s in MAN.index if MAN.loc[s, "want_gen"] and MAN.loc[s, "group"] != "Control_Chelicerate"]


def main():
    rows = []
    for g in ["POLE2", "POLE3", "CHRAC15"]:
        q = W / f"q_acari_{g}.faa"
        for gsid in GENOMES:
            out = W / f"tbn_{g}_{gsid}.tsv"
            if not out.exists():
                run(f"{NICE} tblastn -query {q} -db {genome_db(gsid)} -evalue 1e-3 -seg no -num_threads {THREADS} "
                    f"-max_target_seqs 20 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {out}")
            if out.stat().st_size == 0:
                rows.append(dict(gene=g, genome=gsid, locus="", best_bits=0, assigned_to="none"))
                continue
            h = pd.read_csv(out, sep="\t", header=None, names="q s pid len qs qe ss se ev bs sseq".split())
            h["sseq"] = h.sseq.str.replace("-", "").str.replace("*", "")
            h["bin"] = h.s + ":" + (h[["ss", "se"]].min(axis=1) // 5000).astype(str)
            for b, grp in h.sort_values("bs", ascending=False).groupby("bin", sort=False):
                top = grp.iloc[0]
                fq, cls = W / "tmp_c_q.faa", W / "tmp_c_cls.tsv"
                write_fasta(fq, [("q", top.sseq)])
                run(f"{NICE} diamond blastp -q {fq} -d {W/'ref_classify.dmnd'} --ultra-sensitive -e 10 -k 5 "
                    f"--threads {THREADS} --quiet --outfmt 6 sseqid bitscore pident -o {cls}")
                lines = [l.split("\t") for l in open(cls)] if cls.stat().st_size else []
                assigned = lines[0][0].split("|")[0] if lines else "none"
                rows.append(dict(gene=g, genome=gsid, locus=b, best_query=top.q, best_bits=top.bs, best_evalue=top.ev,
                                 pident=top.pid, aln_len=top.len, q_span=f"{top.qs}-{top.qe}", s_span=f"{top.ss}-{top.se}",
                                 n_hsps_in_bin=len(grp), assigned_to=assigned,
                                 assign_bits=float(lines[0][1]) if lines else 0.0))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "a01c_genome_tblastn_all_acari.tsv", sep="\t", index=False)
    best = (df[df.assigned_to == df.gene].sort_values("best_bits", ascending=False)
            .groupby(["gene", "genome"]).head(1))
    piv = best.pivot_table(index="genome", columns="gene", values="best_bits", aggfunc="max").reindex(GENOMES)
    pd.set_option("display.width", 200)
    print("Best locus assigned to the target family (bits; NaN = none):")
    print(piv.to_string())
    print(best[["gene", "genome", "best_bits", "best_evalue", "aln_len", "q_span", "s_span", "locus"]].to_string(index=False))


if __name__ == "__main__":
    main()
