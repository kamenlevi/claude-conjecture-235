#!/usr/bin/env python3
"""
Audit test 5: microsynteny evidence for in-situ deletion, re-done with proteome-wide 1:1
reciprocal best hits (RBH; one longest isoform per gene) and a random-gene null.

For a focal gene in a Parasitiformes source genome (Ixodes scapularis, Galendromus occidentalis)
we take +-8 flanking genes, map each flank to a chromosome-level acariform target by 1:1 RBH only,
and call the locus "bracketed" when at least one left and one right flank land on the same target
contig no more than MAXGAP genes apart. For random source genes (null) we also record whether the
focal gene's own RBH ortholog lies inside the bracket (conserved, intact locus).
Original analysis (scripts/08) used one-directional best hits (max-target-seqs 1), not RBH.
Outputs: audit/results/a05_*.tsv
"""
import random
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import DATA, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, manifest, census

W = WORK / "a05"
W.mkdir(parents=True, exist_ok=True)
MAN = manifest()
SOURCES = ["Isc_sca", "Goc_occ"]
TARGETS = ["Tur_urt", "Bob_obo", "Dfa_far", "Dpt_pte", "Btr_tro", "Oni_nit"]
LOST = ["DCC1", "POLE4", "CTF18", "CTF8", "POLE1"]
RETAINED = ["POLD1", "POLA1", "MCM2", "MCM3", "PCNA", "PSF1", "PRIM1", "RFC2", "CDC45", "TIMELESS"]
FLANK, MAXGAP, NRAND = 8, 10, 400
rng = random.Random(235)


def parse_gff(sid):
    gff = DATA / "gff" / f"{sid}_{MAN.loc[sid, 'accession']}.gff"
    genes, mrna2gene, prot2gene = {}, {}, {}
    for line in open(gff):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        ad = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        if p[2] == "gene":
            genes[ad.get("ID")] = (p[0], int(p[3]), int(p[4]), p[6])
        elif p[2] in ("mRNA", "transcript"):
            mrna2gene[ad.get("ID")] = ad.get("Parent")
        elif p[2] == "CDS" and ad.get("protein_id"):
            par = ad.get("Parent", "")
            g = mrna2gene.get(par, par)
            if g not in genes:
                genes[g] = (p[0], int(p[3]), int(p[4]), p[6])
            prot2gene[ad["protein_id"]] = g
    prots = read_fasta(DATA / "proteomes" / f"{sid}_{MAN.loc[sid, 'accession']}.faa")
    longest = {}
    for pid, g in prot2gene.items():
        if pid in prots and (g not in longest or len(prots[pid]) > len(prots[longest[g]])):
            longest[g] = pid
    order = defaultdict(list)
    for g, pid in longest.items():
        ctg, s, e, strand = genes[g]
        order[ctg].append((s, e, g, pid))
    loc = {}
    for ctg in order:
        order[ctg].sort()
        for i, (s, e, g, pid) in enumerate(order[ctg]):
            loc[pid] = (ctg, i, s, e)
    faa = W / f"{sid}.longest.faa"
    if not faa.exists():
        write_fasta(faa, [(pid, prots[pid]) for pid in longest.values()])
        run(f"{NICE} diamond makedb --in {faa} -d {faa}.dmnd --quiet")
    # map every protein id (all isoforms) to its gene's representative
    rep = {pid: longest[g] for pid, g in prot2gene.items() if g in longest}
    return order, loc, rep, faa


def best_hits(q, d, out):
    if not out.exists():
        run(f"{NICE} diamond blastp -q {q} -d {d}.dmnd --sensitive -e 1e-5 -k 1 --threads {THREADS} --quiet "
            f"--outfmt 6 qseqid sseqid bitscore -o {out}")
    bh = {}
    for line in open(out):
        a, b, s = line.rstrip().split("\t")
        if a not in bh or float(s) > bh[a][1]:
            bh[a] = (b, float(s))
    return {a: b for a, (b, s) in bh.items()}


def analyze(src, tgt, G, focal_pid, kind, rbh, onehit):
    s_order, s_loc = G[src][0], G[src][1]
    t_loc = G[tgt][1]
    ctg, idx, _, _ = s_loc[focal_pid]
    genes = s_order[ctg]
    res = dict(source=src, target=tgt, kind=kind, focal=focal_pid)
    left = [genes[i][3] for i in range(max(0, idx - FLANK), idx)]
    right = [genes[i][3] for i in range(idx + 1, min(len(genes), idx + FLANK + 1))]
    for mode, mapping in (("rbh", rbh), ("onehit", onehit)):
        L = [(p, t_loc[mapping[p]]) for p in left if p in mapping and mapping[p] in t_loc]
        R = [(p, t_loc[mapping[p]]) for p in right if p in mapping and mapping[p] in t_loc]
        best = None
        for _, (lc, li, ls, le) in L:
            for _, (rc, ri, rs, re_) in R:
                if lc == rc and abs(li - ri) <= MAXGAP:
                    gap_bp = max(0, max(rs, ls) - min(le, re_))
                    cand = (abs(li - ri), lc, min(li, ri), max(li, ri), gap_bp)
                    if best is None or cand < best:
                        best = cand
        res[f"{mode}_n_left"] = len(L)
        res[f"{mode}_n_right"] = len(R)
        res[f"{mode}_bracketed"] = best is not None
        res[f"{mode}_bracket"] = f"{best[1]}:{best[2]}-{best[3]}" if best else ""
        res[f"{mode}_bracket_gene_gap"] = best[0] if best else -1
        fo = mapping.get(focal_pid)
        res[f"{mode}_focal_ortholog"] = fo or ""
        inside = False
        if best and fo and fo in t_loc:
            fc, fi, _, _ = t_loc[fo]
            inside = (fc == best[1] and best[2] <= fi <= best[3])
        res[f"{mode}_focal_inside_bracket"] = inside
    return res


def main():
    G = {sid: parse_gff(sid) for sid in SOURCES + TARGETS}
    cen = census()
    rows = []
    for src in SOURCES:
        s_rep = G[src][2]
        focal = {}
        for g in LOST + RETAINED:
            r = cen[(cen.short_id == src) & (cen.gene == g) & cen.present]
            if len(r) and r.hit_id.iloc[0] in s_rep:
                focal[g] = s_rep[r.hit_id.iloc[0]]
        # random genes with full flanks
        pool = [pid for ctg, lst in G[src][0].items() if len(lst) > 2 * FLANK + 1
                for i, (_, _, _, pid) in enumerate(lst) if FLANK <= i < len(lst) - FLANK]
        rand = rng.sample(pool, min(NRAND, len(pool)))
        for tgt in TARGETS:
            fwd = best_hits(G[src][3], G[tgt][3], W / f"{src}_vs_{tgt}.tsv")
            rev = best_hits(G[tgt][3], G[src][3], W / f"{tgt}_vs_{src}.tsv")
            rbh = {a: b for a, b in fwd.items() if rev.get(b) == a}
            for g, pid in focal.items():
                rows.append(dict(gene=g, **analyze(src, tgt, G, pid, "lost" if g in LOST else "retained", rbh, fwd)))
            for pid in rand:
                rows.append(dict(gene="random", **analyze(src, tgt, G, pid, "random", rbh, fwd)))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "a05_synteny_rbh_all.tsv", sep="\t", index=False)

    rnd = df[df.kind == "random"]
    null = rnd.groupby(["source", "target"]).agg(
        n=("focal", "size"),
        rbh_bracketed=("rbh_bracketed", "mean"),
        rbh_bracketed_focal_inside=("rbh_focal_inside_bracket", "mean"),
        onehit_bracketed=("onehit_bracketed", "mean")).reset_index()
    null["rbh_bracketed_focal_not_inside"] = null.rbh_bracketed - null.rbh_bracketed_focal_inside
    null.to_csv(OUT / "a05_synteny_random_null.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print("Random-gene null (fraction of random Parasitiformes genes whose flanks bracket on one acariform contig):")
    print(null.round(3).to_string(index=False))
    foc = df[df.kind != "random"][["gene", "source", "target", "rbh_n_left", "rbh_n_right", "rbh_bracketed",
                                   "rbh_bracket", "rbh_bracket_gene_gap", "rbh_focal_inside_bracket",
                                   "onehit_bracketed", "onehit_bracket"]]
    foc.to_csv(OUT / "a05_synteny_focal_genes.tsv", sep="\t", index=False)
    print(foc.to_string(index=False))


if __name__ == "__main__":
    main()
