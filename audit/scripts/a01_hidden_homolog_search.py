#!/usr/bin/env python3
"""
Audit test 1: could a diverged POLE2 / POLE3 / POLE4 / CTF18 / DCC1 / CTF8 hide in Tetranychoidea,
Halotydeus or other Acariformes?

What this adds to the original scripts/04-05:
  * Orthologs are TRIMMED to the span aligned to the human seed (several acariform "POLE2"/"POLE3"
    annotations are gene fusions: Blomia KAJ6217613.1 = POLE2 + alanine-glyoxylate aminotransferase 2,
    Dinothrombium RWS12041.1 likewise, Fragariocoptes KAG9508510.1 "POLE3" = 993 aa).
  * Acariform-specific profiles (from the acariform proteins that retain POLE2/POLE3/CHRAC15) and
    pan-chelicerate profiles, plus chelicerate profiles for the histone-fold / clamp-loader decoys,
    so every candidate is assigned to the profile it scores best against (not only the top hit).
  * tblastn of trimmed acariform queries against the genomes that lack the gene, with each HSP
    translation re-assigned against POLE2/POLD2/POLA2 (B-subunit paralogs) or histone-fold references.
  (Maximum-likelihood trees of the histone-fold candidates are built by a01b_histone_fold_trees.py;
   all 17 acariform genomes are scanned by a01c_genome_scan_all_acari.py.)
Outputs: audit/results/a01_*.tsv, audit/work/a01/*
"""
import sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from a00_common import (RES, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, manifest,
                        proteome_path, genome_db, census, fwd_span, reverse_best)

W = WORK / "a01"
W.mkdir(parents=True, exist_ok=True)
MAN = manifest()
ANNOT = [s for s in MAN.index if MAN.loc[s, "want_prot"]]
ACARI = [s for s in ANNOT if MAN.loc[s, "group"] == "Acariformes"]
CTRL = [s for s in ANNOT if MAN.loc[s, "group"] == "Control_Chelicerate"]
TETRA = ["Tur_urt", "Tev_eva", "Pcr_cit", "Bob_obo"]
TARGETS = ["POLE2", "POLE3", "CHRAC15", "POLE4", "CTF18", "DCC1", "CTF8", "POLD2", "POLA2"]
DECOYS = ["NFYB", "NFYC", "DR1", "DRAP1", "RFC1", "RFC2", "RFC3", "RFC4", "RFC5", "RAD17", "ATAD5"]
PAD = 20

_prot = {}


def prot(sid):
    if sid not in _prot:
        _prot[sid] = read_fasta(proteome_path(sid))
    return _prot[sid]


def rbh_hit(sid, gene, rb):
    """Best forward hit of human `gene` whose reverse best gene is `gene` (E<=1e-5, bits>=35)."""
    best = None
    fwd = RES / "diamond_tmp" / f"{sid}_fwd.tsv"
    with open(fwd) as f:
        for line in f:
            p = line.rstrip().split("\t")
            if p[0].split("|")[0] != gene:
                continue
            ev, bs = float(p[10]), float(p[11])
            if ev > 1e-5 or bs < 35:
                continue
            r = rb.get(p[1])
            if not r or r[0][1] != gene:
                continue
            if best is None or bs > best[1]:
                best = (p[1], bs)
    return best


def trimmed(sid, gene, hid):
    seq = prot(sid)[hid]
    lo, hi, _, _ = fwd_span(sid, gene, hid)
    if lo is None:
        return seq, 1, len(seq)
    a, b = max(1, lo - PAD), min(len(seq), hi + PAD)
    return seq[a - 1:b], a, b


def main():
    rows = []
    orth = defaultdict(list)  # gene -> [(sid, hid, trimmed_seq)]
    for sid in ANNOT:
        rb = reverse_best(sid)
        for g in TARGETS + DECOYS:
            h = rbh_hit(sid, g, rb)
            if not h:
                continue
            hid, bs = h
            full = prot(sid)[hid]
            tseq, a, b = trimmed(sid, g, hid)
            orth[g].append((sid, hid, tseq))
            rows.append(dict(short_id=sid, group=MAN.loc[sid, "group"], gene=g, hit_id=hid, bits=bs,
                             full_len=len(full), trim_start=a, trim_end=b, trim_len=len(tseq),
                             fused_or_long=(len(full) > 1.6 * len(tseq))))
    df_orth = pd.DataFrame(rows)
    df_orth.to_csv(OUT / "a01_trimmed_orthologs.tsv", sep="\t", index=False)
    fused = df_orth[(df_orth.gene.isin(["POLE2", "POLE3", "CHRAC15"])) & df_orth.fused_or_long]
    print("Annotations much longer than their aligned span (possible fusions):")
    print(fused.to_string(index=False))

    # ---- profiles -------------------------------------------------------------------------
    hmms = []
    for g in TARGETS + DECOYS:
        for label, keep in (("pan", None), ("acari", "Acariformes"), ("ctrl", "Control_Chelicerate")):
            items = [(f"{s}|{h}", q) for s, h, q in orth[g] if keep is None or MAN.loc[s, "group"] == keep]
            if label == "acari" and g not in ("POLE2", "POLE3", "CHRAC15", "POLD2", "POLA2"):
                continue
            if label == "ctrl" and g not in ("POLE2", "POLE3", "CHRAC15", "POLE4"):
                continue
            if len(items) < 4:
                continue
            faa, aln, hmm = W / f"{label}_{g}.faa", W / f"{label}_{g}.aln", W / f"{label}_{g}.hmm"
            write_fasta(faa, items)
            run(f"{NICE} mafft --localpair --maxiterate 1000 --thread {THREADS} --quiet {faa} > {aln}")
            run(f"{NICE} hmmbuild --amino -n {label}_{g} {hmm} {aln} > /dev/null")
            hmms.append(hmm)
    run(f"cat {' '.join(str(h) for h in hmms)} > {W/'all_profiles.hmm'}")

    # ---- scan every proteome; assign every sequence to its best profile -------------------------
    scan = []
    for sid in ANNOT:
        tbl = W / f"{sid}.tbl"
        run(f"{NICE} hmmsearch --cpu {THREADS} -E 1e-2 --tblout {tbl} {W/'all_profiles.hmm'} {proteome_path(sid)} > /dev/null")
        per_seq = defaultdict(list)
        for line in open(tbl):
            if line.startswith("#"):
                continue
            p = line.split()
            per_seq[p[0]].append((float(p[5]), p[2], float(p[4])))
        for seq, lst in per_seq.items():
            lst.sort(reverse=True)
            for bs, model, ev in lst:
                scan.append(dict(short_id=sid, group=MAN.loc[sid, "group"], seq=seq, model=model,
                                 bits=bs, evalue=ev, best_model=lst[0][1], best_bits=lst[0][0]))
    df_scan = pd.DataFrame(scan)
    df_scan.to_csv(WORK / "a01" / "all_profile_hits.tsv.gz", sep="\t", index=False)

    # Summary: for each acariform proteome and target, the best-scoring sequence under the target
    # profiles and the profile that sequence is actually assigned to.
    summ = []
    for sid in ANNOT:
        d = df_scan[df_scan.short_id == sid]
        for g in ["POLE2", "POLE3", "CHRAC15", "POLE4", "CTF18", "DCC1", "CTF8"]:
            for label in ("acari", "pan"):
                m = f"{label}_{g}"
                dm = d[d.model == m].sort_values("bits", ascending=False)
                if dm.empty:
                    summ.append(dict(short_id=sid, group=MAN.loc[sid, "group"], target=g, profile=m,
                                     top_seq="", top_bits=0.0, top_evalue=1.0, assigned_to="none",
                                     n_seqs_assigned_to_target=0))
                    continue
                t = dm.iloc[0]
                n_assigned = int((d.drop_duplicates("seq").best_model.str.endswith("_" + g)).sum())
                summ.append(dict(short_id=sid, group=MAN.loc[sid, "group"], target=g, profile=m,
                                 top_seq=t.seq, top_bits=t.bits, top_evalue=t.evalue,
                                 assigned_to=t.best_model, n_seqs_assigned_to_target=n_assigned))
    df_s = pd.DataFrame(summ)
    df_s = df_s[~((df_s.profile.str.startswith("acari_")) & (~df_s.target.isin(["POLE2", "POLE3", "CHRAC15"])))]
    df_s.to_csv(OUT / "a01_profile_assignment_summary.tsv", sep="\t", index=False)
    print("\nTetranychoidea / acariform proteomes: best hit to each target profile and its assignment")
    show = df_s[df_s.group == "Acariformes"].pivot_table(index="short_id", columns="profile",
                                                         values="assigned_to", aggfunc="first")
    print(show.to_string())

    # ---- tblastn of trimmed acariform queries vs genomes lacking the gene ---------------------
    ref_items = []
    for g in ["POLE2", "POLD2", "POLA2", "POLE3", "NFYB", "DR1", "CHRAC15", "POLE4", "NFYC", "DRAP1"]:
        ref_items += [(f"{g}|{s}|{h}", q) for s, h, q in orth[g]]
    write_fasta(W / "ref_classify.faa", ref_items)
    run(f"{NICE} diamond makedb --in {W/'ref_classify.faa'} -d {W/'ref_classify.dmnd'} --quiet")
    gen_rows = []
    genomes = ["Tur_urt", "Bob_obo", "Hde_des", "Fpe_per", "Fse_set", "Aly_lyc", "Dfa_far", "Oni_nit"]
    for g in ["POLE2", "POLE3", "CHRAC15"]:
        q = W / f"q_acari_{g}.faa"
        write_fasta(q, [(f"{s}|{h}", t) for s, h, t in orth[g] if MAN.loc[s, "group"] == "Acariformes"])
        for gsid in genomes:
            out = W / f"tbn_{g}_{gsid}.tsv"
            run(f"{NICE} tblastn -query {q} -db {genome_db(gsid)} -evalue 1e-3 -seg no -num_threads {THREADS} "
                f"-max_target_seqs 20 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq' -out {out}")
            hsps = pd.read_csv(out, sep="\t", header=None,
                               names="q s pid len qs qe ss se ev bs sseq".split()) if out.stat().st_size else pd.DataFrame()
            if hsps.empty:
                gen_rows.append(dict(gene=g, genome=gsid, best_bits=0, locus="", assigned_to="none"))
                continue
            hsps["sseq"] = hsps.sseq.str.replace("-", "").str.replace("*", "")
            # classify each distinct locus (contig, 5-kb bin) by its best HSP translation
            hsps["bin"] = hsps.s + ":" + (hsps[["ss", "se"]].min(axis=1) // 5000).astype(str)
            for b, grp in hsps.sort_values("bs", ascending=False).groupby("bin", sort=False):
                top = grp.iloc[0]
                fq = W / "tmp_q.faa"
                write_fasta(fq, [("q", top.sseq)])
                cls = W / "tmp_cls.tsv"
                run(f"{NICE} diamond blastp -q {fq} -d {W/'ref_classify.dmnd'} --ultra-sensitive -e 10 -k 5 "
                    f"--threads {THREADS} --quiet --outfmt 6 sseqid bitscore pident -o {cls}")
                lines = [l.split("\t") for l in open(cls)] if cls.stat().st_size else []
                assigned = lines[0][0].split("|")[0] if lines else "none"
                second = next((l for l in lines if l[0].split("|")[0] != assigned), None)
                gen_rows.append(dict(gene=g, genome=gsid, locus=b, best_query=top.q, best_bits=top.bs,
                                     best_evalue=top.ev, pident=top.pid, aln_len=top.len,
                                     q_span=f"{top.qs}-{top.qe}", s_span=f"{top.ss}-{top.se}",
                                     assigned_to=assigned, assign_bits=float(lines[0][1]) if lines else 0,
                                     runner_up=(second[0].split("|")[0] if second else ""),
                                     runner_up_bits=(float(second[1]) if second else 0)))
    df_g = pd.DataFrame(gen_rows)
    df_g.to_csv(OUT / "a01_genome_tblastn_acari_queries.tsv", sep="\t", index=False)
    print("\nGenome tblastn with trimmed acariform queries (loci with E<=1e-3), reassigned by best reference:")
    print(df_g.sort_values(["gene", "genome", "best_bits"], ascending=[True, True, False])
          .groupby(["gene", "genome"]).head(3).to_string(index=False))


if __name__ == "__main__":
    main()
