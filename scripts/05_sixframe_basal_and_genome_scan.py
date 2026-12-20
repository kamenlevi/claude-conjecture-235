#!/usr/bin/env python3
"""
Step 5: Six-frame genomic tblastn scan across ALL 18 downloaded genomes — including
unannotated basal Acariformes (Endeostigmata: Osperalycus & Speleorchestes;
Enarthronota: Hypochthonius rufulus; Desmonomata: Nothrus & Archegozetes;
Eupodoidea: Halotydeus; Eriophyoidea: Aculops & Fragariocoptes;
Heterostigmata: Polyphagotarsonemus), chromosome-level RefSeq Acariformes,
and Parasitiformes positive controls (Galendromus & Varroa) — using CHELICERATE
queries (Solifugae + Parasitiformes + Human) + reciprocal-best-hit paralog verification!
"""
import concurrent.futures
import os
import subprocess
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
SEED_DIR = os.path.join(BASE, "data", "seeds")
PROT_DIR = os.path.join(BASE, "data", "proteomes")
GEN_DIR = os.path.join(BASE, "data", "genomes")
HMM_DIR = os.path.join(BASE, "data", "hmms")
RES_DIR = os.path.join(BASE, "results")
TMP_DIR = os.path.join(RES_DIR, "tblastn_tmp")
os.makedirs(TMP_DIR, exist_ok=True)

TARGET_GENES = [
    "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
    "POLE2", "POLE3", "POLE4",
    "CTF18", "DCC1", "CTF8",
    "CHRAC15",
    "POLD1", "POLD2", "POLD3", "POLD4",
    "POLA1", "MCM2", "PSF1", "PCNA",
]


def run_cmd(cmd, check=True):
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if check and res.returncode != 0:
        raise RuntimeError(f"CMD failed ({res.returncode}): {cmd}\n{res.stderr[:500]}")
    return res


def read_fasta(path):
    seqs = {}
    name, buf = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def build_chelicerate_query_fasta():
    """Assemble query FASTA with Solifugae (Pju_jud), Parasitiformes (Goc_occ, Isc_sca), and Human sequences."""
    q_path = os.path.join(TMP_DIR, "chelicerate_tblastn_queries.faa")
    out = []
    for g in TARGET_GENES:
        hmm_faa = os.path.join(HMM_DIR, f"{g}_chelicerate.faa")
        if os.path.exists(hmm_faa):
            seqs = read_fasta(hmm_faa)
            # Pick HUMAN, Pju_jud (Solifugae), Goc_occ (Galendromus), Vde_des (Varroa), Isc_sca (Ixodes)
            picked = []
            for pref in ("HUMAN_", "Pju_jud_", "Goc_occ_", "Vde_des_", "Isc_sca_"):
                for k, v in seqs.items():
                    if k.startswith(pref):
                        picked.append((f"{g}|{k}", v))
                        break
            if not picked:
                for k, v in list(seqs.items())[:3]:
                    picked.append((f"{g}|{k}", v))
            out.extend(picked)
        else:
            # fallback to human
            hseqs = read_fasta(os.path.join(SEED_DIR, "human_replisome_extended.faa"))
            for k, v in hseqs.items():
                if k.split("|")[0] == g:
                    out.append((f"{g}|HUMAN_{g}", v))
                    break
    with open(q_path, "w") as f:
        for k, v in out:
            f.write(f">{k}\n{v}\n")
    print(f"Built {len(out)} chelicerate+human tblastn queries in {q_path}")
    return q_path


def scan_one_genome(row, q_fasta, seeds_dmnd):
    sid = row["short_id"]
    acc = row["accession"]
    gen_fna = os.path.join(GEN_DIR, f"{sid}_{acc}.fna")
    if not os.path.exists(gen_fna) or os.path.getsize(gen_fna) < 100000:
        return None

    # Make blast nucleotide DB if needed
    db_prefix = os.path.join(TMP_DIR, f"{sid}_nucldb")
    if not os.path.exists(db_prefix + ".nhr") and not os.path.exists(db_prefix + ".nal"):
        run_cmd(f"makeblastdb -in '{gen_fna}' -dbtype nucl -out '{db_prefix}' > /dev/null")

    out_tsv = os.path.join(TMP_DIR, f"{sid}_tblastn.tsv")
    # Include translated subject sequence (sseq) so we can immediately reverse-BLAST every hit!
    run_cmd(
        f"tblastn -query '{q_fasta}' -db '{db_prefix}' -out '{out_tsv}' "
        f"-evalue 1e-3 -seg no -max_target_seqs 10 -num_threads 4 "
        f"-outfmt '6 qseqid sseqid pident length qlen sstart send evalue bitscore sseq'"
    )

    # Parse top 3 hits per gene and reverse-verify their translated peptides against human_replisome_extended.dmnd
    hits_by_gene = {}
    if os.path.exists(out_tsv) and os.path.getsize(out_tsv) > 0:
        with open(out_tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                gene = p[0].split("|")[0]
                sseqid = p[1]
                pident = float(p[2])
                alen = int(p[3])
                qlen = int(p[4])
                sstart, send = int(p[5]), int(p[6])
                ev = float(p[7])
                bs = float(p[8])
                pep = p[9].replace("-", "").replace("*", "X")
                hits_by_gene.setdefault(gene, []).append((bs, ev, pident, alen, qlen, sseqid, sstart, send, pep))

    # Write top candidate translated peptides for reverse verification
    cand_faa = os.path.join(TMP_DIR, f"{sid}_rev_cands.faa")
    top_cands = []
    with open(cand_faa, "w") as f:
        for g, hlist in hits_by_gene.items():
            # Deduplicate by contig+region, keep top 5 by bitscore
            hlist.sort(key=lambda x: -x[0])
            seen = set()
            kept = 0
            for idx, h in enumerate(hlist):
                key = (h[5], h[6] // 2000)
                if key in seen:
                    continue
                seen.add(key)
                cid = f"{g}__hit{kept}"
                f.write(f">{cid}\n{h[8]}\n")
                top_cands.append((g, cid, h))
                kept += 1
                if kept >= 5:
                    break

    rev_best = {}
    if top_cands:
        rev_tsv = os.path.join(TMP_DIR, f"{sid}_rev.tsv")
        run_cmd(
            f"diamond blastp -q '{cand_faa}' -d '{seeds_dmnd}' -o '{rev_tsv}' "
            f"--ultra-sensitive -e 1e-1 --max-target-seqs 5 --threads 2 --quiet "
            f"--outfmt 6 qseqid sseqid bitscore evalue"
        )
        if os.path.exists(rev_tsv) and os.path.getsize(rev_tsv) > 0:
            with open(rev_tsv) as f:
                for line in f:
                    p = line.strip().split("\t")
                    cid = p[0]
                    hgene = p[1].split("|")[0]
                    if hgene in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLA1_Ctail", "POLD1_Ctail"):
                        continue
                    bs = float(p[2])
                    if cid not in rev_best or bs > rev_best[cid][1]:
                        rev_best[cid] = (hgene, bs)

    # Summarize best verified RBH hit per gene
    summary = {}
    for g in TARGET_GENES:
        base_g = "POLE1" if g.startswith("POLE1_") else g
        best_rbh = None
        best_raw = None
        for cg, cid, h in top_cands:
            if cg != g:
                continue
            rb = rev_best.get(cid, ("NONE", 0.0))
            if best_raw is None or h[0] > best_raw[0]:
                best_raw = (h[0], h[1], h[2], h[3], h[5], h[6], h[7], rb[0], rb[1])
            if rb[0] == base_g:
                if best_rbh is None or h[0] > best_rbh[0]:
                    best_rbh = (h[0], h[1], h[2], h[3], h[5], h[6], h[7], rb[0], rb[1])
        summary[g] = (best_rbh, best_raw)

    print(f"  Scanned {sid:8s} ({row['species']:28s}) [{row['suborder']}]", flush=True)
    return (sid, summary)


def main():
    q_fasta = build_chelicerate_query_fasta()
    seeds_dmnd = os.path.join(SEED_DIR, "human_replisome_extended.faa.dmnd")
    manifest = pd.read_csv(os.path.join(RES_DIR, "03_panel_manifest.tsv"), sep="\t")
    gen_df = manifest[manifest["want_gen"] == True].copy()
    print(f"Running six-frame chelicerate tblastn across {len(gen_df)} genomes (4 parallel workers x 4 threads)...")

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(scan_one_genome, row, q_fasta, seeds_dmnd) for _, row in gen_df.iterrows()]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            if res:
                results[res[0]] = res[1]

    rows = []
    for _, srow in gen_df.iterrows():
        sid = srow["short_id"]
        if sid not in results:
            continue
        for g in TARGET_GENES:
            rbh, raw = results[sid][g]
            rows.append({
                "short_id": sid, "accession": srow["accession"], "species": srow["species"],
                "group": srow["group"], "suborder": srow["suborder"], "gene": g,
                "rbh_bitscore": rbh[0] if rbh else 0.0,
                "rbh_evalue": rbh[1] if rbh else 1.0,
                "rbh_pident": rbh[2] if rbh else 0.0,
                "rbh_alen": rbh[3] if rbh else 0,
                "rbh_contig": rbh[4] if rbh else "",
                "rbh_start": rbh[5] if rbh else 0,
                "rbh_end": rbh[6] if rbh else 0,
                "raw_bitscore": raw[0] if raw else 0.0,
                "raw_rev_gene": raw[7] if raw else "NONE",
            })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES_DIR, "05_sixframe_genome_tblastn.tsv"), sep="\t", index=False)

    print("\n=== SIX-FRAME GENOME TBLASTN (RBH-VERIFIED BITSCORES; '.' = NONE / <35 BITS) ===")
    df["disp"] = np.where((df["rbh_bitscore"] >= 35.0) & (df["rbh_evalue"] <= 1e-4), df["rbh_bitscore"].round(0).astype(int).astype(str), ".")
    piv = df.pivot(index=["group", "suborder", "species"], columns="gene", values="disp")[TARGET_GENES]
    print(piv.to_string())
    print("\nDONE Step 5 six-frame basal + chromosome genome scan!")


if __name__ == "__main__":
    main()
