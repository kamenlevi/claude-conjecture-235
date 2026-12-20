#!/usr/bin/env python3
"""
Step 7b: Clean Sequential (1-stream-at-a-time, zero ENA rate-limiting!) Raw Unfiltered
DNA WGS Audit for POLE1 N-cat, C-noncat (1201-2000), and CysB-tail (2001-2286) +
POLE2, POLE3, POLE4, CTF18, DCC1, CTF8 (using clean non-fused CTF8!) + positive controls
(POLD1, POLD2, POLA1, MCM2, PSF1).

Streams 250 MB compressed raw WGS FASTQ per run (~5-8M raw reads = ~15-25x mite genome depth!)
over HTTPS from ENA with automatic retries and exact read counting.
"""
import os
import subprocess
import time
import pandas as pd

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-235"
HMM_DIR = os.path.join(BASE, "data", "hmms")
SEED_DIR = os.path.join(BASE, "data", "seeds")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "raw_dna_clean")
os.makedirs(OUT_DIR, exist_ok=True)

# Clean non-fused DB (exclude bicistronic tick CTF8-DERPC fusions XP_029848686.2 & XP_037513786.1!)
DB_GENES = [
    "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
    "POLE2", "POLE3", "POLE4",
    "CTF18", "DCC1", "CTF8",
    "CHRAC15",
    "POLD1", "POLD2", "POLA1", "MCM2", "PSF1",
]
DECOY_GENES = ["REV3L", "NFYB", "NFYC", "DR1", "DRAP1", "RFC1", "RFC2", "RFC3", "RFC4", "RFC5", "RAD17", "ATAD5"]

RUNS = [
    ("Tur_WGS", "SRR22077240", "Tetranychus urticae",           "Acariformes_Trombidiformes", "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/040/SRR22077240/SRR22077240_1.fastq.gz", 220_000_000),
    ("Dpt_WGS", "SRR7617918",  "Dermatophagoides pteronyssinus","Acariformes_Astigmata",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR761/008/SRR7617918/SRR7617918_1.fastq.gz",   220_000_000),
    ("Dfa_WGS", "SRR3098964",  "Dermatophagoides farinae",      "Acariformes_Astigmata",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR309/004/SRR3098964/SRR3098964_1.fastq.gz",   220_000_000),
    ("Btr_WGS", "SRR13742053", "Blomia tropicalis",             "Acariformes_Astigmata",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/053/SRR13742053/SRR13742053_1.fastq.gz", 220_000_000),
    ("Hru_WGS", "ERR15977476", "Hypochthonius rufulus",         "Acariformes_Enarthronota",   "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR159/076/ERR15977476/ERR15977476_1.fastq.gz", 220_000_000),
    ("Vde_WGS", "SRR11497757", "Varroa destructor",             "Control_Parasitiformes",     "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR114/057/SRR11497757/SRR11497757_1.fastq.gz", 220_000_000),
]


def read_fa(p):
    d, k, b = {}, None, []
    for l in open(p):
        l = l.strip()
        if not l: continue
        if l.startswith(">"):
            if k: d[k] = "".join(b)
            k, b = l[1:].split()[0], []
        else: b.append(l)
    if k: d[k] = "".join(b)
    return d


def build_clean_db():
    faa = os.path.join(OUT_DIR, "clean_chelicerate_db.faa")
    dmnd = os.path.join(OUT_DIR, "clean_chelicerate_db.dmnd")
    hseqs = read_fa(os.path.join(SEED_DIR, "human_replisome_extended.faa"))
    n = 0
    with open(faa, "w") as f:
        for g in DB_GENES:
            p = os.path.join(HMM_DIR, f"{g}_chelicerate.faa")
            if os.path.exists(p):
                for k, v in read_fa(p).items():
                    # Exclude bicistronic tick CTF8-DERPC readthrough fusions (>200 aa)!
                    if g == "CTF8" and len(v) > 200:
                        continue
                    f.write(f">{g}|{k}\n{v}\n")
                    n += 1
        for dg in DECOY_GENES:
            for k, v in hseqs.items():
                if k.split("|")[0] == dg:
                    f.write(f">DECOY_{dg}|{k}\n{v}\n")
                    n += 1
    subprocess.run(f"diamond makedb --in '{faa}' -d '{dmnd}' --threads 2 --quiet", shell=True, check=True)
    print(f"Built clean non-fused DB ({n} sequences)")
    return dmnd


def main():
    dmnd = build_clean_db()
    rows = []
    for label, acc, sp, clade, mod, url, max_bytes in RUNS:
        out_tsv = os.path.join(OUT_DIR, f"{label}_{acc}_hits.tsv")
        cnt_txt = os.path.join(OUT_DIR, f"{label}_{acc}_reads.txt")
        gz_tmp = os.path.join(OUT_DIR, f"{label}_{acc}_slice.fastq.gz")

        # Download 220 MB slice cleanly (with retry), count + diamond locally on 14 threads, delete slice immediately!
        n_reads = 0
        if os.path.exists(cnt_txt) and os.path.getsize(cnt_txt) > 0:
            n_reads = int(open(cnt_txt).read().strip())
        if n_reads < 100000:
            for attempt in range(3):
                r = subprocess.run(
                    f"curl -sL --retry 3 --max-time 240 --range 0-{max_bytes-1} -o '{gz_tmp}' '{url}'",
                    shell=True
                )
                if os.path.exists(gz_tmp) and os.path.getsize(gz_tmp) > 5_000_000:
                    break
                time.sleep(3)
            cmd = (
                f"(gzip -dc '{gz_tmp}' 2>/dev/null || true) | "
                f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/.venv/bin/python3 "
                f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/scripts/fastq_sanitize.py '{cnt_txt}' | "
                f"diamond blastx -d '{dmnd}' -o '{out_tsv}' "
                f"--sensitive -e 1e-4 --max-target-seqs 5 --threads 14 --quiet "
                f"--outfmt 6 qseqid sseqid pident length evalue bitscore qseq"
            )
            subprocess.run(["bash", "-c", cmd], check=False)
            if os.path.exists(gz_tmp):
                os.remove(gz_tmp)
            n_reads = int(open(cnt_txt).read().strip()) if os.path.exists(cnt_txt) else 0

        # Parse family-specific best hits (>=40 bits, E<=1e-4, >=5-bit margin over competing family!)
        best, sec = {}, {}
        if os.path.exists(out_tsv):
            for line in open(out_tsv):
                p = line.rstrip("\n").split("\t")
                if len(p) < 7: continue
                qid, gene = p[0], p[1].split("|")[0]
                pident, alen, ev, bs, qseq = float(p[2]), int(p[3]), float(p[4]), float(p[5]), p[6]
                if qid not in best or bs > best[qid][1]:
                    if qid in best and best[qid][0] != gene:
                        sec[qid] = best[qid]
                    best[qid] = (gene, bs, ev, pident, alen, p[1], qseq)
                elif gene != best[qid][0]:
                    if qid not in sec or bs > sec[qid][1]:
                        sec[qid] = (gene, bs, ev, pident, alen, p[1], qseq)

        counts = {g: 0 for g in DB_GENES}
        pole1_hits = []
        for qid, b in best.items():
            gene, bs, ev, pident, alen, subj, qseq = b
            if gene not in counts or bs < 40.0 or ev > 1e-4:
                continue
            s = sec.get(qid)
            if s is not None:
                same_fam = (gene.startswith("POLE1_") and s[0].startswith("POLE1_"))
                if not same_fam and (bs - s[1]) < 5.0:
                    continue
            counts[gene] += 1
            if gene.startswith("POLE1_") or gene in ("POLE4", "DCC1", "CTF8"):
                pole1_hits.append((qid, gene, bs, ev, pident, alen, subj, qseq))

        if pole1_hits:
            pd.DataFrame(pole1_hits, columns=["read_id", "gene", "bitscore", "evalue", "pident", "alen", "subject", "qseq"]).to_csv(
                os.path.join(OUT_DIR, f"{label}_{acc}_pole1_cands.tsv"), sep="\t", index=False
            )

        row = {"label": label, "run": acc, "species": sp, "clade": clade, "reads_scanned": n_reads}
        row.update(counts)
        rows.append(row)
        print(f"  [{label:8s}] {sp:28s} ({n_reads:>9,d} reads) | POLE1(N/C/Tail)={counts['POLE1_Ncat']:4d}/{counts['POLE1_Cnoncat']:4d}/{counts['POLE1_CysBtail']:3d} "
              f"| P2={counts['POLE2']:3d} P3={counts['POLE3']:3d} P4={counts['POLE4']:3d} C18={counts['CTF18']:3d} DCC1={counts['DCC1']:3d} C8={counts['CTF8']:3d} "
              f"| POLD1={counts['POLD1']:4d} POLA1={counts['POLA1']:4d} MCM2={counts['MCM2']:4d}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES_DIR, "07b_clean_raw_dna_cterm_summary.tsv"), sep="\t", index=False)
    print("\n=== CLEAN RAW UNFILTERED DNA WGS SUMMARY (ALL 3 POLE1 DOMAINS!) ===")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
