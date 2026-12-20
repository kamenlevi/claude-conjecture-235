#!/usr/bin/env python3
"""
Step 7: Direct Raw Unfiltered DNA & RNA Read Audit (HTTPS byte-range streaming from ENA)
Closes ALL THREE raw-read / clade limitations admitted in Anthropic Conjecture #235:
  1. Raw unfiltered WGS DNA search covering ALL THREE POLE1 domains:
     POLE1_Ncat (1-1200), POLE1_Cnoncat (1201-2000, NEVER checked in raw DNA by Anthropic!),
     and POLE1_CysBtail (2001-2286), PLUS POLE2, POLE3, POLE4, CTF18, DCC1, CTF8,
     with POLD1, POLD2, POLA1, MCM2, PSF1 as same-run positive controls!
  2. Forensic audit of the recurring Blomia tropicalis POLE1 tail (PRJNA702011 RNA + DNA + PacBio + ONT).
  3. Untested basal/divergent Acariformes (Bdellidae snout mite, Demodex, Enarthronota) +
     Sister-Order Outgroup (Solifugae camel spider) + Parasitiformes WGS control (Varroa).
"""
import concurrent.futures
import os
import subprocess
import pandas as pd

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-235"
HMM_DIR = os.path.join(BASE, "data", "hmms")
SEED_DIR = os.path.join(BASE, "data", "seeds")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "raw_read_audit")
os.makedirs(OUT_DIR, exist_ok=True)

# (label, acc, species, clade, modality, url, max_gz_bytes)
# 250 MB compressed Illumina FASTQ ~ 6-10M reads (~1.0-1.5 Gb = 15-25x genome coverage of a 60-90 Mb mite!)
RUNS = [
    ("Tur_WGS",   "SRR22077240", "Tetranychus urticae",          "Acariformes_Trombidiformes", "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/040/SRR22077240/SRR22077240_1.fastq.gz", 250_000_000),
    ("Dpt_WGS",   "SRR7617918",  "Dermatophagoides pteronyssinus","Acariformes_Astigmata",     "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR761/008/SRR7617918/SRR7617918_1.fastq.gz",   250_000_000),
    ("Dfa_WGS",   "SRR3098964",  "Dermatophagoides farinae",     "Acariformes_Astigmata",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR309/004/SRR3098964/SRR3098964_1.fastq.gz",   250_000_000),
    ("Btr_WGS_IL","SRR13742052", "Blomia tropicalis",            "Acariformes_Astigmata",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/052/SRR13742052/SRR13742052_1.fastq.gz", 250_000_000),
    ("Btr_WGS_PB","SRR13742051", "Blomia tropicalis",            "Acariformes_Astigmata",      "WGS_PacBio",   "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/051/SRR13742051/SRR13742051_subreads.fastq.gz", 300_000_000),
    ("Btr_WGS_ON","SRR26067960", "Blomia tropicalis",            "Acariformes_Astigmata",      "WGS_ONT",      "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR260/060/SRR26067960/SRR26067960_1.fastq.gz", 300_000_000),
    ("Btr_RNA1",  "SRR13742047", "Blomia tropicalis",            "Acariformes_Astigmata",      "RNA_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/047/SRR13742047/SRR13742047_1.fastq.gz", 250_000_000),
    ("Btr_RNA2",  "SRR13742048", "Blomia tropicalis",            "Acariformes_Astigmata",      "RNA_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/048/SRR13742048/SRR13742048_1.fastq.gz", 250_000_000),
    ("Nli_Bdell", "SRR3932788",  "Neomolgus littoralis",         "Acariformes_Bdellidae",      "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR393/008/SRR3932788/SRR3932788_1.fastq.gz",    60_000_000),
    ("Dfo_Demod", "SRR8351662",  "Demodex folliculorum",         "Acariformes_Demodicidae",    "RNA_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/002/SRR8351662/SRR8351662_1.fastq.gz",   250_000_000),
    ("Hru_Enart", "SRR4039020",  "Hypochthonius rufulus",        "Acariformes_Enarthronota",   "RNA_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR403/000/SRR4039020/SRR4039020_1.fastq.gz",   250_000_000),
    ("Vde_WGS",   "SRR11497757", "Varroa destructor",            "Control_Parasitiformes",     "WGS_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR114/057/SRR11497757/SRR11497757_1.fastq.gz", 250_000_000),
    ("Gsu_Solif", "SRR22177533", "Galeodes sulfuripes",          "Control_Solifugae",          "RNA_Illumina", "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR221/033/SRR22177533/SRR22177533_1.fastq.gz", 250_000_000),
]

DB_GENES = [
    "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
    "POLE2", "POLE3", "POLE4",
    "CTF18", "DCC1", "CTF8",
    "CHRAC15",
    "POLD1", "POLD2", "POLA1", "MCM2", "PSF1",
]
DECOY_GENES = ["REV3L", "NFYB", "NFYC", "DR1", "DRAP1", "RFC1", "RFC2", "RFC3", "RFC4", "RFC5", "RAD17", "ATAD5"]


def read_fa(path):
    d, k, b = {}, None, []
    with open(path) as f:
        for l in f:
            l = l.strip()
            if not l: continue
            if l.startswith(">"):
                if k: d[k] = "".join(b)
                k, b = l[1:].split()[0], []
            else: b.append(l)
    if k: d[k] = "".join(b)
    return d


def build_chelicerate_rawread_db():
    faa = os.path.join(OUT_DIR, "chelicerate_rawread_db.faa")
    dmnd = os.path.join(OUT_DIR, "chelicerate_rawread_db.dmnd")
    if os.path.exists(dmnd) and os.path.getsize(dmnd) > 50000:
        return dmnd
    hseqs = read_fa(os.path.join(SEED_DIR, "human_replisome_extended.faa"))
    nseq = 0
    with open(faa, "w") as f:
        for g in DB_GENES:
            p = os.path.join(HMM_DIR, f"{g}_chelicerate.faa")
            if os.path.exists(p):
                seqs = read_fa(p)
                for k, v in seqs.items():
                    f.write(f">{g}|{k}\n{v}\n")
                    nseq += 1
        for dg in DECOY_GENES:
            for k, v in hseqs.items():
                if k.split("|")[0] == dg:
                    f.write(f">DECOY_{dg}|{k}\n{v}\n")
                    nseq += 1
    subprocess.run(f"diamond makedb --in '{faa}' -d '{dmnd}' --threads 2 --quiet", shell=True, check=True)
    print(f"Built chelicerate raw-read DIAMOND DB: {nseq} sequences -> {dmnd}")
    return dmnd


def process_one_run(run_tuple, dmnd):
    label, acc, sp, clade, mod, url, max_bytes = run_tuple
    out_tsv = os.path.join(OUT_DIR, f"{label}_{acc}_hits.tsv")
    cnt_txt = os.path.join(OUT_DIR, f"{label}_{acc}_readcount.txt")
    cand_tsv = os.path.join(OUT_DIR, f"{label}_{acc}_pole1_reads.tsv")

    if not (os.path.exists(out_tsv) and os.path.exists(cnt_txt) and os.path.getsize(cnt_txt) > 0):
        fs_flag = "-F 15 --range-culling" if mod in ("WGS_PacBio", "WGS_ONT") else ""
        # Stream exact byte range over HTTPS -> gunzip -> sanitize to complete 4-line FASTQ records & count reads -> diamond blastx!
        cmd = (
            f"curl -sL --retry 3 --range 0-{max_bytes-1} '{url}' | "
            f"(gzip -dc 2>/dev/null || true) | "
            f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/.venv/bin/python3 "
            f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/scripts/fastq_sanitize.py '{cnt_txt}' | "
            f"diamond blastx -d '{dmnd}' -o '{out_tsv}' "
            f"--sensitive {fs_flag} -e 1e-4 --max-target-seqs 5 --threads 4 --quiet "
            f"--outfmt 6 qseqid sseqid pident length evalue bitscore qseq"
        )
        subprocess.run(["bash", "-c", cmd], check=False)

    n_reads = int(open(cnt_txt).read().strip()) if (os.path.exists(cnt_txt) and os.path.getsize(cnt_txt) > 0) else 0

    best_per_read = {}
    second_per_read = {}
    if os.path.exists(out_tsv) and os.path.getsize(out_tsv) > 0:
        with open(out_tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 7: continue
                qid = p[0]
                gene = p[1].split("|")[0]
                pident, alen, ev, bs, qseq = float(p[2]), int(p[3]), float(p[4]), float(p[5]), p[6]
                if qid not in best_per_read or bs > best_per_read[qid][1]:
                    if qid in best_per_read and best_per_read[qid][0] != gene:
                        second_per_read[qid] = best_per_read[qid]
                    best_per_read[qid] = (gene, bs, ev, pident, alen, p[1], qseq)
                elif gene != best_per_read[qid][0]:
                    if qid not in second_per_read or bs > second_per_read[qid][1]:
                        second_per_read[qid] = (gene, bs, ev, pident, alen, p[1], qseq)

    counts = {g: 0 for g in DB_GENES}
    pole1_cands = []
    for qid, b in best_per_read.items():
        gene, bs, ev, pident, alen, sseqid, qseq = b
        if gene not in counts or bs < 40.0 or ev > 1e-4:
            continue
        sec = second_per_read.get(qid)
        if sec is not None:
            sec_g = sec[0]
            same_fam = (gene.startswith("POLE1_") and sec_g.startswith("POLE1_"))
            if not same_fam and (bs - sec[1]) < 5.0:
                continue
        counts[gene] += 1
        if gene.startswith("POLE1_") or gene in ("POLE4", "DCC1", "CTF8"):
            pole1_cands.append((qid, gene, bs, ev, pident, alen, sseqid, qseq))

    if pole1_cands:
        pd.DataFrame(pole1_cands, columns=["read_id", "gene", "bitscore", "evalue", "pident", "alen", "subject", "qseq"]).to_csv(
            cand_tsv, sep="\t", index=False
        )

    row = {"label": label, "run": acc, "species": sp, "clade": clade, "modality": mod, "reads_scanned": n_reads}
    row.update(counts)
    print(f"  [{label:10s}] {sp:28s} ({n_reads:>9,d} reads) | POLE1(N/C/Tail)={counts['POLE1_Ncat']:4d}/{counts['POLE1_Cnoncat']:4d}/{counts['POLE1_CysBtail']:3d} "
          f"| POLE2={counts['POLE2']:4d} POLE4={counts['POLE4']:3d} CTF18={counts['CTF18']:4d} DCC1={counts['DCC1']:4d} "
          f"| POLD1={counts['POLD1']:5d} POLA1={counts['POLA1']:5d} MCM2={counts['MCM2']:5d}", flush=True)
    return row


def main():
    dmnd = build_chelicerate_rawread_db()
    print(f"Streaming {len(RUNS)} raw unfiltered DNA & RNA runs via ENA HTTPS (3 concurrent streams)...")
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(process_one_run, r, dmnd) for r in RUNS]
        for fut in concurrent.futures.as_completed(futs):
            rows.append(fut.result())

    order = {r[0]: i for i, r in enumerate(RUNS)}
    rows.sort(key=lambda x: order[x["label"]])
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES_DIR, "07_raw_read_cterm_audit_summary.tsv"), sep="\t", index=False)
    print("\n=== STEP 7 RAW READ AUDIT SUMMARY ===")
    cols = ["label", "species", "modality", "reads_scanned", "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1", "CTF8", "POLD1", "POLA1", "MCM2"]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
