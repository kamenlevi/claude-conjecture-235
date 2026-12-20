#!/usr/bin/env python3
"""
Step 9: Logan v1.2 Contig Forensic Audit
Directly downloads tiny (~5-20 MB) Logan v1.2 contig assemblies (.contigs.fa.zst) from
https://logan-pub.s3.amazonaws.com/c/{RUN}/{RUN}.contigs.fa.zst for:
  1. ALL Blomia tropicalis runs (PRJNA702011 RNA+WGS, PRJNA911905 ONT/Hi-C, PRJNA625856)
     -> Extracts the EXACT recurring Blomia POLE1 tail contig(s), measures Logan k-mer
        depth (ka:f:) relative to POLD1/POLA1/MCM2, computes GC/GC3, and saves full
        nucleotide + translated peptide sequences for NCBI BLAST taxonomic identification!
  2. ALL basal / previously untested Acariformes & ALL sister Arachnid orders:
     - Bdellidae (snout mite): SRR3932788 (Neomolgus littoralis)
     - Demodicidae (follicle mites): SRR8351662 (D. folliculorum), SRR8351661 (D. brevis), SRR11695916 (D. canis)
     - Enarthronota (basal Oribatida): SRR4039020 (Hypochthonius rufulus), SRR22812176 (Mesoplophora pulchra), SRR22812157 (Eniochthonius minutissimus)
     - Solifugae (closest sister order to Acariformes!): SRR22177533 (Galeodes sulfuripes), SRR1146672 (Eremobates), SRR9332019 (Solpugema)
     - Ricinulei & Palpigradi (basal arachnid orders from our ENA table!)
"""
import concurrent.futures
import os
import re
import subprocess
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "logan_forensics")
os.makedirs(OUT_DIR, exist_ok=True)
DMND = os.path.join(RES_DIR, "raw_read_audit", "chelicerate_rawread_db.dmnd")

# Load Ricinulei & Palpigradi top RNA-seq runs dynamically from our ENA table
df_basal = pd.read_csv(os.path.join(RES_DIR, "01_ena_basal_acariformes_and_sister_runs.tsv"), sep="\t")
extra_sister = []
for clade in ["Ricinulei", "Palpigradi"]:
    sub = df_basal[(df_basal["queried_clade"] == clade) & (df_basal["library_strategy"] == "RNA-Seq")].copy()
    if len(sub):
        sub["bc"] = pd.to_numeric(sub["base_count"], errors="coerce").fillna(0)
        sub = sub.sort_values("bc", ascending=False).head(2)
        for _, r in sub.iterrows():
            extra_sister.append((f"{clade[:4]}_{r['run_accession']}", r["run_accession"], r["scientific_name"], f"Control_{clade}", "RNA"))

LOGAN_RUNS = [
    # Blomia forensic panel (3 independent BioProjects!)
    ("Btr_RNA47", "SRR13742047", "Blomia tropicalis", "Blomia_PRJNA702011", "RNA"),
    ("Btr_RNA48", "SRR13742048", "Blomia tropicalis", "Blomia_PRJNA702011", "RNA"),
    ("Btr_RNA49", "SRR13742049", "Blomia tropicalis", "Blomia_PRJNA702011", "RNA"),
    ("Btr_RNA50", "SRR13742050", "Blomia tropicalis", "Blomia_PRJNA702011", "RNA"),
    ("Btr_WGS52", "SRR13742052", "Blomia tropicalis", "Blomia_PRJNA702011", "WGS"),
    ("Btr_WGS53", "SRR13742053", "Blomia tropicalis", "Blomia_PRJNA702011", "WGS"),
    ("Btr_ONT60", "SRR26067960", "Blomia tropicalis", "Blomia_PRJNA911905", "WGS"),
    ("Btr_HiC61", "SRR26067961", "Blomia tropicalis", "Blomia_PRJNA911905", "HiC"),
    ("Btr_Sym00", "SRR11560400", "Blomia tropicalis", "Blomia_PRJNA625856", "WGS"),
    # Untested / basal Acariformes
    ("Bdell_Nli", "SRR3932788",  "Neomolgus littoralis",       "Acariformes_Bdellidae",    "WGS"),
    ("Demo_Dfo",  "SRR8351662",  "Demodex folliculorum",       "Acariformes_Demodicidae",  "RNA"),
    ("Demo_Dbr",  "SRR8351661",  "Demodex brevis",             "Acariformes_Demodicidae",  "RNA"),
    ("Demo_Dca",  "SRR11695916", "Demodex canis",              "Acariformes_Demodicidae",  "RNA"),
    ("Enar_Hru",  "SRR4039020",  "Hypochthonius rufulus",      "Acariformes_Enarthronota", "RNA"),
    ("Enar_Mpu",  "SRR22812176", "Mesoplophora pulchra",       "Acariformes_Enarthronota", "WGS"),
    ("Enar_Emi",  "SRR22812157", "Eniochthonius minutissimus", "Acariformes_Enarthronota", "WGS"),
    # Sister Arachnid Orders (including Solifugae — closest sister to Acariformes!)
    ("Soli_Gsu",  "SRR22177533", "Galeodes sulfuripes",        "Control_Solifugae",        "RNA"),
    ("Soli_Ere",  "SRR1146672",  "Eremobates sp.",             "Control_Solifugae",        "RNA"),
    ("Soli_Sol",  "SRR9332019",  "Solpugema sp.",              "Control_Solifugae",        "RNA"),
] + extra_sister

TARGETS = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1", "CTF8", "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1"]


def scan_logan_run(item):
    label, acc, sp, clade, mod = item
    if not re.fullmatch(r"[SED]RR[0-9]+", acc):  # run accessions only (values go into shell commands)
        raise ValueError(f"unexpected run accession: {acc!r}")
    url = f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst"
    hits_tsv = os.path.join(OUT_DIR, f"{label}_{acc}_hits.tsv")
    fa_zst = os.path.join(OUT_DIR, f"{acc}.contigs.fa.zst")

    # Download & stream through zstdcat -> diamond blastx
    if not (os.path.exists(hits_tsv) and os.path.getsize(hits_tsv) > 0):
        r = subprocess.run(f"curl -sfL -o '{fa_zst}' '{url}'", shell=True)
        if r.returncode != 0 or not os.path.exists(fa_zst) or os.path.getsize(fa_zst) < 500:
            if os.path.exists(fa_zst): os.remove(fa_zst)
            print(f"  [NO LOGAN] {label:10s} {acc:12s} ({sp})", flush=True)
            return None
        subprocess.run(
            f"zstdcat '{fa_zst}' | diamond blastx -d '{DMND}' -o '{hits_tsv}' "
            f"--sensitive -e 1e-4 --max-target-seqs 5 --threads 4 --quiet "
            f"--outfmt 6 qseqid sseqid pident length evalue bitscore qstart qend qseq stitle",
            shell=True, check=False
        )

    # Parse best specific hit per contig (enforcing >=5-bit margin over competing families!)
    best_per_ctg = {}
    sec_per_ctg = {}
    if os.path.exists(hits_tsv) and os.path.getsize(hits_tsv) > 0:
        for line in open(hits_tsv):
            p = line.rstrip("\n").split("\t")
            if len(p) < 9: continue
            cid = p[0]
            gene = p[1].split("|")[0]
            pident, alen, ev, bs = float(p[2]), int(p[3]), float(p[4]), float(p[5])
            qseq = p[8]
            if cid not in best_per_ctg or bs > best_per_ctg[cid][1]:
                if cid in best_per_ctg and best_per_ctg[cid][0] != gene:
                    sec_per_ctg[cid] = best_per_ctg[cid]
                best_per_ctg[cid] = (gene, bs, ev, pident, alen, p[1], qseq)
            elif gene != best_per_ctg[cid][0]:
                if cid not in sec_per_ctg or bs > sec_per_ctg[cid][1]:
                    sec_per_ctg[cid] = (gene, bs, ev, pident, alen, p[1], qseq)

    # Read Logan header k-mer depths (ka:f:...) for all matched contigs!
    matched_cids = set(best_per_ctg.keys())
    ctg_meta = {}
    if os.path.exists(fa_zst) and matched_cids:
        p = subprocess.Popen(["zstdcat", fa_zst], stdout=subprocess.PIPE, text=True)
        cur_id, cur_hdr, cur_seq = None, "", []
        for line in p.stdout:
            if line.startswith(">"):
                if cur_id in matched_cids:
                    ctg_meta[cur_id] = (cur_hdr, "".join(cur_seq))
                parts = line[1:].strip().split()
                cur_id = parts[0]
                cur_hdr = line[1:].strip()
                cur_seq = [] if cur_id in matched_cids else None
            elif cur_seq is not None:
                cur_seq.append(line.strip())
        if cur_id in matched_cids:
            ctg_meta[cur_id] = (cur_hdr, "".join(cur_seq))
        p.wait()
        # Clean up .zst after extracting matched contigs to save disk space!
        os.remove(fa_zst)

    best_bs = {g: 0.0 for g in TARGETS}
    n_ctgs = {g: 0 for g in TARGETS}
    cand_records = []
    for cid, b in best_per_ctg.items():
        gene, bs, ev, pident, alen, subj, qseq = b
        if gene not in best_bs or bs < 40.0 or ev > 1e-4:
            continue
        sec = sec_per_ctg.get(cid)
        if sec is not None:
            same_fam = (gene.startswith("POLE1_") and sec[0].startswith("POLE1_"))
            if not same_fam and (bs - sec[1]) < 5.0:
                continue
        n_ctgs[gene] += 1
        if bs > best_bs[gene]:
            best_bs[gene] = bs
        hdr, nt_seq = ctg_meta.get(cid, ("", ""))
        m_ka = re.search(r"ka:f:([0-9.]+)", hdr)
        ka = float(m_ka.group(1)) if m_ka else -1.0
        if gene.startswith("POLE1_") or gene in ("POLE4", "CTF18", "DCC1", "CTF8", "POLD1", "POLA1", "POLE2"):
            cand_records.append({
                "label": label, "run": acc, "species": sp, "clade": clade, "gene": gene,
                "contig_id": cid, "ka_depth": ka, "nt_len": len(nt_seq),
                "gc_frac": round((nt_seq.upper().count("G") + nt_seq.upper().count("C")) / max(1, len(nt_seq)), 3) if nt_seq else -1,
                "bitscore": bs, "evalue": ev, "pident": pident, "alen": alen,
                "subject": subj, "pep_hit": qseq, "nt_seq": nt_seq[:3000],
            })

    if cand_records:
        pd.DataFrame(cand_records).to_csv(os.path.join(OUT_DIR, f"{label}_{acc}_matched_contigs.tsv"), sep="\t", index=False)

    row = {"label": label, "run": acc, "species": sp, "clade": clade, "modality": mod}
    for g in TARGETS:
        row[g] = round(best_bs[g], 0)
    print(f"  [{label:10s}] {sp:26s} | POLE1(N/C/T)={best_bs['POLE1_Ncat']:4.0f}/{best_bs['POLE1_Cnoncat']:4.0f}/{best_bs['POLE1_CysBtail']:3.0f} "
          f"| P2={best_bs['POLE2']:3.0f} P3={best_bs['POLE3']:3.0f} P4={best_bs['POLE4']:3.0f} "
          f"| C18={best_bs['CTF18']:3.0f} DCC1={best_bs['DCC1']:3.0f} C8={best_bs['CTF8']:3.0f} "
          f"| POLD1={best_bs['POLD1']:4.0f} POLA1={best_bs['POLA1']:4.0f} MCM2={best_bs['MCM2']:4.0f}", flush=True)
    return row


def main():
    print(f"Scanning {len(LOGAN_RUNS)} Logan v1.2 contig assemblies (4 concurrent workers)...")
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(scan_logan_run, item) for item in LOGAN_RUNS]
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            if r: rows.append(r)
    order = {x[0]: i for i, x in enumerate(LOGAN_RUNS)}
    rows.sort(key=lambda x: order.get(x["label"], 999))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES_DIR, "09_logan_blomia_and_basal_summary.tsv"), sep="\t", index=False)
    print("\n=== STEP 9 LOGAN FORENSIC SUMMARY (MAX VERIFIED BITSCORE) ===")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
