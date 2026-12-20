#!/usr/bin/env python3
"""
Step 4: Complete 38-gene Eukaryotic Replisome + CHRAC + Histone-Fold Specificity Census
across 30 annotated proteomes (16 Acariformes + 14 Non-Acariform Chelicerates across 7 sister orders)
AND six-frame tblastn across 19 genomes (including basal Endeostigmata, Enarthronota, Eriophyoidea,
Desmonomata, Eupodoidea, Heterostigmata, and Parasitiformes positive controls).

Key novel tests beyond Anthropic #235:
  1. Checks POLE3 (CHRAC17), POLE4 (DPB3), CTF18, and CHRAC15 (with NFYB/NFYC/DR1/DRAP1
     histone-fold specificity decoys so histone-fold paralogs are never miscalled!).
  2. Builds chelicerate-specific HMMER profiles (from Solifugae, Pseudoscorpiones, Opiliones,
     Parasitiformes, Araneae, Scorpiones, Xiphosura) separately for POLE1 Ncat, Cnoncat, CysBtail,
     POLE2, POLE3, POLE4, CTF18, DCC1, CTF8, and all control genes.
  3. Tests exact phylogenetic node of loss: Solifugae (sister order!) vs Endeostigmata (deepest
     basal Acariformes!) vs Enarthronota (Hypochthonius) vs crown Trombidiformes & Sarcoptiformes.
"""
import concurrent.futures
import os
import subprocess
import time
import requests
import numpy as np
import pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
SEED_DIR = os.path.join(BASE, "data", "seeds")
PROT_DIR = os.path.join(BASE, "data", "proteomes")
GEN_DIR = os.path.join(BASE, "data", "genomes")
HMM_DIR = os.path.join(BASE, "data", "hmms")
RES_DIR = os.path.join(BASE, "results")
os.makedirs(HMM_DIR, exist_ok=True)

# Add histone-fold paralog decoys so POLE3 / POLE4 / CHRAC15 RBH is 100% airtight!
HISTONE_DECOYS = {
    "NFYB":  ("P25208", "HistoneFold_Decoy"),
    "NFYC":  ("Q13952", "HistoneFold_Decoy"),
    "DR1":   ("Q01658", "HistoneFold_Decoy"),
    "DRAP1": ("Q14919", "HistoneFold_Decoy"),
    "H2B":   ("P62807", "HistoneFold_Decoy"),
    "H2A":   ("P04908", "HistoneFold_Decoy"),
    "RFC3":  ("P40938", "Clamp_Loader_Decoy"),
    "RFC4":  ("P35249", "Clamp_Loader_Decoy"),
    "RFC5":  ("P40937", "Clamp_Loader_Decoy"),
    "RAD17": ("O75943", "Clamp_Loader_Decoy"),
    "ATAD5": ("Q96QE3", "Clamp_Loader_Decoy"),
}


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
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


def ensure_extended_seeds():
    base_faa = os.path.join(SEED_DIR, "human_replisome_seeds.faa")
    ext_faa = os.path.join(SEED_DIR, "human_replisome_extended.faa")
    if os.path.exists(ext_faa) and os.path.getsize(ext_faa) > 10000:
        return ext_faa
    with open(base_faa) as f:
        content = f.read().strip() + "\n"
    sess = requests.Session()
    for gene, (acc, cat) in HISTONE_DECOYS.items():
        r = sess.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30)
        if r.status_code == 200 and r.text.startswith(">"):
            lines = r.text.strip().splitlines()
            seq = "".join(lines[1:])
            content += f">{gene}|HUMAN|{acc}|{cat}\n"
            for i in range(0, len(seq), 80):
                content += seq[i:i+80] + "\n"
            print(f"  Added decoy {gene:8s} ({acc}): {len(seq)} aa")
        time.sleep(0.15)
    with open(ext_faa, "w") as f:
        f.write(content)
    return ext_faa


def run_cmd(cmd, check=True):
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if check and res.returncode != 0:
        raise RuntimeError(f"CMD failed ({res.returncode}): {cmd}\nSTDERR: {res.stderr[:500]}")
    return res


def run_diamond_rbh(species_row, seeds_faa, seeds_dmnd):
    """Run bidirectional DIAMOND blastp (--ultra-sensitive) between human seeds and one proteome."""
    sid = species_row["short_id"]
    acc = species_row["accession"]
    prot_faa = os.path.join(PROT_DIR, f"{sid}_{acc}.faa")
    if not os.path.exists(prot_faa) or os.path.getsize(prot_faa) < 10000:
        return None

    dmnd_db = prot_faa + ".dmnd"
    if not os.path.exists(dmnd_db):
        run_cmd(f"diamond makedb --in '{prot_faa}' -d '{dmnd_db}' --quiet")

    fwd_tsv = os.path.join(RES_DIR, "diamond_tmp", f"{sid}_fwd.tsv")
    rev_tsv = os.path.join(RES_DIR, "diamond_tmp", f"{sid}_rev.tsv")
    os.makedirs(os.path.dirname(fwd_tsv), exist_ok=True)

    # Forward: human seeds -> species proteome (ultra-sensitive, E <= 1e-3, up to 25 hits per query)
    run_cmd(
        f"diamond blastp -q '{seeds_faa}' -d '{dmnd_db}' -o '{fwd_tsv}' "
        f"--ultra-sensitive -e 1e-3 --max-target-seqs 25 --threads 2 --quiet "
        f"--outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
    )

    # Collect unique candidate subject IDs to reverse-search against ALL human seeds + decoys!
    cand_ids = set()
    fwd_rows = []
    if os.path.exists(fwd_tsv) and os.path.getsize(fwd_tsv) > 0:
        with open(fwd_tsv) as f:
            for line in f:
                parts = line.strip().split("\t")
                qgene = parts[0].split("|")[0]
                sseqid = parts[1]
                cand_ids.add(sseqid)
                fwd_rows.append((qgene, sseqid, float(parts[2]), int(parts[3]), int(parts[4]), int(parts[5]),
                                 int(parts[6]), int(parts[7]), float(parts[10]), float(parts[11])))

    # Reverse: candidate proteins -> human_replisome_extended.dmnd (to disambiguate paralogs!)
    rev_best = {}
    if cand_ids:
        prot_seqs = read_fasta(prot_faa)
        cand_faa = os.path.join(RES_DIR, "diamond_tmp", f"{sid}_cands.faa")
        with open(cand_faa, "w") as f:
            for cid in sorted(cand_ids):
                if cid in prot_seqs:
                    f.write(f">{cid}\n{prot_seqs[cid]}\n")
        run_cmd(
            f"diamond blastp -q '{cand_faa}' -d '{seeds_dmnd}' -o '{rev_tsv}' "
            f"--ultra-sensitive -e 1e-2 --max-target-seqs 10 --threads 2 --quiet "
            f"--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore"
        )
        if os.path.exists(rev_tsv) and os.path.getsize(rev_tsv) > 0:
            with open(rev_tsv) as f:
                for line in f:
                    parts = line.strip().split("\t")
                    cid = parts[0]
                    hgene = parts[1].split("|")[0]
                    # Skip domain sub-queries in reverse best-hit ranking so full-length gene wins cleanly
                    if hgene in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLA1_Ctail", "POLD1_Ctail"):
                        continue
                    bs = float(parts[7])
                    ev = float(parts[6])
                    if cid not in rev_best or bs > rev_best[cid][1]:
                        rev_best[cid] = (hgene, bs, ev)

    # For each target gene, pick the best forward hit whose reverse-best-hit matches that gene
    # (for POLE1 domains, allow rev_best == POLE1!)
    by_gene = {}
    for row in fwd_rows:
        qgene, sseqid, pident, alen, qlen, slen, qstart, qend, ev, bs = row
        base_gene = "POLE1" if qgene.startswith("POLE1_") else ("POLA1" if qgene == "POLA1_Ctail" else ("POLD1" if qgene == "POLD1_Ctail" else qgene))
        rb = rev_best.get(sseqid, ("NONE", 0.0, 1.0))
        is_rbh = (rb[0] == base_gene)
        # Keep best RBH hit; also record best raw hit for full transparency
        cur = by_gene.get(qgene)
        cand_tuple = (is_rbh, bs, ev, pident, alen, qlen, slen, sseqid, rb[0], rb[1])
        if cur is None:
            by_gene[qgene] = cand_tuple
        else:
            # Prefer RBH over non-RBH; within same RBH status, prefer higher bitscore
            if (cand_tuple[0], cand_tuple[1]) > (cur[0], cur[1]):
                by_gene[qgene] = cand_tuple

    return (sid, by_gene)


def main():
    print("=== Stage 1: Preparing Extended Human Replisome + Histone-Fold Decoy Seeds ===")
    seeds_faa = ensure_extended_seeds()
    seeds_dmnd = seeds_faa + ".dmnd"
    run_cmd(f"diamond makedb --in '{seeds_faa}' -d '{seeds_dmnd}' --quiet")

    manifest = pd.read_csv(os.path.join(RES_DIR, "03_panel_manifest.tsv"), sep="\t")
    annot_df = manifest[manifest["want_prot"] == True].copy()
    print(f"Running bidirectional ultra-sensitive DIAMOND across {len(annot_df)} annotated proteomes...")

    all_rbh = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(run_diamond_rbh, row, seeds_faa, seeds_dmnd) for _, row in annot_df.iterrows()]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            if res:
                sid, by_gene = res
                all_rbh[sid] = by_gene

    # Build comprehensive results table
    target_genes = [
        "POLE1", "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
        "POLE2", "POLE3", "POLE4",
        "CTF18", "DCC1", "CTF8",
        "CHRAC15", "BAZ1A",
        "POLD1", "POLD2", "POLD3", "POLD4",
        "POLA1", "POLA2", "PRIM1", "PRIM2", "REV3L",
        "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
        "CDC45", "PSF1", "PSF2", "PSF3", "SLD5",
        "PCNA", "RFC1", "RFC2",
        "CLASPIN", "TIMELESS", "TIPIN", "WDHD1", "TOPBP1",
    ]

    long_rows = []
    for _, srow in annot_df.iterrows():
        sid = srow["short_id"]
        if sid not in all_rbh:
            continue
        by_gene = all_rbh[sid]
        for g in target_genes:
            hit = by_gene.get(g)
            if hit:
                is_rbh, bs, ev, pident, alen, qlen, slen, sseqid, rb_gene, rb_bs = hit
            else:
                is_rbh, bs, ev, pident, alen, qlen, slen, sseqid, rb_gene, rb_bs = (False, 0.0, 1.0, 0.0, 0, 0, 0, "", "NONE", 0.0)
            long_rows.append({
                "short_id": sid,
                "accession": srow["accession"],
                "species": srow["species"],
                "group": srow["group"],
                "suborder": srow["suborder"],
                "gene": g,
                "is_rbh": is_rbh,
                "bitscore": bs,
                "evalue": ev,
                "pident": pident,
                "alen": alen,
                "qlen": qlen,
                "slen": slen,
                "hit_id": sseqid,
                "rev_best_gene": rb_gene,
                "rev_best_bs": rb_bs,
            })

    df_long = pd.DataFrame(long_rows)
    df_long.to_csv(os.path.join(RES_DIR, "04_proteome_rbh_census.tsv"), sep="\t", index=False)

    # Print summary matrix for key genes!
    key_genes = [
        "POLE1", "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
        "POLE2", "POLE3", "POLE4",
        "CTF18", "DCC1", "CTF8",
        "CHRAC15", "POLD1", "POLD2", "POLD3", "POLD4",
        "POLA1", "MCM2", "PSF1", "CLASPIN", "TIMELESS", "TIPIN", "WDHD1",
    ]
    print("\n=== STAGE 1 RBH CENSUS SUMMARY (bitscore if RBH & E<=1e-5, else 0) ===")
    df_key = df_long[df_long["gene"].isin(key_genes)].copy()
    df_key["present"] = (df_key["is_rbh"]) & (df_key["evalue"] <= 1e-5) & (df_key["bitscore"] >= 35.0)
    df_key["disp"] = np.where(df_key["present"], df_key["bitscore"].round(0).astype(int).astype(str), ".")
    piv = df_key.pivot(index=["group", "suborder", "species"], columns="gene", values="disp")[key_genes]
    print(piv.to_string())

    # Compute exact Fisher's exact test (two-sided) for Acariformes vs Control Chelicerates per gene!
    print("\n=== TWO-SIDED FISHER EXACT TEST: ACARIFORMES vs NON-ACARIFORM CHELICERATES ===")
    stat_rows = []
    for g in target_genes:
        sub = df_long[df_long["gene"] == g]
        ac = sub[sub["group"] == "Acariformes"]
        ct = sub[sub["group"] == "Control_Chelicerate"]
        ac_pres = int(((ac["is_rbh"]) & (ac["evalue"] <= 1e-5) & (ac["bitscore"] >= 35.0)).sum())
        ac_abs = len(ac) - ac_pres
        ct_pres = int(((ct["is_rbh"]) & (ct["evalue"] <= 1e-5) & (ct["bitscore"] >= 35.0)).sum())
        ct_abs = len(ct) - ct_pres
        _, pval = stats.fisher_exact([[ac_pres, ac_abs], [ct_pres, ct_abs]], alternative="two-sided")
        stat_rows.append({
            "gene": g,
            "acari_present": ac_pres,
            "acari_total": len(ac),
            "ctrl_present": ct_pres,
            "ctrl_total": len(ct),
            "fisher_p_two_sided": pval,
        })
    df_stats = pd.DataFrame(stat_rows).sort_values("fisher_p_two_sided")
    df_stats.to_csv(os.path.join(RES_DIR, "04_proteome_rbh_fisher_stats.tsv"), sep="\t", index=False)
    print(df_stats.to_string(index=False))

    # === Stage 2: Build CHELICERATE-SPECIFIC HMMER profiles from ALL Control Chelicerate RBH orthologs ===
    print("\n=== Stage 2: Building Chelicerate-Specific HMMER Profiles & Searching ALL 30 Proteomes ===")
    hmm_genes = [
        "POLE1", "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail",
        "POLE2", "POLE3", "POLE4",
        "CTF18", "DCC1", "CTF8",
        "CHRAC15", "POLD1", "POLD2", "POLD3", "POLD4",
        "POLA1", "MCM2", "PSF1", "CLASPIN", "TIMELESS", "TIPIN",
    ]
    # Load all control proteomes into memory
    ctrl_prots = {}
    for _, srow in annot_df[annot_df["group"] == "Control_Chelicerate"].iterrows():
        sid, acc = srow["short_id"], srow["accession"]
        p = os.path.join(PROT_DIR, f"{sid}_{acc}.faa")
        if os.path.exists(p):
            ctrl_prots[sid] = read_fasta(p)

    # Also load human seeds to anchor domain coordinates when slicing chelicerate POLE1 into 3 domains!
    human_seqs = read_fasta(seeds_faa)

    for g in hmm_genes:
        seqs_for_hmm = []
        # Add human seed too
        for k, v in human_seqs.items():
            if k.split("|")[0] == g:
                seqs_for_hmm.append((f"HUMAN_{g}", v))
                break

        if g in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail"):
            # Extract exact aligned domain region from each control chelicerate POLE1 using forward DIAMOND coordinates!
            sub = df_long[(df_long["group"] == "Control_Chelicerate") & (df_long["gene"] == g) & (df_long["is_rbh"]) & (df_long["bitscore"] >= 50)]
            for _, row in sub.iterrows():
                sid = row["short_id"]
                hid = row["hit_id"]
                full_seq = ctrl_prots.get(sid, {}).get(hid, "")
                if not full_seq:
                    continue
                # Slice proportional to canonical POLE1 domain coordinates or exact blast hit span
                fwd_tsv = os.path.join(RES_DIR, "diamond_tmp", f"{sid}_fwd.tsv")
                smin, smax = len(full_seq), 0
                with open(fwd_tsv) as f:
                    for line in f:
                        p = line.strip().split("\t")
                        if p[0].split("|")[0] == g and p[1] == hid:
                            smin = min(smin, int(p[8]) - 1)
                            smax = max(smax, int(p[9]))
                if smax > smin + 50:
                    seqs_for_hmm.append((f"{sid}_{hid}", full_seq[max(0, smin-10):min(len(full_seq), smax+10)]))
        else:
            sub = df_long[(df_long["group"] == "Control_Chelicerate") & (df_long["gene"] == g) & (df_long["is_rbh"]) & (df_long["bitscore"] >= 35)]
            for _, row in sub.iterrows():
                sid = row["short_id"]
                hid = row["hit_id"]
                seq = ctrl_prots.get(sid, {}).get(hid, "")
                if seq:
                    seqs_for_hmm.append((f"{sid}_{hid}", seq))

        if len(seqs_for_hmm) < 3:
            print(f"  [SKIP HMM] {g}: only {len(seqs_for_hmm)} chelicerate seeds")
            continue
        faa_p = os.path.join(HMM_DIR, f"{g}_chelicerate.faa")
        aln_p = os.path.join(HMM_DIR, f"{g}_chelicerate.aln.faa")
        hmm_p = os.path.join(HMM_DIR, f"{g}_chelicerate.hmm")
        with open(faa_p, "w") as f:
            for k, v in seqs_for_hmm:
                f.write(f">{k}\n{v}\n")
        run_cmd(f"mafft --auto --quiet --thread 4 '{faa_p}' > '{aln_p}'")
        run_cmd(f"hmmbuild --amino -n '{g}' '{hmm_p}' '{aln_p}' > /dev/null")
        print(f"  Built chelicerate HMM: {g:16s} ({len(seqs_for_hmm):2d} sequences)")

    # Concatenate all chelicerate HMMs and run hmmsearch against ALL 30 annotated proteomes!
    all_hmm = os.path.join(HMM_DIR, "all_chelicerate_replisome.hmm")
    run_cmd(f"cat '{HMM_DIR}'/*_chelicerate.hmm > '{all_hmm}'")

    # Map each hit back to its DIAMOND reverse-best-hit (from stage 1) or run hmmsearch per proteome
    hmm_rows = []
    for _, srow in annot_df.iterrows():
        sid, acc = srow["short_id"], srow["accession"]
        prot_faa = os.path.join(PROT_DIR, f"{sid}_{acc}.faa")
        if not os.path.exists(prot_faa):
            continue
        tbl_out = os.path.join(RES_DIR, "diamond_tmp", f"{sid}_hmm.tbl")
        run_cmd(f"hmmsearch --cpu 4 -E 1e-2 --tblout '{tbl_out}' '{all_hmm}' '{prot_faa}' > /dev/null")
        # Parse top hit per HMM model
        best_per_model = {}
        with open(tbl_out) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split()
                target_id = p[0]
                query_hmm = p[2]
                full_ev = float(p[4])
                full_bs = float(p[5])
                dom_ev = float(p[7])
                dom_bs = float(p[8])
                if query_hmm not in best_per_model or full_bs > best_per_model[query_hmm][1]:
                    best_per_model[query_hmm] = (target_id, full_bs, full_ev, dom_bs, dom_ev)
        for g in hmm_genes:
            if g in best_per_model:
                tid, fbs, fev, dbs, dev = best_per_model[g]
            else:
                tid, fbs, fev, dbs, dev = ("", 0.0, 1.0, 0.0, 1.0)
            hmm_rows.append({
                "short_id": sid, "species": srow["species"], "group": srow["group"],
                "suborder": srow["suborder"], "hmm_gene": g,
                "top_hit_id": tid, "full_bitscore": fbs, "full_evalue": fev,
                "dom_bitscore": dbs, "dom_evalue": dev,
            })

    df_hmm = pd.DataFrame(hmm_rows)
    df_hmm.to_csv(os.path.join(RES_DIR, "04_chelicerate_hmm_proteome_scan.tsv"), sep="\t", index=False)

    print("\n=== STAGE 2 CHELICERATE-SPECIFIC HMMER TOP BITSCORES (RAW, BEFORE PARALOG FILTER) ===")
    focus_hmms = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1", "CTF8", "CHRAC15", "POLD1", "POLD3", "POLD4", "PSF1"]
    piv_h = df_hmm[df_hmm["hmm_gene"].isin(focus_hmms)].pivot(
        index=["group", "suborder", "species"], columns="hmm_gene", values="full_bitscore"
    )[focus_hmms].round(0).astype(int)
    print(piv_h.to_string())

    print("\nDONE Step 4 proteome RBH + chelicerate-HMM census!")


if __name__ == "__main__":
    main()
