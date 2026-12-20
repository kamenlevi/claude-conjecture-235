#!/usr/bin/env python3
"""
Step 8: Microsynteny Deletion Audit
1. Traces the flanking genes (±10 neighboring protein-coding genes) around POLE1, POLE4,
   CTF18, DCC1, CTF8, and POLE2 in chromosome/scaffold-level Parasitiformes outgroups
   (Galendromus occidentalis, Varroa destructor, Ixodes scapularis) into chromosome-level
   Acariformes (Tetranychus urticae, Brevipalpus obovatus, Dermatophagoides farinae,
   Dermatophagoides pteronyssinus, Blomia tropicalis, Oppia nitens).
2. Traces the MUCH MORE RECENT secondary loss of POLE2 and POLE3/CHRAC15 in Tetranychoidea
   (T. urticae, B. obovatus) by mapping the ±10 flanking genes of POLE2 and POLE3 from
   D. farinae, D. pteronyssinus, B. tropicalis, and O. nitens onto T. urticae and B. obovatus
   chromosomes — checking if the flanking genes remain syntenic with a clean deletion/scar!
"""
import os
import re
import subprocess
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
GFF_DIR = os.path.join(BASE, "data", "gff")
PROT_DIR = os.path.join(BASE, "data", "proteomes")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "synteny")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_gff_gene_order(gff_path):
    """Return ordered list of protein-coding genes per contig: (contig, start, end, strand, gene_id, protein_id)."""
    # Map mRNA/CDS -> protein_id and Parent gene
    mrna_to_gene = {}
    gene_coords = {}
    gene_to_prots = {}

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ctg, _, ftype, s, e, _, strand, _, attrs = p
            s, e = int(s), int(e)
            ad = {}
            for kv in attrs.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    ad[k] = v
            if ftype == "gene":
                gid = ad.get("ID", "")
                gene_coords[gid] = (ctg, s, e, strand, ad.get("Name", gid))
            elif ftype in ("mRNA", "transcript"):
                mid = ad.get("ID", "")
                pid = ad.get("Parent", "")
                if mid and pid:
                    mrna_to_gene[mid] = pid
            elif ftype == "CDS":
                prot = ad.get("protein_id") or ad.get("Name") or ""
                if not prot:
                    continue
                parent = ad.get("Parent", "")
                gid = mrna_to_gene.get(parent, parent)
                if gid in gene_coords:
                    gene_to_prots.setdefault(gid, set()).add(prot)
                else:
                    # Fallback for GenBank GFFs without explicit gene/mRNA hierarchy (e.g. Blomia)
                    if gid not in gene_coords:
                        gene_coords[gid] = (ctg, s, e, strand, prot)
                    gene_to_prots.setdefault(gid, set()).add(prot)

    # Build per-contig sorted gene list
    by_ctg = {}
    prot_to_loc = {}
    for gid, (ctg, s, e, strand, gname) in gene_coords.items():
        prots = sorted(gene_to_prots.get(gid, []))
        if not prots:
            continue
        by_ctg.setdefault(ctg, []).append((s, e, strand, gid, gname, prots[0], prots))

    for ctg in by_ctg:
        by_ctg[ctg].sort(key=lambda x: x[0])
        for idx, rec in enumerate(by_ctg[ctg]):
            for pr in rec[6]:
                prot_to_loc[pr] = (ctg, idx, rec)

    return by_ctg, prot_to_loc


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


def map_flanks(src_sid, src_acc, target_gene, hit_id, tgt_list, gff_cache):
    """Map ±8 flanking proteins of target_gene in src species to each target species via DIAMOND blastp."""
    by_ctg, prot_to_loc = gff_cache[src_sid]
    if hit_id not in prot_to_loc:
        print(f"  [WARN] {src_sid} {target_gene} ({hit_id}) not found in GFF")
        return []
    ctg, idx, rec = prot_to_loc[hit_id]
    genes_on_ctg = by_ctg[ctg]
    lo = max(0, idx - 8)
    hi = min(len(genes_on_ctg), idx + 9)
    flanks = genes_on_ctg[lo:hi]

    src_prots = read_fa(os.path.join(PROT_DIR, f"{src_sid}_{src_acc}.faa"))
    q_faa = os.path.join(OUT_DIR, f"{src_sid}_{target_gene}_flanks.faa")
    flank_meta = []
    with open(q_faa, "w") as f:
        for pos_i, fl in enumerate(flanks, start=lo):
            rel = pos_i - idx
            pr = fl[5]
            if pr in src_prots:
                f.write(f">rel{rel:+d}|{pr}\n{src_prots[pr]}\n")
                flank_meta.append((rel, pr, fl[4], fl[0], fl[1]))

    rows = []
    for tgt_sid, tgt_acc in tgt_list:
        dmnd = os.path.join(PROT_DIR, f"{tgt_sid}_{tgt_acc}.faa.dmnd")
        out_tsv = os.path.join(OUT_DIR, f"{src_sid}_{target_gene}_to_{tgt_sid}.tsv")
        subprocess.run(
            f"diamond blastp -q '{q_faa}' -d '{dmnd}' -o '{out_tsv}' "
            f"--sensitive -e 1e-10 --max-target-seqs 1 --threads 4 --quiet "
            f"--outfmt 6 qseqid sseqid pident bitscore evalue",
            shell=True, check=True
        )
        t_ctg_map, t_prot_loc = gff_cache[tgt_sid]
        hits = {}
        if os.path.exists(out_tsv):
            for line in open(out_tsv):
                p = line.strip().split("\t")
                rel = int(p[0].split("|")[0].replace("rel", ""))
                sprot = p[1]
                loc = t_prot_loc.get(sprot)
                if loc:
                    hits[rel] = (sprot, float(p[3]), loc[0], loc[1], loc[2][0], loc[2][1])
        # Check if left flanks (rel < 0) and right flanks (rel > 0) land on the SAME chromosome & close gene index!
        left_ctgs = {hits[r][2]: hits[r][3] for r in hits if r < 0}
        right_ctgs = {hits[r][2]: hits[r][3] for r in hits if r > 0}
        shared = set(left_ctgs.keys()) & set(right_ctgs.keys())
        min_gap = None
        best_shared_ctg = ""
        for sc in shared:
            l_idxs = [hits[r][3] for r in hits if r < 0 and hits[r][2] == sc]
            r_idxs = [hits[r][3] for r in hits if r > 0 and hits[r][2] == sc]
            g = min(abs(a - b) for a in l_idxs for b in r_idxs)
            if min_gap is None or g < min_gap:
                min_gap = g
                best_shared_ctg = sc
        rows.append({
            "src_species": src_sid, "gene": target_gene, "tgt_species": tgt_sid,
            "src_ctg": ctg, "n_flanks_mapped": len(hits),
            "target_hit_itself": 0 in hits,
            "shared_flank_ctg": best_shared_ctg,
            "min_flank_gene_gap": min_gap if min_gap is not None else -1,
        })
        if min_gap is not None and min_gap <= 15:
            print(f"  [SYNTENIC!] {src_sid} {target_gene:6s} -> {tgt_sid}: flanks bracket on {best_shared_ctg} (gap={min_gap} genes, target_present={0 in hits})")
            for r in sorted(hits):
                if hits[r][2] == best_shared_ctg:
                    print(f"      rel {r:+2d} -> {hits[r][0]:18s} idx={hits[r][3]:5d} ({hits[r][4]}-{hits[r][5]}) bs={hits[r][1]:.0f}")
    return rows


def main():
    df_rbh = pd.read_csv(os.path.join(RES_DIR, "04_proteome_rbh_census.tsv"), sep="\t")
    gff_species = [
        ("Goc_occ", "GCF_000255335.2"),
        ("Vde_des", "GCF_002443255.2"),
        ("Isc_sca", "GCF_016920785.2"),
        ("Tur_urt", "GCF_039701765.1"),
        ("Bob_obo", "GCF_050580445.1"),
        ("Dfa_far", "GCF_024713945.1"),
        ("Dpt_pte", "GCF_027571235.1"),
        ("Btr_tro", "GCA_029204025.1"),
        ("Oni_nit", "GCF_028296485.1"),
    ]
    gff_cache = {}
    for sid, acc in gff_species:
        gp = os.path.join(GFF_DIR, f"{sid}_{acc}.gff")
        if os.path.exists(gp):
            by_ctg, p2l = parse_gff_gene_order(gp)
            gff_cache[sid] = (by_ctg, p2l)
            print(f"  Parsed GFF {sid}: {len(by_ctg)} contigs, {len(p2l)} protein IDs")

    all_rows = []
    # 1. Check Parasitiformes -> Acariformes microsynteny for POLE1, POLE4, CTF18, DCC1, CTF8, POLE2
    print("\n=== 1. PARASITIFORMES -> ACARIFORMES MICROSYNTENY CHECK ===")
    acari_tgts = [("Tur_urt", "GCF_039701765.1"), ("Bob_obo", "GCF_050580445.1"),
                  ("Dfa_far", "GCF_024713945.1"), ("Dpt_pte", "GCF_027571235.1"),
                  ("Btr_tro", "GCA_029204025.1"), ("Oni_nit", "GCF_028296485.1")]
    for src_sid, src_acc in [("Goc_occ", "GCF_000255335.2"), ("Vde_des", "GCF_002443255.2"), ("Isc_sca", "GCF_016920785.2")]:
        for g in ["POLE1", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2"]:
            sub = df_rbh[(df_rbh["short_id"] == src_sid) & (df_rbh["gene"] == g) & (df_rbh["is_rbh"])]
            if len(sub) == 0: continue
            hid = sub.iloc[0]["hit_id"]
            all_rows.extend(map_flanks(src_sid, src_acc, g, hid, acari_tgts, gff_cache))

    # 2. Check Astigmata/Oribatida -> Tetranychoidea (T. urticae, B. obovatus) microsynteny for secondary POLE2 & POLE3 & CHRAC15 loss!
    print("\n=== 2. ASTIGMATA/ORIBATIDA -> TETRANYCHOIDEA MICROSYNTENY FOR SECONDARY POLE2/POLE3/CHRAC15 LOSS ===")
    tetra_tgts = [("Tur_urt", "GCF_039701765.1"), ("Bob_obo", "GCF_050580445.1"), ("Dfa_far", "GCF_024713945.1"), ("Dpt_pte", "GCF_027571235.1")]
    for src_sid, src_acc in [("Dfa_far", "GCF_024713945.1"), ("Dpt_pte", "GCF_027571235.1"), ("Oni_nit", "GCF_028296485.1")]:
        for g in ["POLE2", "POLE3", "CHRAC15"]:
            sub = df_rbh[(df_rbh["short_id"] == src_sid) & (df_rbh["gene"] == g) & (df_rbh["is_rbh"])]
            if len(sub) == 0: continue
            hid = sub.iloc[0]["hit_id"]
            tgts = [t for t in tetra_tgts if t[0] != src_sid]
            all_rows.extend(map_flanks(src_sid, src_acc, g, hid, tgts, gff_cache))

    df_syn = pd.DataFrame(all_rows)
    df_syn.to_csv(os.path.join(RES_DIR, "08_synteny_audit.tsv"), sep="\t", index=False)
    print("\nSynteny audit saved -> 08_synteny_audit.tsv")
    print(df_syn[df_syn["min_flank_gene_gap"] >= 0].sort_values("min_flank_gene_gap").head(20).to_string(index=False))


if __name__ == "__main__":
    main()
