#!/usr/bin/env python3
"""
Step 1: Curate genome catalog (Acariformes + Non-Acariform Chelicerate controls +
Untested Basal Acariformes in NCBI/ENA SRA & TSA) and download reference seed proteins
for the complete eukaryotic replisome + CHRAC complex.
"""
import json
import os
import time
import urllib.parse
import requests
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(DATA, exist_ok=True)
os.makedirs(RES, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Conjecture235Audit/1.0 (kamenlevi@gmail.com)"})


def get_json(url, params=None, retries=4):
    for i in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=45)
            if r.status_code == 200:
                return r.json()
            time.sleep(1.5 * (i + 1))
        except Exception as e:
            if i == retries - 1:
                raise
            time.sleep(1.5 * (i + 1))
    return None


def fetch_ncbi_genomes(taxon, limit=500):
    """Fetch genome summaries from NCBI Datasets v2 API."""
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{urllib.parse.quote(str(taxon))}/dataset_report"
    reports = []
    page_token = None
    while len(reports) < limit:
        params = {"page_size": 100}
        if page_token:
            params["page_token"] = page_token
        d = get_json(url, params=params)
        if not d or "reports" not in d:
            break
        reports.extend(d["reports"])
        page_token = d.get("next_page_token")
        if not page_token:
            break
    rows = []
    for rep in reports:
        acc = rep.get("accession", "")
        org = rep.get("organism", {})
        info = rep.get("assembly_info", {})
        stats = rep.get("assembly_stats", {})
        annot = rep.get("annotation_info", {})
        checkm = rep.get("checkm_info", {})
        busco = annot.get("busco", {})
        rows.append({
            "accession": acc,
            "is_refseq": acc.startswith("GCF_"),
            "organism_name": org.get("organism_name", ""),
            "tax_id": org.get("tax_id", ""),
            "assembly_level": info.get("assembly_level", ""),
            "assembly_status": info.get("assembly_status", ""),
            "release_date": info.get("release_date", ""),
            "total_seq_len": stats.get("total_sequence_length", 0),
            "contig_n50": stats.get("contig_n50", 0),
            "scaffold_n50": stats.get("scaffold_n50", 0),
            "num_scaffolds": stats.get("number_of_scaffolds", 0),
            "has_annotation": bool(annot.get("name") or annot.get("stats")),
            "protein_coding_genes": annot.get("stats", {}).get("gene_counts", {}).get("protein_coding", 0),
            "busco_complete": busco.get("complete", None),
        })
    return pd.DataFrame(rows)


def query_ena_sra(taxon_name, tax_id=None):
    """Query ENA Portal API for WGS DNA and RNA-seq runs of basal acariform / chelicerate clades."""
    url = "https://www.ebi.ac.uk/ena/portal/api/search"
    q = f"tax_tree({tax_id})" if tax_id else f'scientific_name="{taxon_name}"'
    params = {
        "result": "read_run",
        "query": q,
        "fields": "run_accession,experiment_accession,study_accession,scientific_name,tax_id,library_strategy,library_source,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes",
        "format": "json",
        "limit": 200,
    }
    try:
        r = SESSION.get(url, params=params, timeout=30)
        if r.status_code == 200 and r.text.strip():
            return r.json()
    except Exception as e:
        print(f"  [WARN] ENA query failed for {taxon_name}: {e}")
    return []


def lookup_ncbi_taxid(name):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    d = get_json(url, params={"db": "taxonomy", "term": f"{name}[Scientific Name]", "retmode": "json"})
    if d and d.get("esearchresult", {}).get("idlist"):
        return d["esearchresult"]["idlist"][0]
    return None


def main():
    print("=== 1. Querying NCBI Datasets for Acariformes (taxid 6949) ===")
    df_acari = fetch_ncbi_genomes(6949, limit=500)
    print(f"Total Acariformes genome assemblies on NCBI: {len(df_acari)}")
    df_acari.to_csv(os.path.join(RES, "01_ncbi_acariformes_all_genomes.tsv"), sep="\t", index=False)

    # Show top RefSeq and annotated / chromosome-level Acariformes
    top_acari = df_acari.sort_values(
        by=["is_refseq", "has_annotation", "scaffold_n50"],
        ascending=[False, False, False],
    )
    print("\nTop 25 Acariformes genomes (RefSeq / Annotated / Highest N50):")
    print(top_acari[["accession", "organism_name", "assembly_level", "has_annotation", "protein_coding_genes", "scaffold_n50", "total_seq_len"]].head(25).to_string(index=False))

    print("\n=== 2. Querying NCBI Datasets for Non-Acariform Chelicerate Controls ===")
    control_taxa = {
        "Parasitiformes": 6935,
        "Araneae": 6893,
        "Scorpiones": 6855,
        "Xiphosura": 6845,
        "Opiliones": 43271,
        "Pseudoscorpiones": 41350,
        "Solifugae": 41351,
        "Amblypygi": 6851,
    }
    ctrl_dfs = []
    for cname, tid in control_taxa.items():
        df_c = fetch_ncbi_genomes(tid, limit=150)
        if len(df_c) > 0:
            df_c["clade"] = cname
            ctrl_dfs.append(df_c)
            n_ref = df_c["is_refseq"].sum()
            n_ann = df_c["has_annotation"].sum()
            print(f"  {cname:16s} (taxid {tid}): {len(df_c):3d} assemblies ({n_ref} RefSeq, {n_ann} annotated)")
        else:
            print(f"  {cname:16s} (taxid {tid}): 0 assemblies")
        time.sleep(0.3)

    df_ctrl = pd.concat(ctrl_dfs, ignore_index=True) if ctrl_dfs else pd.DataFrame()
    df_ctrl.to_csv(os.path.join(RES, "01_ncbi_chelicerate_controls_all.tsv"), sep="\t", index=False)

    print("\nTop RefSeq/Annotated Non-Acariform Chelicerate Controls:")
    top_ctrl = df_ctrl[df_ctrl["has_annotation"]].sort_values(
        by=["clade", "is_refseq", "scaffold_n50"],
        ascending=[True, False, False],
    ).groupby("clade").head(5)
    print(top_ctrl[["clade", "accession", "organism_name", "assembly_level", "protein_coding_genes", "scaffold_n50"]].to_string(index=False))

    print("\n=== 3. Checking Untested Basal Acariformes + Sister Arachnids in ENA SRA ===")
    basal_clades = [
        "Endeostigmata",
        "Sphaerolichida",
        "Palaeosomata",
        "Bdelloidea",
        "Bdellidae",
        "Halacaridae",
        "Halacaroidea",
        "Enarthronota",
        "Parhyposomata",
        "Mixonomata",
        "Eriophyoidea",
        "Solifugae",
        "Pseudoscorpiones",
        "Opiliones",
        "Ricinulei",
        "Palpigradi",
    ]
    basal_rows = []
    for cname in basal_clades:
        tid = lookup_ncbi_taxid(cname)
        time.sleep(0.35)
        if not tid:
            print(f"  {cname:18s}: taxid NOT FOUND")
            continue
        runs = query_ena_sra(cname, tax_id=tid)
        # Filter to WGS or RNA-Seq (skip AMPLICON/barcodes)
        useful = [r for r in runs if r.get("library_strategy") in ("WGS", "RNA-Seq", "WGA", "EST", "FL-cDNA")]
        n_wgs = sum(1 for r in useful if r.get("library_strategy") in ("WGS", "WGA"))
        n_rna = sum(1 for r in useful if r.get("library_strategy") in ("RNA-Seq", "EST", "FL-cDNA"))
        print(f"  {cname:18s} (taxid {tid:>8s}): total_ENA={len(runs):3d} | WGS={n_wgs:3d}, RNA-Seq={n_rna:3d}")
        for r in useful:
            r["queried_clade"] = cname
            basal_rows.append(r)
        time.sleep(0.3)

    if basal_rows:
        df_basal = pd.DataFrame(basal_rows)
        df_basal.to_csv(os.path.join(RES, "01_ena_basal_acariformes_and_sister_runs.tsv"), sep="\t", index=False)
        print(f"\nSaved {len(df_basal)} WGS/RNA-Seq runs for basal acariform & sister clades.")

    print("\n=== 4. Checking Named Blomia Runs in ENA ===")
    blomia_runs = ["SRR13742053", "SRR26067960", "SRR11560400", "SRR26067961"]
    blomia_info = []
    # Also query PRJNA702011
    for q in ["study_accession=PRJNA702011"] + [f"run_accession={acc}" for acc in blomia_runs]:
        r = SESSION.get(
            "https://www.ebi.ac.uk/ena/portal/api/search",
            params={
                "result": "read_run",
                "query": q,
                "fields": "run_accession,study_accession,scientific_name,library_strategy,library_source,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes",
                "format": "json",
            },
            timeout=30,
        )
        if r.status_code == 200 and r.text.strip():
            blomia_info.extend(r.json())
        time.sleep(0.25)
    if blomia_info:
        df_bl = pd.DataFrame(blomia_info).drop_duplicates(subset=["run_accession"])
        df_bl.to_csv(os.path.join(RES, "01_blomia_ena_runs.tsv"), sep="\t", index=False)
        print(df_bl[["run_accession", "study_accession", "scientific_name", "library_strategy", "instrument_platform", "base_count", "fastq_bytes"]].to_string(index=False))

    print("\nDONE Step 1 catalog query.")


if __name__ == "__main__":
    main()
