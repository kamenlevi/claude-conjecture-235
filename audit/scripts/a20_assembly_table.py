#!/usr/bin/env python3
"""
Audit step 20 (review items 3 and 12): one table of every assembly used, with completeness evidence.

For each assembly: accession, species, role, assembly level, sequencing technology, total length, contig and
scaffold N50, number of contigs, the BUSCO completeness that NCBI reports for RefSeq-annotated assemblies
(lineage and complete %; BUSCO was not run here for the other assemblies), and, for the 25 acariform
assemblies, how many of the four control replisome genes (POLD1, POLA1, MCM2, PSF1) the unified genome scan
(a13) recovers, and whether the accession is also listed on the Conjecture #235 page. Assembly metadata come from the NCBI Datasets v2 API (dataset_report), cached in audit/work/dl.
Output: audit/results/a20_assemblies.tsv
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, OUT, WORK, NICE, run

EXTRA = {"GCA_001901225.2": "D. pteronyssinus 2017 assembly used by Greenhalgh et al. 2020 (a11)",
         "GCA_021650745.2": "second B. tropicalis assembly (a19)", "GCA_032466075.1": "third B. tropicalis assembly (a19)",
         "GCA_034697745.1": "MetaInvert N. palustris (a18)", "GCA_034698185.1": "MetaInvert P. peltifer (a18)"}


def main():
    man = pd.read_csv(RES / "03_panel_manifest.tsv", sep="\t").drop_duplicates("short_id")
    accs = list(man.accession) + list(EXTRA)
    cache = WORK / "dl" / "assembly_reports_all.json"
    if not cache.exists():
        run(f"{NICE} curl -sfL -o {cache} 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{','.join(accs)}/dataset_report?page_size=100'")
    rep = {r["accession"]: r for r in json.load(open(cache)).get("reports", [])}
    calls = pd.read_csv(OUT / "a13_genome_calls.tsv", sep="\t")
    ctrl = calls[calls.gene.isin(["POLD1", "POLA1", "MCM2", "PSF1"])].groupby("genome").present.sum()
    rows = []
    for acc in accs:
        r = rep.get(acc, {})
        m = man[man.accession == acc]
        sid = m.short_id.iloc[0] if len(m) else ""
        if len(m):
            role = ("acariform, annotated proteome + genome" if m.want_prot.iloc[0] and str(m.group.iloc[0]).startswith("Acari")
                    else "acariform, genome only" if str(m.group.iloc[0]).startswith("Acari") else "control, annotated proteome")
        else:
            role = EXTRA[acc]
        s, a, ai = r.get("assembly_stats", {}), (r.get("annotation_info") or {}), r.get("assembly_info", {})
        b = a.get("busco") or {}
        rows.append(dict(accession=acc, short_id=sid, species=r.get("organism", {}).get("organism_name", m.species.iloc[0] if len(m) else ""),
                         role=role, submitter=ai.get("submitter"), bioproject=ai.get("bioproject_accession"),
                         assembly_level=ai.get("assembly_level"), sequencing_tech=ai.get("sequencing_tech"),
                         total_length_mb=round(int(s.get("total_sequence_length", 0)) / 1e6, 1),
                         contig_n50_kb=round(int(s.get("contig_n50", 0)) / 1e3, 1),
                         scaffold_n50_kb=round(int(s.get("scaffold_n50", 0)) / 1e3, 1),
                         n_contigs=s.get("number_of_contigs"), ncbi_busco_lineage=b.get("busco_lineage"),
                         ncbi_busco_complete_pct=round(100 * b["complete"], 1) if "complete" in b else None,
                         control_genes_found_by_a13=f"{int(ctrl[sid])}/4" if sid in ctrl.index else ""))
    d = pd.DataFrame(rows)
    # accessions listed on the Conjecture #235 page (compiled from the page on 2026-12-20; versions ignored)
    page = set(open(OUT / "a20_conjecture_page_accessions.txt").read().split())
    base = lambda a: a.split(".")[0].replace("GCF_", "GCA_")
    pb = {base(a) for a in page}
    d["also_on_conjecture_page"] = [base(a) in pb for a in d.accession]
    runs = ["SRR22077240", "SRR7617918", "SRR3098964", "SRR13742053", "SRR11497757", "SRR15535177", "SRR15535175",
            "SRR15968095"] + list(pd.read_csv(OUT / "a04_logan_decontaminated_gated.tsv", sep="\t").run)
    pd.DataFrame(dict(run=runs, also_on_conjecture_page=[base(r) in pb for r in runs])).to_csv(
        OUT / "a20_runs_shared_with_conjecture_page.tsv", sep="\t", index=False)
    d.to_csv(OUT / "a20_assemblies.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(d.drop(columns=["sequencing_tech"]).to_string(index=False))


if __name__ == "__main__":
    main()
