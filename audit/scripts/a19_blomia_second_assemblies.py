#!/usr/bin/env python3
"""
Audit step 19 (review item 8): are the Blomia lost-gene Logan contigs contamination, a reference gap or a strain
difference?

  * The 22 Blomia Logan contigs that carry a lost-gene hit after filtering, and the 18 POLD1/POLA1/MCM2/PSF1
    control contigs of the same runs (a04 part E), are searched by blastn (E <= 1e-10) against three
    B. tropicalis assemblies from three groups: Wuxi (GCA_029204025.1, the reference used so far), CUHK
    (GCA_021650745.2) and University of Michigan (GCA_032466075.1).
  * They are also searched against the foreign genome found in two Dermatophagoides assemblies (the 11 unplaced
    D. farinae scaffolds and the 2017 D. pteronyssinus assembly, a11/a12).
  * Source-read support: the k-mer depth of each contig in its own Logan run (ka_depth) divided by the median
    depth of the control contigs of the same run.
Output: audit/results/a19_blomia_contigs_three_assemblies.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, OUT, WORK, NICE, THREADS, read_fasta, write_fasta, run, genome_db, DATA

W = WORK / "a19"
W.mkdir(parents=True, exist_ok=True)
DBS = {"Btr_Wuxi_GCA_029204025.1": genome_db("Btr_tro"),
       "Btr_CUHK_GCA_021650745.2": WORK / "a11" / "db_Btr_cuhk_GCA_021650745.2",
       "Btr_UMich_GCA_032466075.1": WORK / "a11" / "db_Btr_umich_GCA_032466075.1",
       "Dermatophagoides_foreign": W / "dermato_foreign"}


def main():
    seqs = pd.read_csv(OUT / "a12_dfa_sequences.tsv", sep="\t")
    dfa = read_fasta(DATA / "genomes" / "Dfa_far_GCF_024713945.1.fna")
    fa = W / "dermato_foreign.fna"
    items = [(k, dfa[k]) for k in seqs[seqs.cls == "unplaced"].sequence]
    d17 = read_fasta(next((WORK / "dl" / "dpt2017").rglob("*_genomic.fna")))
    items += [(k, d17[k]) for k in ("MQNO02000005.1", "MQNO02000008.1")]
    write_fasta(fa, items)
    if not Path(str(DBS["Dermatophagoides_foreign"]) + ".nsq").exists():
        run(f"{NICE} makeblastdb -in {fa} -dbtype nucl -out {DBS['Dermatophagoides_foreign']} > /dev/null")
    q = W / "btr_contigs.fna"
    lost = read_fasta(WORK / "a04" / "btr_surviving_contigs.fna")
    ctrl = read_fasta(WORK / "a04" / "btr_control_contigs.fna")
    write_fasta(q, [(f"lostgene|{k}", v) for k, v in lost.items()] + [(f"control|{k}", v) for k, v in ctrl.items()])
    hits = {}
    for name, db in DBS.items():
        out = W / f"bn_{name}.tsv"
        if not out.exists():
            run(f"{NICE} blastn -query {q} -db {db} -evalue 1e-10 -max_target_seqs 5 -num_threads {THREADS} "
                f"-outfmt '6 qseqid sseqid pident length qlen evalue bitscore' -out {out}")
        h = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "pid", "len", "qlen", "ev", "bits"]) \
            if out.stat().st_size else pd.DataFrame(columns=["q", "s", "pid", "len", "qlen", "ev", "bits"])
        hits[name] = h.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    # k-mer depth of each contig in its own run
    depth = {}
    for f in (RES / "logan_forensics").glob("Btr_*_matched_contigs.tsv"):
        m = pd.read_csv(f, sep="\t")
        for r in m.itertuples():
            depth[(r.label, r.contig_id)] = r.ka_depth
    rows = []
    for k, v in list(lost.items()) + list(ctrl.items()):
        kind = "lostgene" if k in lost else "control"
        label, gene, contig = k.split("|")[0], k.split("|")[1], k.split("|")[-1]
        r = dict(kind=kind, label=label, gene=gene, contig=contig, contig_len=len(v), ka_depth=depth.get((label, contig)))
        for name in DBS:
            h = hits[name]
            key = f"{kind}|{k}"
            r[f"{name}_pident"] = float(h.pid.get(key, 0.0)) if key in h.index else 0.0
            r[f"{name}_cov"] = round(float(h.len.get(key, 0)) / len(v), 3) if key in h.index else 0.0
        rows.append(r)
    d = pd.DataFrame(rows)
    med = d[d.kind == "control"].groupby("label").ka_depth.median()
    d["depth_rel_to_run_controls"] = [x / med.get(l, float("nan")) if pd.notna(x) else float("nan") for x, l in zip(d.ka_depth, d.label)]
    d.to_csv(OUT / "a19_blomia_contigs_three_assemblies.tsv", sep="\t", index=False)
    summ = []
    for kind, g in d.groupby("kind"):
        row = dict(kind=kind, n=len(g), median_depth_rel=g.depth_rel_to_run_controls.median())
        for name in DBS:
            row[f"{name}_matched"] = int((g[f"{name}_cov"] >= 0.5).sum())
        summ.append(row)
    s = pd.DataFrame(summ)
    s.to_csv(OUT / "a19_blomia_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(s.to_string(index=False))
    print(d[d.kind == "lostgene"][["label", "gene", "contig", "contig_len", "depth_rel_to_run_controls"] +
                                  [c for c in d.columns if c.endswith("_pident")]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
