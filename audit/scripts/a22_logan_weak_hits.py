#!/usr/bin/env python3
"""
Audit step 22 (review item 4): what are the weak (40-50 bit) lost-gene assignments in Logan contigs?

A Logan contig is assigned to a family at >= 40 bits with a 5-bit margin (scripts/09 rule), but a lost-gene
presence call needs >= 50 bits (a04). Several acariform datasets carry 40-50 bit CTF18 assignments. Every Logan
contig assigned to a lost gene or to POLE2/POLE3/CHRAC15 at >= 40 bits (survey and Blomia datasets, after the
human and DERPC filters) is re-searched here by DIAMOND blastx against the paralog-aware reference of the genome
scan (a13: human seeds and decoys including RFC1-RFC5, RAD17 and ATAD5, chelicerate ortholog sets, the tick
DERPC and CTF8 parts as separate families, and the Ixodes proteome as background) and re-assigned with the a13
rule (best labelled family, >= 5-bit margin over the next labelled family; the background vetoes only if > 5 bits
higher).
Output: audit/results/a22_logan_weak_hits_reclassified.tsv, a22_logan_weak_hits_summary.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, OUT, WORK, NICE, THREADS, write_fasta, run

W = WORK / "a22"
W.mkdir(parents=True, exist_ok=True)
REF = WORK / "a13" / "ref"
GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE4", "CTF18", "DCC1", "CTF8", "POLE2", "POLE3", "CHRAC15"]
LOST = GENES[:7]


def main():
    gated = pd.read_csv(OUT / "a04_logan_decontaminated_gated.tsv", sep="\t").set_index("label")
    rows, seqs = [], []
    removed = pd.read_csv(OUT / "a04_logan_removed_hits.tsv", sep="\t")
    rem = {(r.label, r.contig): ("human-like" if r.human_like else "DERPC") for r in removed.itertuples()}
    for f in sorted((RES / "logan_forensics").glob("*_matched_contigs.tsv")):
        m0 = pd.read_csv(f, sep="\t")
        ctrl = m0[m0.gene.isin(["POLD1", "POLA1"])].ka_depth.median()
        m = m0[m0.gene.isin(GENES) & (m0.bitscore >= 40)]
        for r in m.itertuples():
            key = f"{r.label}|{r.gene}|{r.contig_id}"
            seqs.append((key, r.nt_seq))
            rows.append(dict(label=r.label, species=r.species, clade=r.clade, gene=r.gene, contig=r.contig_id,
                             contig_len=r.nt_len, gc=r.gc_frac, depth_rel_to_POLD1_POLA1=r.ka_depth / ctrl if ctrl else float("nan"),
                             original_bits=r.bitscore, original_pident=r.pident, original_subject=r.subject,
                             a04_filter=rem.get((r.label, r.contig_id), "kept"), key=key))
    q = W / "contigs.fna"
    write_fasta(q, seqs)
    out = W / "blastx.tsv"
    run(f"{NICE} diamond blastx -q {q} -d {REF} --ultra-sensitive -e 10 -k 50 --threads {THREADS} --quiet "
        f"--outfmt 6 qseqid sseqid bitscore pident length -o {out}")
    h = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "bits", "pid", "len"])
    h["fam"] = h.s.str.split("|").str[0].str.replace(r"_(Ncat|Cnoncat|CysBtail|Ctail)$", "", regex=True)
    res = {}
    for k, g in h.groupby("q"):
        fb = g.groupby("fam").bits.max().sort_values(ascending=False)
        lab = fb.drop("other", errors="ignore")
        if len(lab) == 0 or ("other" in fb and fb["other"] > lab.iloc[0] + 5):
            res[k] = ("other", float(fb.get("other", 0)), lab.index[0] if len(lab) else "", float(lab.iloc[0]) if len(lab) else 0.0)
        else:
            rest = lab.drop(lab.index[0])
            fam = lab.index[0] if (len(rest) == 0 or lab.iloc[0] - rest.iloc[0] >= 5) else f"ambiguous({lab.index[0]}/{rest.index[0]})"
            res[k] = (fam, float(lab.iloc[0]), rest.index[0] if len(rest) else "", float(rest.iloc[0]) if len(rest) else 0.0)
    d = pd.DataFrame(rows)
    d["reassigned_family"] = [res.get(k, ("no hit", 0, "", 0))[0] for k in d.key]
    d["reassigned_bits"] = [res.get(k, ("no hit", 0, "", 0))[1] for k in d.key]
    d["runner_family"] = [res.get(k, ("no hit", 0, "", 0))[2] for k in d.key]
    d["runner_bits"] = [res.get(k, ("no hit", 0, "", 0))[3] for k in d.key]
    d["band"] = ["40-50 bits" if b < 50 else ">=50 bits" for b in d.original_bits]
    d["gene_family"] = d.gene.str.replace(r"_(Ncat|Cnoncat|CysBtail)$", "", regex=True)
    d["confirmed"] = d.reassigned_family == d.gene_family
    d["dataset_informative"] = [bool(gated.informative_for_absence.get(l, False)) for l in d.label]
    d = d.drop(columns="key")
    d.to_csv(OUT / "a22_logan_weak_hits_reclassified.tsv", sep="\t", index=False)
    d["dataset_set"] = ["Blomia forensic" if str(l).startswith("Btr_") else
                        ("acariform survey" if str(c).startswith("Acariformes") else "control survey") for l, c in zip(d.label, d.clade)]
    d.to_csv(OUT / "a22_logan_weak_hits_reclassified.tsv", sep="\t", index=False)
    s = (d[d.a04_filter == "kept"]
         .groupby(["dataset_set", "gene", "band"])
         .agg(contigs=("contig", "size"), datasets=("label", "nunique"), confirmed=("confirmed", "sum"),
              reassigned_to=("reassigned_family", lambda x: ";".join(f"{k}:{v}" for k, v in x.value_counts().items())))
         .reset_index())
    s.to_csv(OUT / "a22_logan_weak_hits_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
