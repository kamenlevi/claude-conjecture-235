#!/usr/bin/env python3
"""
Audit test 3: raw WGS read audit (original scripts/07b) - reproduce counts, remove the Varroa
self-hit advantage (leave-one-out: Varroa reads may not count hits to Varroa proteins), and
calibrate the acariform POLE1 deficit against genes that ARE present in the acariform genomes
but diverged (POLE2, POLE3, CHRAC15, PSF1, POLD2).

Inputs (read-only): results/raw_dna_clean/*_hits.tsv, *_reads.txt, results/07_selected_ena_raw_runs.tsv,
                    results/04_proteome_rbh_census.tsv, results/05_sixframe_genome_tblastn.tsv
Outputs: audit/results/a03_*.tsv
"""
import math
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import RES, OUT

RUNS = [("Tur_WGS", "SRR22077240", "Tur_urt"), ("Dpt_WGS", "SRR7617918", "Dpt_pte"),
        ("Dfa_WGS", "SRR3098964", "Dfa_far"), ("Btr_WGS", "SRR13742053", "Btr_tro"),
        ("Vde_WGS", "SRR11497757", "Vde_des")]
GENES = ["POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLE2", "POLE3", "POLE4", "CTF18", "DCC1",
         "CTF8", "CHRAC15", "POLD1", "POLD2", "POLA1", "MCM2", "PSF1"]
CTRL = ["POLD1", "POLA1", "MCM2"]


def classify(path, exclude_subject_prefixes=()):
    best, sec = {}, {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7:
            continue
        subj = p[1]
        sp = subj.split("|", 1)[1] if "|" in subj else ""
        if any(sp.startswith(x) for x in exclude_subject_prefixes):
            continue
        q, g, ev, bs = p[0], subj.split("|")[0], float(p[4]), float(p[5])
        if q not in best or bs > best[q][1]:
            if q in best and best[q][0] != g:
                sec[q] = best[q]
            best[q] = (g, bs, ev, line)
        elif g != best[q][0] and (q not in sec or bs > sec[q][1]):
            sec[q] = (g, bs, ev, line)
    counts = {g: 0 for g in GENES}
    kept = []
    for q, (g, bs, ev, line) in best.items():
        if g not in counts or bs < 40 or ev > 1e-4:
            continue
        s = sec.get(q)
        if s is not None and not (g.startswith("POLE1_") and s[0].startswith("POLE1_")) and bs - s[1] < 5:
            continue
        counts[g] += 1
        kept.append((q, g, bs, line.rstrip("\n")))
    return counts, kept


def main():
    meta = pd.read_csv(RES / "07_selected_ena_raw_runs.tsv", sep="\t", dtype=str)
    rows, kept_all = [], {}
    for label, acc, sid in RUNS:
        hits = RES / "raw_dna_clean" / f"{label}_{acc}_hits.tsv"
        n = int(open(RES / "raw_dna_clean" / f"{label}_{acc}_reads.txt").read())
        m = meta[meta.run_accession == acc]
        rl = float(m.base_count.iloc[0]) / float(m.read_count.iloc[0]) / 2 if len(m) else float("nan")
        c, kept = classify(hits)
        rows.append(dict(label=label, run=acc, species=sid, version="original", reads_scanned=n,
                         mean_read_len_bp=round(rl, 1), **c))
        kept_all[label] = kept
        if label == "Vde_WGS":
            c2, kept2 = classify(hits, exclude_subject_prefixes=("Vde_des", "Vja_jac"))
            rows.append(dict(label=label, run=acc, species=sid, version="leave_Varroa_out", reads_scanned=n,
                             mean_read_len_bp=round(rl, 1), **c2))
    df = pd.DataFrame(rows)
    df["ctrl_reads"] = df[CTRL].sum(axis=1)
    df["POLE1_Cterm"] = df.POLE1_Cnoncat + df.POLE1_CysBtail
    df["POLE1_all"] = df.POLE1_Ncat + df.POLE1_Cterm
    df.to_csv(OUT / "a03_rawread_counts_recomputed.tsv", sep="\t", index=False)
    print(df.to_string(index=False))

    # reproduce the published summary
    orig = pd.read_csv(RES / "07b_clean_raw_dna_cterm_summary.tsv", sep="\t")
    mism = []
    for _, r in df[df.version == "original"].iterrows():
        o = orig[orig.run == r.run].iloc[0]
        for g in GENES:
            if int(o[g]) != int(r[g]):
                mism.append((r.label, g, int(o[g]), int(r[g])))
    print("Mismatches vs results/07b summary:", mism or "none")

    # genome presence of each gene in the four acariform species (census RBH or six-frame RBH)
    cen = pd.read_csv(RES / "04_proteome_rbh_census.tsv", sep="\t")
    cen["present"] = cen.is_rbh & (cen.evalue <= 1e-5) & (cen.bitscore >= 35)
    six = pd.read_csv(RES / "05_sixframe_genome_tblastn.tsv", sep="\t")

    def present(sid, g):
        a = bool(cen[(cen.short_id == sid) & (cen.gene == g)].present.any())
        b = bool((six[(six.short_id == sid) & (six.gene == g)].rbh_bitscore > 0).any())
        return a or b

    ac = df[(df.version == "original") & (df.label != "Vde_WGS")]
    out = []
    for vver in ("original", "leave_Varroa_out"):
        v = df[(df.label == "Vde_WGS") & (df.version == vver)].iloc[0]
        vrate = {g: v[g] / v.ctrl_reads for g in GENES + ["POLE1_Cterm", "POLE1_all"]}
        # detection efficiency of present-but-diverged genes, relative to Varroa
        eff = {}
        for g in ["POLE2", "POLE3", "CHRAC15", "PSF1", "POLD2"]:
            exp_, obs = 0.0, 0
            for _, r in ac.iterrows():
                if present(r.species, g):
                    exp_ += vrate[g] * r.ctrl_reads
                    obs += r[g]
            eff[g] = (obs, exp_, obs / exp_ if exp_ else float("nan"))
        lam_full = {k: sum(vrate[k] * r.ctrl_reads for _, r in ac.iterrows()) for k in ("POLE1_Cterm", "POLE1_all", "POLE1_Ncat")}
        for k, lam in lam_full.items():
            obs = int(ac[k].sum())
            row = dict(varroa_version=vver, target=k, observed_acari=obs, expected_if_conserved=lam,
                       poisson_p0_if_conserved=math.exp(-lam),
                       fisher_p=fisher_exact([[obs, int(ac.ctrl_reads.sum())], [int(v[k]), int(v.ctrl_reads)]])[1])
            for g, (o, e, f) in eff.items():
                row[f"eff_{g}"] = f
                row[f"expected_at_{g}_eff"] = lam * f
                row[f"p0_at_{g}_eff"] = math.exp(-lam * f)
            out.append(row)
        for g, (o, e, f) in eff.items():
            print(f"[{vver}] detection efficiency {g}: observed {o} / expected {e:.1f} = {f:.3f}")
    cal = pd.DataFrame(out)
    cal.to_csv(OUT / "a03_rawread_calibrated_tests.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(cal.round(4).T.to_string())

    # the single CTF18 read in T. urticae
    for label in ("Tur_WGS",):
        for q, g, bs, line in kept_all[label]:
            if g in ("CTF18", "POLE4", "DCC1", "CTF8") or g.startswith("POLE1_"):
                print("Acariform lost-gene read:", label, line)


if __name__ == "__main__":
    main()
