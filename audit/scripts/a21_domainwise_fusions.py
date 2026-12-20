#!/usr/bin/env python3
"""
Audit step 21 (review item 3): domain-wise profile search of the untrimmed acariform proteomes.

Whole-sequence best-profile assignment can hide a fusion: a protein whose strongest domain belongs to a paralog
family could carry a second, weaker domain of a lost gene. Here every untrimmed protein of the 16 acariform
proteomes is searched (hmmsearch --domtblout, domain E <= 1e-3) with all target and decoy profiles of a01 plus
the chelicerate POLE1 segment and POLD1/POLA1 profiles. Each domain envelope is assigned to the profile with the
highest domain score among profiles whose envelopes overlap it by >= 50%. Any envelope assigned to a lost-gene
profile (POLE1 segments, POLE4, CTF18, DCC1, CTF8) is reported, with the protein's other domains.
Output: audit/results/a21_domainwise_lostgene_envelopes.tsv (empty table = none found), a21_domainwise_summary.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, DATA, run, manifest, proteome_path

W = WORK / "a21"
W.mkdir(parents=True, exist_ok=True)
LOST = ("POLE1", "POLE4", "CTF18", "DCC1", "CTF8")


def family(profile):
    p = profile.replace("pan_", "").replace("acari_", "").replace("ctrl_", "").replace("_chelicerate", "")
    return "POLE1" if p.startswith("POLE1") else p


def main():
    db = W / "profiles.hmm"
    extra = [DATA / "hmms" / f"{g}_chelicerate.hmm" for g in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLD1", "POLA1")]
    run(f"cat {WORK/'a01'/'all_profiles.hmm'} {' '.join(map(str, extra))} > {db}")
    man = manifest()
    acari = list(dict.fromkeys(s for s in man.index if man.loc[s, "group"] == "Acariformes" and man.loc[s, "want_prot"]))
    rows, summ = [], []
    for sid in acari:
        out = W / f"{sid}.domtbl"
        if not out.exists():
            run(f"{NICE} hmmsearch --domtblout {out} --domE 1e-3 -E 1e-3 --cpu {THREADS} {db} {proteome_path(sid)} > /dev/null")
        recs = []
        for line in open(out):
            if line.startswith("#"):
                continue
            p = line.split()
            recs.append(dict(protein=p[0], plen=int(p[2]), profile=p[3], dom_i_evalue=float(p[12]), dom_bits=float(p[13]),
                             env_from=int(p[19]), env_to=int(p[20])))
        d = pd.DataFrame(recs)
        n_env, lost_env = 0, []
        if len(d):
            d = d[d.dom_i_evalue <= 1e-3]
            for prot, g in d.groupby("protein"):
                g = g.sort_values("dom_bits", ascending=False)
                taken = []
                for r in g.itertuples():
                    overl = [t for t in taken if min(t.env_to, r.env_to) - max(t.env_from, r.env_from) + 1 >= 0.5 * (r.env_to - r.env_from + 1)]
                    if overl:
                        continue
                    taken.append(r)
                n_env += len(taken)
                for r in taken:
                    if family(r.profile) in LOST:
                        lost_env.append(dict(species=sid, protein=prot, protein_length=r.plen, profile=r.profile,
                                             envelope=f"{r.env_from}-{r.env_to}", domain_bits=r.dom_bits, domain_evalue=r.dom_i_evalue,
                                             other_domains=";".join(f"{family(t.profile)}:{t.env_from}-{t.env_to}:{t.dom_bits:.0f}"
                                                                    for t in taken if t is not r)))
        rows += lost_env
        summ.append(dict(species=sid, proteins_with_domains=int(d.protein.nunique()) if len(d) else 0,
                         assigned_envelopes=n_env, lost_gene_envelopes=len(lost_env)))
    pd.DataFrame(rows, columns=["species", "protein", "protein_length", "profile", "envelope", "domain_bits",
                                "domain_evalue", "other_domains"]).to_csv(OUT / "a21_domainwise_lostgene_envelopes.tsv", sep="\t", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(OUT / "a21_domainwise_summary.tsv", sep="\t", index=False)
    # per species and POLE1 segment: the best domain score on that segment's profile, and the profile that wins
    # the same envelope (the best alternative family)
    seg_rows = []
    for sid in acari:
        recs = []
        for line in open(W / f"{sid}.domtbl"):
            if line.startswith("#"):
                continue
            q = line.split()
            recs.append(dict(protein=q[0], profile=q[3], dom_i_evalue=float(q[12]), bits=float(q[13]),
                             env_from=int(q[19]), env_to=int(q[20])))
        d = pd.DataFrame(recs)
        for seg in ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail"):
            hits = d[d.profile == seg] if len(d) else d
            if not len(hits):
                seg_rows.append(dict(species=sid, segment=seg.replace("_chelicerate", ""), best_bits=0.0))
                continue
            b = hits.sort_values("bits", ascending=False).iloc[0]
            same = d[(d.protein == b.protein) & (d.profile != seg)]
            ov = same[[min(e, b.env_to) - max(f, b.env_from) + 1 >= 0.5 * (b.env_to - b.env_from + 1)
                       for f, e in zip(same.env_from, same.env_to)]]
            alt = ov.sort_values("bits", ascending=False).iloc[0] if len(ov) else None
            seg_rows.append(dict(species=sid, segment=seg.replace("_chelicerate", ""), best_bits=b.bits,
                                 domain_evalue=b.dom_i_evalue, protein=b.protein, envelope=f"{b.env_from}-{b.env_to}",
                                 best_alternative_profile=alt.profile if alt is not None else "",
                                 alternative_bits=alt.bits if alt is not None else 0.0,
                                 assigned_to=(alt.profile if alt is not None and alt.bits > b.bits else seg.replace("_chelicerate", ""))))
    pd.DataFrame(seg_rows).to_csv(OUT / "a21_pole1_segment_scores.tsv", sep="\t", index=False)
    print(pd.DataFrame(seg_rows).to_string(index=False))
    print(s.to_string(index=False))
    print(pd.DataFrame(rows).to_string(index=False) if rows else "no envelope assigned to a lost-gene profile")


if __name__ == "__main__":
    main()
