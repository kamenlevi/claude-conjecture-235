#!/usr/bin/env python3
"""
Audit step 17 (review item 3): can the proteome searches recover short, divergent proteins when the whole clade
that carries them is withheld from the profiles?

  A. Withhold Parasitiformes. Profiles for POLE4, CHRAC15, POLE3, CTF8, DCC1 and PSF1 are rebuilt from the
     non-acariform chelicerate alignments without any parasitiform sequence (Galendromus, Varroa x2, Ixodes,
     Rhipicephalus, Ornithodoros) and searched, together with the paralog-decoy profiles of a01, against the six
     parasitiform proteomes. Recovery = the known ortholog (census reciprocal best hit) scores E <= 1e-3 on the
     withheld-clade profile and scores best on it.
  B. Withhold Acariformes. The control-only profiles of a01 (ctrl_POLE2, ctrl_POLE3, ctrl_CHRAC15, ctrl_POLE4)
     and the non-acariform PSF1 profile, with the decoys, are searched against the 16 acariform proteomes.
     Recovery = the acariform ortholog identified by a01 (trimmed orthologs) scores E <= 1e-3 and best on the
     target profile. These acariform genes are as divergent as an acariform POLE4 would be expected to be.
Outputs: audit/results/a17_withheld_clade_recovery.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, THREADS, DATA, read_fasta, write_fasta, run, manifest, proteome_path, census

W = WORK / "a17"
W.mkdir(parents=True, exist_ok=True)
A01 = WORK / "a01"
PARA = ("Goc_occ", "Vde_des", "Vja_jac", "Isc_sca", "Rsa_san", "Otu_tur")
DECOYS = ["pan_NFYB", "pan_NFYC", "pan_DR1", "pan_DRAP1", "pan_RFC1", "pan_RFC2", "pan_RFC3", "pan_RFC4", "pan_RFC5",
          "pan_RAD17", "pan_ATAD5", "pan_POLD2", "pan_POLA2"]
GENES_A = ["POLE4", "CHRAC15", "POLE3", "CTF8", "DCC1", "PSF1"]


def hmmbuild_from_aln(aln_path, drop, name):
    a = read_fasta(aln_path)
    keep = {k: v for k, v in a.items() if not k.startswith(drop)}
    L = len(next(iter(keep.values())))
    cols = [i for i in range(L) if any(v[i] != "-" for v in keep.values())]
    sto = W / f"{name}.afa"
    write_fasta(sto, [(k, "".join(v[i] for i in cols)) for k, v in keep.items()])
    run(f"{NICE} hmmbuild --amino -n {name} {W/(name + '.hmm')} {sto} > /dev/null")
    return len(keep), len(a) - len(keep)


def extract(names, out):
    run(f"cat {' '.join(str(A01 / (n + '.hmm')) for n in names)} > {out}")


def search(hmmdb, sid, tag):
    out = W / f"{tag}_{sid}.tbl"
    if not out.exists():
        run(f"{NICE} hmmsearch --tblout {out} -E 1 --cpu {THREADS} {hmmdb} {proteome_path(sid)} > /dev/null")
    rows = []
    for line in open(out):
        if line.startswith("#"):
            continue
        p = line.split()
        rows.append(dict(target=p[0], profile=p[2], evalue=float(p[4]), bits=float(p[5])))
    return pd.DataFrame(rows)


def recovery(hits, target_profile, ortholog_ids):
    res = []
    for oid in ortholog_ids:
        h = hits[hits.target == oid].sort_values("bits", ascending=False)
        t = h[h.profile == target_profile]
        best = h.iloc[0] if len(h) else None
        res.append(dict(ortholog=oid, target_bits=float(t.bits.iloc[0]) if len(t) else 0.0,
                        target_evalue=float(t.evalue.iloc[0]) if len(t) else 1.0,
                        best_profile=best.profile if best is not None else "none",
                        best_bits=float(best.bits) if best is not None else 0.0,
                        recovered=bool(len(t) and t.evalue.iloc[0] <= 1e-3 and best.profile == target_profile)))
    return res


def main():
    cen = census()
    man = manifest()
    rows = []
    # ---- A: withhold Parasitiformes
    built = []
    for g in GENES_A:
        n_keep, n_drop = hmmbuild_from_aln(DATA / "hmms" / f"{g}_chelicerate.aln.faa", PARA + ("Para",), f"nopara_{g}")
        built.append(f"nopara_{g}")
    dbA = W / "dbA.hmm"
    extract(DECOYS, W / "decoys.hmm")
    run(f"cat {' '.join(str(W / (b + '.hmm')) for b in built)} {W/'decoys.hmm'} > {dbA}")
    for sid in [s for s in PARA if s in man.index]:
        hits = search(dbA, sid, "A")
        for g in GENES_A:
            ids = cen[(cen.short_id == sid) & (cen.gene == g) & cen.present].hit_id.unique().tolist()
            for r in recovery(hits, f"nopara_{g}", ids):
                rows.append(dict(test="A_withhold_Parasitiformes", species=sid, gene=g, **r))
    # ---- B: withhold Acariformes (control-only profiles)
    hmmbuild_from_aln(DATA / "hmms" / "PSF1_chelicerate.aln.faa", ("Acari",), "ctrl_PSF1")
    dbB = W / "dbB.hmm"
    extract(["ctrl_POLE2", "ctrl_POLE3", "ctrl_CHRAC15", "ctrl_POLE4"], W / "ctrlB.hmm")
    run(f"cat {W/'ctrlB.hmm'} {W/'ctrl_PSF1.hmm'} {W/'decoys.hmm'} > {dbB}")
    trimmed = pd.read_csv(OUT / "a01_trimmed_orthologs.tsv", sep="\t")
    acari = [s for s in man.index if man.loc[s, "group"] == "Acariformes" and man.loc[s, "want_prot"]]
    acari = list(dict.fromkeys(acari))
    for sid in acari:
        hits = search(dbB, sid, "B")
        for g in ["POLE2", "POLE3", "CHRAC15", "PSF1"]:
            if g == "PSF1":
                ids = cen[(cen.short_id == sid) & (cen.gene == g) & cen.present].hit_id.unique().tolist()
            else:
                col = "hit_id" if "hit_id" in trimmed.columns else trimmed.columns[2]
                ids = trimmed[(trimmed.short_id == sid) & (trimmed.gene == g)][col].unique().tolist() \
                    if "short_id" in trimmed.columns else []
            for r in recovery(hits, f"ctrl_{g}", ids):
                rows.append(dict(test="B_withhold_Acariformes", species=sid, gene=g, **r))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "a17_withheld_clade_recovery.tsv", sep="\t", index=False)
    s = d.groupby(["test", "gene"]).agg(orthologs=("recovered", "size"), recovered=("recovered", "sum"),
                                        median_target_bits=("target_bits", "median")).reset_index()
    s.to_csv(OUT / "a17_withheld_clade_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(s.to_string(index=False))
    print(d[~d.recovered].to_string(index=False))


if __name__ == "__main__":
    main()
