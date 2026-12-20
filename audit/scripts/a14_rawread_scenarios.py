#!/usr/bin/env python3
"""
Audit step 14 (review item 5): raw-read sensitivity scenarios, per run, with confirmed positives only.

Inputs: audit/results/a03_rawread_counts_recomputed.tsv (read counts per gene and run, leave-Varroa-out),
        audit/results/a13_genome_calls.tsv (which calibration genes are present in each species' genome).
For each acariform run the expected number of POLE1 C-terminal reads (C-noncatalytic 1201-2000 plus CysB tail
2001-2286; 10 + 2 = 12 reads in Varroa, leave-self-out) is the Varroa rate per control read times the run's
control reads (POLD1 + POLA1 + MCM2). A calibration gene contributes a run only if the gene is present in that
species' genome (a13); so T. urticae, which lacks POLE2 and POLE3, never enters their calibration.
Detection efficiency = observed / expected reads of the calibration gene over its eligible runs, with an exact
Poisson 95% interval on the observed count. Outputs are sensitivity scenarios, not tests:
expected C-terminal reads, Poisson P(0), and the conditional P that all of the 12 Varroa C-terminal reads fall
in Varroa given the relative exposure (1 / (1 + E/12)^12; review p. 4).
Outputs: audit/results/a14_rawread_runs.tsv, audit/results/a14_rawread_scenarios.tsv
"""
import math
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, census

GENOME_MB = {"Tur_urt": 89.26, "Dpt_pte": 56.74, "Dfa_far": 62.43, "Btr_tro": 64.77, "Vde_des": 368.80}
READ_LEN = {"Btr_tro": 151.0}                      # ENA base_count / read_count / 2 for SRR13742053
CALIB = ["POLE2", "POLE3", "CHRAC15", "PSF1", "POLD2"]


def garwood(k):
    lo = 0.0 if k == 0 else chi2.ppf(0.025, 2 * k) / 2
    hi = chi2.ppf(0.975, 2 * (k + 1)) / 2
    return lo, hi


def main():
    d = pd.read_csv(OUT / "a03_rawread_counts_recomputed.tsv", sep="\t")
    calls = pd.read_csv(OUT / "a13_genome_calls.tsv", sep="\t")
    pres = {(r.genome, r.gene): bool(r.present) for r in calls.itertuples()}
    cen = census()                     # genes not scanned by a13 (POLD2): annotated-proteome presence
    for r in cen[cen.gene == "POLD2"].itertuples():
        pres[(r.short_id, "POLD2")] = pres.get((r.short_id, "POLD2"), False) or bool(r.present)
    v = d[(d.label == "Vde_WGS") & (d.version == "leave_Varroa_out")].iloc[0]
    ac = d[(d.version == "original") & (d.label != "Vde_WGS")].copy()
    ac["mean_read_len_bp"] = [READ_LEN.get(s, l) for s, l in zip(ac.species, ac.mean_read_len_bp)]
    ac["approx_depth_x"] = ac.reads_scanned * ac.mean_read_len_bp / (GENOME_MB_get(ac.species) * 1e6)
    vC = int(v.POLE1_Cterm)
    rate_C = vC / v.ctrl_reads
    ac["expected_Cterm_if_conserved"] = rate_C * ac.ctrl_reads
    for g in CALIB:
        ac[f"{g}_present_in_genome"] = [pres.get((s, g), False) for s in ac.species]
        ac[f"{g}_expected"] = v[g] / v.ctrl_reads * ac.ctrl_reads
    keep = ["label", "run", "species", "reads_scanned", "mean_read_len_bp", "approx_depth_x", "ctrl_reads",
            "POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "expected_Cterm_if_conserved"]
    for g in CALIB:
        keep += [g, f"{g}_expected", f"{g}_present_in_genome"]
    ac[keep].to_csv(OUT / "a14_rawread_runs.tsv", sep="\t", index=False)

    lam_full = float(ac.expected_Cterm_if_conserved.sum())
    rows = [dict(scenario="as conserved as in Varroa", eligible_runs="all 4", observed=None, expected=None,
                 efficiency=1.0, eff_lo=1.0, eff_hi=1.0, expected_Cterm=lam_full,
                 expected_lo=lam_full, expected_hi=lam_full)]
    for g in CALIB:
        el = ac[ac[f"{g}_present_in_genome"]]
        obs, exp_ = int(el[g].sum()), float(el[f"{g}_expected"].sum())
        if exp_ == 0:          # no Varroa reads for this gene: it cannot calibrate anything
            continue
        lo, hi = garwood(obs)
        eff = obs / exp_ if exp_ else float("nan")
        # the efficiency is estimated only on runs whose species carry the calibration gene, then applied to
        # the C-terminal expectation of all four runs
        rows.append(dict(scenario=f"{g}-like detection", eligible_runs=",".join(el.label), observed=obs,
                         expected=round(exp_, 2), efficiency=eff, eff_lo=lo / exp_, eff_hi=hi / exp_,
                         expected_Cterm=lam_full * eff, expected_lo=lam_full * lo / exp_, expected_hi=lam_full * hi / exp_))
    s = pd.DataFrame(rows)
    s["poisson_p0"] = [math.exp(-x) for x in s.expected_Cterm]
    s["poisson_p0_at_eff_lo"] = [math.exp(-x) for x in s.expected_lo]
    s["poisson_p0_at_eff_hi"] = [math.exp(-x) for x in s.expected_hi]
    s["conditional_p_all_12_in_Varroa"] = [1.0 / (1.0 + x / vC) ** vC for x in s.expected_Cterm]
    s["varroa_Cterm_reads"] = vC
    s.to_csv(OUT / "a14_rawread_scenarios.tsv", sep="\t", index=False)
    # Detection power of the independent D. farinae run SRR3098964 (review item 8): reads expected for a host
    # POLE1, scaled from its POLD1 reads by the Varroa POLE1/POLD1 read ratio, under each scenario
    dfa = ac[ac.label == "Dfa_WGS"].iloc[0]
    pw = []
    for sc in s.itertuples():
        for seg, num in (("whole POLE1", v.POLE1_all), ("C-terminal half + CysB tail", v.POLE1_Cterm)):
            lam = num / v.POLD1 * dfa.POLD1 * sc.efficiency
            pw.append(dict(run=dfa.run, POLD1_reads=int(dfa.POLD1), POLE1_reads_observed=int(dfa.POLE1_Ncat + dfa.POLE1_Cnoncat + dfa.POLE1_CysBtail),
                           scenario=sc.scenario, segment=seg, varroa_ratio_to_POLD1=num / v.POLD1, expected=lam, poisson_p0=math.exp(-lam)))
    pd.DataFrame(pw).to_csv(OUT / "a14_dfa_run_detection_power.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(pw).round(4).to_string(index=False))
    print(ac[keep].round(3).to_string(index=False))
    print(s.round(4).to_string(index=False))


def GENOME_MB_get(species):
    return pd.Series([GENOME_MB[s] for s in species], index=species.index)


if __name__ == "__main__":
    main()
