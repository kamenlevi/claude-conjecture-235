"""Shared helpers for the Claude audit of Conjecture #235 (repo-relative paths; read-only on original files)."""
import os
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # project root (conjecture-235/)
AUD = ROOT / "audit"
RES = ROOT / "results"                               # original (Antigravity) results: read-only
DATA = ROOT / "data"
OUT = AUD / "results"
WORK = AUD / "work"                                  # large intermediates (not for release)
for d in (OUT, WORK):
    d.mkdir(parents=True, exist_ok=True)

NICE = "nice -n 19"
THREADS = int(os.environ.get("AUDIT_THREADS", "2"))


def read_fasta(path):
    seqs, name, buf = {}, None, []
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


def write_fasta(path, items):
    with open(path, "w") as f:
        for k, v in items:
            f.write(f">{k}\n{v}\n")


def run(cmd, check=True):
    print("+", cmd, flush=True)
    return subprocess.run(cmd, shell=True, check=check, capture_output=False)


def manifest():
    return pd.read_csv(RES / "03_panel_manifest.tsv", sep="\t").set_index("short_id")


def proteome_path(sid):
    m = manifest()
    return DATA / "proteomes" / f"{sid}_{m.loc[sid, 'accession']}.faa"


def genome_db(sid):
    return RES / "tblastn_tmp" / f"{sid}_nucldb"


def census():
    c = pd.read_csv(RES / "04_proteome_rbh_census.tsv", sep="\t")
    c["present"] = c["is_rbh"] & (c["evalue"] <= 1e-5) & (c["bitscore"] >= 35.0)
    return c


SEEDS = DATA / "seeds" / "human_replisome_extended.faa"
DOMAIN_SUBQ = ("POLE1_Ncat", "POLE1_Cnoncat", "POLE1_CysBtail", "POLA1_Ctail", "POLD1_Ctail")


def fwd_span(sid, gene, hit_id):
    """Subject span (1-based, inclusive) of all forward DIAMOND HSPs of the human `gene` seed on `hit_id`."""
    lo, hi, qlo, qhi = None, None, None, None
    with open(RES / "diamond_tmp" / f"{sid}_fwd.tsv") as f:
        for line in f:
            p = line.rstrip().split("\t")
            if p[0].split("|")[0] == gene and p[1] == hit_id:
                s0, s1 = sorted((int(p[8]), int(p[9])))
                q0, q1 = int(p[6]), int(p[7])
                lo = s0 if lo is None else min(lo, s0)
                hi = s1 if hi is None else max(hi, s1)
                qlo = q0 if qlo is None else min(qlo, q0)
                qhi = q1 if qhi is None else max(qhi, q1)
    return lo, hi, qlo, qhi


def reverse_best(sid):
    """{candidate_id: [(bitscore, human_gene), ...]} sorted, from original reverse DIAMOND search."""
    rb = {}
    with open(RES / "diamond_tmp" / f"{sid}_rev.tsv") as f:
        for line in f:
            p = line.rstrip().split("\t")
            g = p[1].split("|")[0]
            if g in DOMAIN_SUBQ:
                continue
            rb.setdefault(p[0], []).append((float(p[7]), g))
    return {k: sorted(v, reverse=True) for k, v in rb.items()}
