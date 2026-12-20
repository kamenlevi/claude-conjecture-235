#!/usr/bin/env python3
"""
Audit step 23 (review items 1 and 9): link the two TrEMBL dust-mite POLE1 entries named on the Conjecture #235
page (A0A6P6YC66, A0A6P6Y4D8; now deleted from UniProt) to the RefSeq-derived models of the 2017
D. pteronyssinus assembly. The first archived version of each entry is read from UniSave and matched by exact
sequence identity to the Ensembl Metazoa (release 63) peptides of ASM190122v2.
Output: audit/results/a23_trembl_dust_mite_pole1.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a00_common import OUT, WORK, NICE, run, read_fasta

W = WORK / "a23"
W.mkdir(parents=True, exist_ok=True)
ENTRIES = ["A0A6P6YC66", "A0A6P6Y4D8"]


def main():
    ens = read_fasta(next((WORK / "dl" / "ens2017").glob("*.pep.all.fa")))
    loci = pd.read_csv(OUT / "a11_dpt2017_scaffolds.tsv", sep="\t")
    rows = []
    for acc in ENTRIES:
        fa = W / f"{acc}_v1.fa"
        if not fa.exists():
            run(f"{NICE} curl -sfL -o {fa} 'https://rest.uniprot.org/unisave/{acc}?format=fasta&versions=1'")
        (hdr, seq), = read_fasta(fa).items()
        match = [k for k, v in ens.items() if v.rstrip("*") == seq.rstrip("*")]
        rows.append(dict(trembl=acc, unisave_header=hdr, length=len(seq), identical_2017_model=";".join(match)))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "a23_trembl_dust_mite_pole1.tsv", sep="\t", index=False)
    print(d.to_string(index=False))
    print(loci.to_string(index=False))


if __name__ == "__main__":
    main()
