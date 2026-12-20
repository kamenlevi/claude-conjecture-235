#!/usr/bin/env python3
"""
Step 2: Fetch curated human Swiss-Prot reference proteins for the complete 35-gene
eukaryotic replisome + CHRAC complex, split POLE1 into its 3 canonical domains
(N-catalytic, C-noncatalytic, CysB-tail), and fetch cryo-EM structures of the
Pol epsilon - CMG holoenzyme from RCSB PDB.
"""
import os
import time
import requests

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
SEED_DIR = os.path.join(BASE, "data", "seeds")
PDB_DIR = os.path.join(BASE, "data", "pdb")
os.makedirs(SEED_DIR, exist_ok=True)
os.makedirs(PDB_DIR, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Conjecture235Audit/1.0 (kamenlevi@gmail.com)"})

# Gene -> (UniProt Swiss-Prot accession, category)
GENES = {
    # Pol epsilon holoenzyme
    "POLE1":    ("Q07864", "Pol_epsilon"),
    "POLE2":    ("P56282", "Pol_epsilon"),
    "POLE3":    ("Q9NRF9", "Pol_epsilon_and_CHRAC"),
    "POLE4":    ("Q9NR33", "Pol_epsilon"),
    # CTF18-RFC clamp loader (binds Pol epsilon)
    "CTF18":    ("Q8WVB6", "CTF18_RFC"),
    "DCC1":     ("Q9BVC3", "CTF18_RFC"),
    "CTF8":     ("P0CG13", "CTF18_RFC"),
    # CHRAC chromatin remodeler control (binds POLE3)
    "CHRAC15":  ("Q9NRG0", "CHRAC_control"),
    "BAZ1A":    ("Q9NRL2", "CHRAC_control"),
    # Pol delta holoenzyme
    "POLD1":    ("P28340", "Pol_delta"),
    "POLD2":    ("P49005", "Pol_delta"),
    "POLD3":    ("Q15054", "Pol_delta"),
    "POLD4":    ("Q9HCU8", "Pol_delta"),
    # Pol alpha-primase
    "POLA1":    ("P09884", "Pol_alpha"),
    "POLA2":    ("Q14181", "Pol_alpha"),
    "PRIM1":    ("P49642", "Pol_alpha"),
    "PRIM2":    ("P49643", "Pol_alpha"),
    # Pol zeta (B-family specificity control)
    "REV3L":    ("O60673", "Pol_zeta_control"),
    # CMG helicase
    "MCM2":     ("P49736", "CMG_MCM"),
    "MCM3":     ("P25205", "CMG_MCM"),
    "MCM4":     ("P33991", "CMG_MCM"),
    "MCM5":     ("P33992", "CMG_MCM"),
    "MCM6":     ("Q14566", "CMG_MCM"),
    "MCM7":     ("P33993", "CMG_MCM"),
    "CDC45":    ("O75419", "CMG_CDC45"),
    "PSF1":     ("Q14691", "CMG_GINS"),
    "PSF2":     ("Q9Y248", "CMG_GINS"),
    "PSF3":     ("Q9BRX5", "CMG_GINS"),
    "SLD5":     ("Q9BRT9", "CMG_GINS"),
    # Clamp, canonical loader, fork protection, initiation
    "PCNA":     ("P12004", "Clamp_Loader"),
    "RFC1":     ("P35251", "Clamp_Loader"),
    "RFC2":     ("P35250", "Clamp_Loader"),
    "CLASPIN":  ("Q9HAW4", "Fork_Protection"),
    "TIMELESS": ("Q9UNS1", "Fork_Protection"),
    "TIPIN":    ("Q9BVW5", "Fork_Protection"),
    "WDHD1":    ("O75717", "Fork_Protection"),
    "TOPBP1":   ("Q92547", "Initiation"),
}


def fetch_uniprot_fasta(acc):
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    for i in range(4):
        r = SESSION.get(url, timeout=30)
        if r.status_code == 200 and r.text.startswith(">"):
            lines = r.text.strip().splitlines()
            header = lines[0]
            seq = "".join(lines[1:])
            return header, seq
        time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"Failed to fetch UniProt {acc}")


def main():
    out_all = os.path.join(SEED_DIR, "human_replisome_seeds.faa")
    meta_path = os.path.join(SEED_DIR, "human_replisome_seeds.tsv")
    records = []
    meta_rows = []
    for gene, (acc, cat) in GENES.items():
        header, seq = fetch_uniprot_fasta(acc)
        records.append((gene, acc, cat, seq))
        meta_rows.append(f"{gene}\t{acc}\t{cat}\t{len(seq)}")
        print(f"  {gene:10s} ({acc}) [{cat:22s}]: {len(seq):4d} aa")
        if gene == "POLE1":
            # Canonical domains matching Anthropic + structural boundaries:
            # 1-1200: N-terminal catalytic Exo+Pol domain
            # 1201-2000: C-terminal noncatalytic Pol-like domain (DUF1744 / POL2_C)
            # 2001-2286: C-terminal CysB / ZnF / POLE2-binding tail
            records.append(("POLE1_Ncat", acc, "Pol_epsilon_domain", seq[:1200]))
            records.append(("POLE1_Cnoncat", acc, "Pol_epsilon_domain", seq[1200:2000]))
            records.append(("POLE1_CysBtail", acc, "Pol_epsilon_domain", seq[2000:]))
        if gene == "POLA1":
            records.append(("POLA1_Ctail", acc, "Pol_alpha_domain", seq[1250:]))
        if gene == "POLD1":
            records.append(("POLD1_Ctail", acc, "Pol_delta_domain", seq[950:]))
        time.sleep(0.15)

    with open(out_all, "w") as f:
        for gene, acc, cat, seq in records:
            f.write(f">{gene}|HUMAN|{acc}|{cat}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + "\n")
    with open(meta_path, "w") as f:
        f.write("gene\tuniprot\tcategory\tlength\n" + "\n".join(meta_rows) + "\n")
    print(f"Wrote {len(records)} sequences to {out_all}")

    # Fetch cryo-EM structures of Human Pol epsilon + CMG (7PFO, 6XTX) and Yeast Pol epsilon + CMG (6HV9)
    # Use mmCIF format because large cryo-EM complexes exceed legacy PDB chain/atom limits!
    pdbs = ["7PFO", "6XTX", "7PLO", "6HV9"]
    for pdb_id in pdbs:
        cif_path = os.path.join(PDB_DIR, f"{pdb_id}.cif")
        if os.path.exists(cif_path) and os.path.getsize(cif_path) > 10000:
            print(f"  PDB {pdb_id}.cif already cached ({os.path.getsize(cif_path)//1024} KB)")
            continue
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        r = SESSION.get(url, timeout=60)
        if r.status_code == 200:
            with open(cif_path, "wb") as f:
                f.write(r.content)
            print(f"  Downloaded {pdb_id}.cif ({len(r.content)//1024} KB)")
        else:
            print(f"  [WARN] Could not download {pdb_id}.cif (HTTP {r.status_code})")


if __name__ == "__main__":
    main()
