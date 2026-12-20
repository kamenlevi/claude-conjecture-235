#!/usr/bin/env python3
"""
Step 3: Download curated 38-species comparative panel (proteomes + key genomes/GFF3)
spanning:
  - 16 annotated Acariformes (Trombidiformes + Sarcoptiformes)
  - 8 unannotated basal/divergent Acariformes genomes (Endeostigmata, Enarthronota,
    Eriophyoidea, Eupodoidea, Desmonomata, Heterostigmata)
  - 14 annotated Non-Acariform Chelicerate Controls spanning ALL 7 sister orders
    (Solifugae, Pseudoscorpiones, Opiliones, Parasitiformes [Mesostigmata + Ixodida],
     Araneae, Scorpiones, Xiphosura)
Uses parallel HTTP downloads from NCBI Datasets v2 API with retry and caching.
"""
import concurrent.futures
import io
import os
import time
import zipfile
import requests
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
PROT_DIR = os.path.join(BASE, "data", "proteomes")
GEN_DIR = os.path.join(BASE, "data", "genomes")
GFF_DIR = os.path.join(BASE, "data", "gff")
RES_DIR = os.path.join(BASE, "results")
for d in (PROT_DIR, GEN_DIR, GFF_DIR, RES_DIR):
    os.makedirs(d, exist_ok=True)

# (short_id, accession, species, group, suborder, want_prot, want_genome, want_gff)
PANEL = [
    # === ANNOTATED ACARIFORMES (16 species: Trombidiformes + Sarcoptiformes) ===
    ("Tur_urt", "GCF_039701765.1", "Tetranychus urticae",          "Acariformes", "Trombidiformes_Prostigmata", True, True, True),
    ("Pcr_cit", "GCF_014898815.1", "Panonychus citri",             "Acariformes", "Trombidiformes_Prostigmata", True, False, False),
    ("Tev_eva", "GCA_057930795.1", "Tetranychus evansi",           "Acariformes", "Trombidiformes_Prostigmata", True, False, False),
    ("Bob_obo", "GCF_050580445.1", "Brevipalpus obovatus",         "Acariformes", "Trombidiformes_Prostigmata", True, True, True),
    ("Dti_tin", "GCA_003675995.1", "Dinothrombium tinctorium",     "Acariformes", "Trombidiformes_Parasitengona", True, False, False),
    ("Lde_del", "GCA_003675905.2", "Leptotrombidium deliense",     "Acariformes", "Trombidiformes_Parasitengona", True, False, False),
    ("Fse_set", "GCA_019968535.1", "Fragariocoptes setiger",       "Acariformes", "Trombidiformes_Eriophyoidea", True, True, False),
    ("Dfa_far", "GCF_024713945.1", "Dermatophagoides farinae",     "Acariformes", "Sarcoptiformes_Astigmata",   True, True, True),
    ("Dpt_pte", "GCF_027571235.1", "Dermatophagoides pteronyssinus","Acariformes","Sarcoptiformes_Astigmata",   True, True, True),
    ("Btr_tro", "GCA_029204025.1", "Blomia tropicalis",            "Acariformes", "Sarcoptiformes_Astigmata",   True, True, True),
    ("Ssc_sca", "GCA_020844145.1", "Sarcoptes scabiei",            "Acariformes", "Sarcoptiformes_Astigmata",   True, True, False),
    ("Pov_ovi", "GCA_982319595.1", "Psoroptes ovis",               "Acariformes", "Sarcoptiformes_Astigmata",   True, False, False),
    ("Tpu_put", "GCA_021730765.1", "Tyrophagus putrescentiae",     "Acariformes", "Sarcoptiformes_Astigmata",   True, False, False),
    ("Ema_may", "GCA_002135145.1", "Euroglyphus maynei",           "Acariformes", "Sarcoptiformes_Astigmata",   True, False, False),
    ("Oni_nit", "GCF_028296485.1", "Oppia nitens",                 "Acariformes", "Sarcoptiformes_Oribatida",   True, True, True),
    ("Ono_nov", "GCA_905397405.1", "Oppiella nova",                "Acariformes", "Sarcoptiformes_Oribatida",   True, False, False),

    # === UNANNOTATED BASAL / DIVERGENT ACARIFORMES GENOMES (9 species) ===
    ("Ote_ten", "GCA_022876805.1", "Osperalycus tenerphagus",      "Acariformes_Basal", "Endeostigmata",                False, True, False),
    ("Ssp_end", "GCA_022884545.1", "Speleorchestes sp. AD1671",    "Acariformes_Basal", "Endeostigmata",                False, True, False),
    ("Hru_ruf", "GCA_988293125.1", "Hypochthonius rufulus",        "Acariformes_Basal", "Sarcoptiformes_Enarthronota",  False, True, False),
    ("Npa_pal", "GCA_988291575.1", "Nothrus palustris",            "Acariformes_Basal", "Sarcoptiformes_Desmonomata",   False, True, False),
    ("Alo_lon", "GCA_018873245.2", "Archegozetes longisetosus",    "Acariformes_Basal", "Sarcoptiformes_Desmonomata",   False, True, False),
    ("Hde_des", "GCA_022750525.2", "Halotydeus destructor",        "Acariformes_Basal", "Trombidiformes_Eupodoidea",    False, True, False),
    ("Aly_lyc", "GCA_015350385.1", "Aculops lycopersici",          "Acariformes_Basal", "Trombidiformes_Eriophyoidea",  False, True, False),
    ("Fpe_per", "GCA_062075706.1", "Floracarus perrepae",          "Acariformes_Basal", "Trombidiformes_Eriophyoidea",  False, True, False),
    ("Pla_lat", "GCA_040055235.1", "Polyphagotarsonemus latus",    "Acariformes_Basal", "Trombidiformes_Heterostigmata",False, True, False),

    # === NON-ACARIFORM CHELICERATE CONTROLS (14 species across ALL 7 sister orders!) ===
    ("Pju_jud", "GCA_986921225.1", "Paragaleodes judaicus",        "Control_Chelicerate", "Solifugae",                  True, False, False),
    ("Csc_pse", "GCA_030710605.1", "Cordylochernes scorpioides",   "Control_Chelicerate", "Pseudoscorpiones",           True, False, False),
    ("Lru_rup", "GCF_980474605.1", "Leiobunum rupestre",           "Control_Chelicerate", "Opiliones",                  True, False, False),
    ("Goc_occ", "GCF_000255335.2", "Galendromus occidentalis",     "Control_Chelicerate", "Parasitiformes_Mesostigmata",True, True, True),
    ("Vde_des", "GCF_002443255.2", "Varroa destructor",            "Control_Chelicerate", "Parasitiformes_Mesostigmata",True, True, True),
    ("Vja_jac", "GCF_002532875.1", "Varroa jacobsoni",             "Control_Chelicerate", "Parasitiformes_Mesostigmata",True, False, False),
    ("Isc_sca", "GCF_016920785.2", "Ixodes scapularis",            "Control_Chelicerate", "Parasitiformes_Ixodida",     True, False, True),
    ("Otu_tur", "GCF_037126465.1", "Ornithodoros turicata",        "Control_Chelicerate", "Parasitiformes_Ixodida",     True, False, False),
    ("Rsa_san", "GCF_013339695.2", "Rhipicephalus sanguineus",     "Control_Chelicerate", "Parasitiformes_Ixodida",     True, False, False),
    ("Pte_tep", "GCF_982258835.1", "Parasteatoda tepidariorum",    "Control_Chelicerate", "Araneae",                    True, False, False),
    ("Abr_bru", "GCF_947563725.1", "Argiope bruennichi",           "Control_Chelicerate", "Araneae",                    True, False, False),
    ("Sdu_dum", "GCF_044657685.1", "Stegodyphus dumicola",         "Control_Chelicerate", "Araneae",                    True, False, False),
    ("Csc_sco", "GCF_000671375.1", "Centruroides sculpturatus",    "Control_Chelicerate", "Scorpiones",                 True, False, False),
    ("Ttr_tri", "GCF_004210375.1", "Tachypleus tridentatus",       "Control_Chelicerate", "Xiphosura",                  True, False, False),
]


def download_one(item):
    sid, acc, sp, grp, sub, want_prot, want_gen, want_gff = item
    prot_out = os.path.join(PROT_DIR, f"{sid}_{acc}.faa")
    gen_out = os.path.join(GEN_DIR, f"{sid}_{acc}.fna")
    gff_out = os.path.join(GFF_DIR, f"{sid}_{acc}.gff")

    types = []
    if want_prot and not (os.path.exists(prot_out) and os.path.getsize(prot_out) > 10000):
        types.append("PROT_FASTA")
    if want_gen and not (os.path.exists(gen_out) and os.path.getsize(gen_out) > 100000):
        types.append("GENOME_FASTA")
    if want_gff and not (os.path.exists(gff_out) and os.path.getsize(gff_out) > 10000):
        types.append("GENOME_GFF")

    if not types:
        return (sid, acc, sp, "CACHED", os.path.exists(prot_out), os.path.exists(gen_out), os.path.exists(gff_out))

    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
    params = {"include_annotation_type": ",".join(types)}
    # Note: GENOME_FASTA is included by default if we omit or pass hydrated; datasets v2 accepts include_annotation_type=GENOME_FASTA,PROT_FASTA,GENOME_GFF
    for attempt in range(4):
        try:
            r = requests.get(url, params=params, timeout=300, stream=True)
            if r.status_code != 200:
                time.sleep(2 * (attempt + 1))
                continue
            buf = io.BytesIO()
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    buf.write(chunk)
            buf.seek(0)
            with zipfile.ZipFile(buf) as zf:
                for name in zf.namelist():
                    if want_prot and name.endswith("protein.faa"):
                        with zf.open(name) as src, open(prot_out, "wb") as dst:
                            dst.write(src.read())
                    elif want_gen and name.endswith("_genomic.fna"):
                        with zf.open(name) as src, open(gen_out, "wb") as dst:
                            dst.write(src.read())
                    elif want_gff and name.endswith("genomic.gff"):
                        with zf.open(name) as src, open(gff_out, "wb") as dst:
                            dst.write(src.read())
            return (sid, acc, sp, "OK", os.path.exists(prot_out), os.path.exists(gen_out), os.path.exists(gff_out))
        except Exception as e:
            if attempt == 3:
                return (sid, acc, sp, f"ERR:{e}", os.path.exists(prot_out), os.path.exists(gen_out), os.path.exists(gff_out))
            time.sleep(3 * (attempt + 1))
    return (sid, acc, sp, "FAILED", os.path.exists(prot_out), os.path.exists(gen_out), os.path.exists(gff_out))


def main():
    df = pd.DataFrame(PANEL, columns=["short_id", "accession", "species", "group", "suborder", "want_prot", "want_gen", "want_gff"])
    df.to_csv(os.path.join(RES_DIR, "03_panel_manifest.tsv"), sep="\t", index=False)
    print(f"Downloading panel of {len(PANEL)} species with 8 concurrent workers...")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(download_one, item) for item in PANEL]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            results.append(res)
            sid, acc, sp, st, hp, hg, hgf = res
            print(f"  [{st:6s}] {sid:8s} {acc:16s} {sp:30s} prot={int(hp)} gen={int(hg)} gff={int(hgf)}", flush=True)
    ok = sum(1 for r in results if r[3] in ("OK", "CACHED"))
    print(f"\nPanel download complete: {ok}/{len(PANEL)} OK/CACHED.")


if __name__ == "__main__":
    main()
