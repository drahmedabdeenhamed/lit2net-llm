#!/usr/bin/env python3
"""Retrieve the DrugProt corpus (BioCreative VII track 1; not redistributed here) and write the gold abstracts in
MEDLINE format, as used in the paper.  Usage:  python3 code/fetch_drugprot.py
Source: Zenodo doi:10.5281/zenodo.5042151, file drugprot-gs-training-development.zip, licence CC BY 4.0
(Miranda-Escalada et al., Database 2023;2023:baad080). Downloaded for the paper on 2026-12-09.
Writes data/reference/drugprot/{training,development}/ and drugprot_<split>.medline, and checks the MD5 of the
MEDLINE files against those used in the paper."""
import hashlib, io, os, subprocess, sys, urllib.request, zipfile
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
G = "data/reference/drugprot"
URL = "https://zenodo.org/records/5042151/files/drugprot-gs-training-development.zip?download=1"
MD5 = {"training": "2a970b542fcfbe68dd452f20479cc921", "development": "f1eb85387639985b72c5910f1b8b1a86"}
z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL, timeout=300).read()))
for n in z.namelist():
    base = os.path.basename(n)
    for split in MD5:
        if base.startswith(f"drugprot_{split}_") and base.endswith(".tsv"):
            os.makedirs(f"{G}/{split}", exist_ok=True); open(f"{G}/{split}/{base}", "wb").write(z.read(n))
bad = 0
for split, md5 in MD5.items():
    subprocess.run([sys.executable, "code/checks/drugprot_benchmark.py", "--prepare", "--split", split], check=True)
    got = hashlib.md5(open(f"{G}/drugprot_{split}.medline", "rb").read()).hexdigest()
    print(f"{split}: MD5 {'matches the paper' if got == md5 else 'DIFFERS from the paper (' + got + ')'}"); bad += got != md5
sys.exit(bad)
