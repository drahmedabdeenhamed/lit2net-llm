#!/usr/bin/env python3
"""Retrieve the KEGG estrogen signaling pathway (hsa04915) in KGML format.
KEGG files are not redistributed here, in line with KEGG's terms of use.
Usage:  python3 code/fetch_kegg.py      -> data/hsa04915.xml
The paper used the KGML downloaded on May 23, 2026; later KEGG releases may differ slightly."""
import os, urllib.request
here = os.path.dirname(os.path.abspath(__file__)); dst = os.path.join(here, "..", "data", "hsa04915.xml")
open(dst, "wb").write(urllib.request.urlopen("https://rest.kegg.jp/get/hsa04915/kgml", timeout=60).read())
print("saved", dst)
