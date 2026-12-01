#!/usr/bin/env python3
"""Retrieve Drugs@FDA (not redistributed here).  Usage:  python3 code/fetch_drugsfda.py  -> data/reference/drugsfda.zip
The paper used the release downloaded on the date in data/reference/DOWNLOADED_ON.txt; later releases differ slightly."""
import os, urllib.request
here = os.path.dirname(os.path.abspath(__file__)); dst = os.path.join(here, "..", "data", "reference", "drugsfda.zip")
req = urllib.request.Request("https://www.fda.gov/media/89850/download", headers={"User-Agent": "Mozilla/5.0"})
open(dst, "wb").write(urllib.request.urlopen(req, timeout=120).read()); print("saved", dst)
