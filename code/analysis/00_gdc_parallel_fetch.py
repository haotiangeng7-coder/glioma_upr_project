#!/usr/bin/env python3
"""Fetch TCGA-GBM / TCGA-LGG 'STAR - Counts' files one by one from the GDC API
(the bundled tar endpoint is throttled on this network), placing each file where
TCGAbiolinks::GDCprepare expects it:
  data/raw/TCGA/GDCdata/<project>/Transcriptome_Profiling/Gene_Expression_Quantification/<file_id>/<file_name>
Usage: python3 -I r3_scripts/00_gdc_parallel_fetch.py <project_root>
"""
import json, os, sys, urllib.request, concurrent.futures as cf

ROOT = sys.argv[1]
API = "https://api.gdc.cancer.gov"

def manifest(project):
    filt = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
        {"op": "in", "content": {"field": "data_category", "value": ["Transcriptome Profiling"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
        {"op": "in", "content": {"field": "access", "value": ["open"]}}]}
    body = json.dumps({"filters": filt, "fields": "file_id,file_name,file_size,md5sum", "size": 5000}).encode()
    req = urllib.request.Request(API + "/files", data=body, headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=120))["data"]["hits"]

def fetch(project, h):
    d = os.path.join(ROOT, "data/raw/TCGA/GDCdata", project, "Transcriptome_Profiling",
                     "Gene_Expression_Quantification", h["file_id"])
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, h["file_name"])
    if os.path.exists(p) and os.path.getsize(p) == h["file_size"]:
        return "skip"
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{API}/data/{h['file_id']}", timeout=300) as r, open(p + ".part", "wb") as f:
                f.write(r.read())
            if os.path.getsize(p + ".part") == h["file_size"]:
                os.replace(p + ".part", p)
                return "ok"
        except Exception as e:  # retry on network errors
            err = e
    return f"FAIL {h['file_id']}"

for project in ["TCGA-GBM", "TCGA-LGG"]:
    hits = manifest(project)
    print(project, len(hits), "files", round(sum(h["file_size"] for h in hits) / 1e9, 2), "GB", flush=True)
    with cf.ThreadPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(lambda h: fetch(project, h), hits))
    print(project, {k: res.count(k) for k in set(res)}, flush=True)
