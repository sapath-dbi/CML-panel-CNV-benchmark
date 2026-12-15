#!/usr/bin/env python3
import json
import os
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ANNOTATION = os.path.join(HERE, "..", "panels", "annotation")
CACHE = os.path.join(HERE, "ensembl")
SERVER = "https://rest.ensembl.org"
HEADERS = {"User-Agent": "cml-panel-benchmark/1.0", "Content-Type": "application/json", "Accept": "application/json"}


def query(name, path, body=None):
    target = os.path.join(CACHE, name)
    if not os.path.exists(target):
        data = json.dumps(body).encode("ascii") if body is not None else None
        req = urllib.request.Request(SERVER + path, data=data, headers=HEADERS, method="POST" if data else "GET")
        for attempt in range(6):
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    found = json.load(r)
                break
            except (urllib.error.URLError, TimeoutError):
                time.sleep(20 * (attempt + 1))
        else:
            raise RuntimeError(path)
        with open(target, "w", newline="\n", encoding="ascii") as fh:
            json.dump(found, fh, indent=1, sort_keys=True)
    return json.load(open(target, encoding="ascii"))


goi = [l.strip() for l in open(os.path.join(ANNOTATION, "GOI_genes.txt"), encoding="utf-8") if l.strip()]
panel = [l.split("\t")[3] for l in open(os.path.join(ANNOTATION, "V1_genes.bed"), encoding="utf-8")]
symbols = sorted(set(goi) | set(panel))
release = query("release_GRCh38.json", "/info/data")["releases"]
genes = query("gene_symbols_GRCh38.json", "/lookup/symbol/homo_sapiens", {"symbols": symbols})
missing = sorted(set(symbols) - set(genes))
ids = sorted(genes[g]["canonical_transcript"].split(".")[0] for g in symbols if g in genes)
transcripts = query("canonical_transcripts_GRCh38.json", "/lookup/id?expand=1&mane=1", {"ids": ids})

rows = []
for g in symbols:
    if g not in genes:
        continue
    gene = genes[g]
    tid, version = gene["canonical_transcript"].split(".")
    t = transcripts[tid]
    assert gene["assembly_name"] == t["assembly_name"] == "GRCh38" and str(t["version"]) == version and t["Parent"] == gene["id"]
    mane = [m for m in t.get("MANE", []) if m["type"] == "MANE_Select"]
    assert mane or g not in goi, g
    cds = t.get("Translation")
    for n, x in enumerate(t["Exon"], start=1):
        rows.append(["chr" + t["seq_region_name"], x["start"], x["end"], g, "+" if t["strand"] == 1 else "-", gene["id"], f"{tid}.{version}",
                     mane[0]["refseq_match"] if mane else "", "MANE_Select" if mane else "Ensembl_canonical", n, len(t["Exon"]),
                     cds["start"] if cds else "", cds["end"] if cds else "", "yes" if g in goi else "no"])
    starts = [x["start"] for x in t["Exon"]]
    assert starts == sorted(starts, reverse=t["strand"] == -1), g

with open(os.path.join(ANNOTATION, "gene_models.tsv"), "w", newline="\n", encoding="ascii") as fh:
    fh.write("\t".join(["chr", "exon_start", "exon_end", "gene", "strand", "ensembl_gene", "transcript", "refseq_match", "transcript_set", "exon_number",
                        "exon_count", "cds_start", "cds_end", "gene_of_interest"]) + "\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print("Ensembl release", release, ";", len(symbols), "symbols;", len({r[3] for r in rows}), "genes with a model;", len(rows), "exon rows; no Ensembl gene for:", missing,
      "; not MANE Select:", sorted({r[3] for r in rows if r[8] != "MANE_Select"}))
