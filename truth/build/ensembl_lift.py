import json
import os
import time
import urllib.error
import urllib.request


def load(path):
    return json.load(open(path, encoding="ascii")) if os.path.exists(path) else {}


def save(path, cache):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\n", encoding="ascii") as fh:
        json.dump(cache, fh, indent=1, sort_keys=True)


def fetch(ch, s, e, cache):
    key = f"{ch}:{s}-{e}"
    if key not in cache:
        url = f"https://rest.ensembl.org/map/human/GRCh37/{key.replace('-', '..')}:1/GRCh38?content-type=application/json"
        req = urllib.request.Request(url, headers={"User-Agent": "cml-panel-benchmark/1.0"})
        for attempt in range(6):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    cache[key] = json.load(r)["mappings"]
                break
            except (urllib.error.URLError, TimeoutError):
                time.sleep(20 * (attempt + 1))
        else:
            raise RuntimeError(key)
        time.sleep(0.2)
    return cache[key]


def lift(ch, s, e, cache):
    blocks = sorted((b["original"]["start"], b["mapped"]["start"], b["mapped"]["end"]) for b in fetch(ch, s, e, cache)
                    if b["mapped"]["seq_region_name"] == ch and b["mapped"]["strand"] == 1)
    if not blocks:
        return None
    best, prev = [], []
    for i, (_, ms, me) in enumerate(blocks):
        j = max((k for k in range(i) if blocks[k][2] < ms), key=lambda k: best[k], default=None)
        best.append(me - ms + 1 + (best[j] if j is not None else 0))
        prev.append(j)
    i = max(range(len(blocks)), key=lambda k: best[k])
    kept = []
    while i is not None:
        kept.append(i)
        i = prev[i]
    return blocks[kept[-1]][1], blocks[kept[0]][2], len(blocks) - len(kept)
