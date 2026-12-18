from pathlib import Path
import concurrent.futures
import hashlib
import json
import sys
import time
import urllib.request
import urllib.parse

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
META = ROOT / "data" / "metadata"
META.mkdir(parents=True, exist_ok=True)


files = [
    ("GSE138709", "GSE138709_RAW.tar"),
    ("GSE142784", "GSE142784_RAW.tar"),
    ("GSE107943", "GSE107943_rawread.txt.gz"),
    ("GSE107943", "GSE107943_RPKM.txt.gz"),
]
for batch in (1, 2):
    for suffix in ("matrix.mtx.gz", "genes.tsv.gz", "barcodes.tsv.gz", "samples.txt.gz"):
        files.append(("GSE125449", f"GSE125449_Set{batch}_{suffix}"))

def resource_url(accession, name):
    group = accession[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{group}/{accession}/suppl/{name}"

def acquire(item):
    accession, name = item
    target = RAW / accession / name
    target.parent.mkdir(parents=True, exist_ok=True)
    url = resource_url(accession, name)
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=45) as r:
        expected = int(r.headers.get("Content-Length", 0))
    if expected > 150_000_000:
        raise RuntimeError(f"Outside reviewed per-file size: {name} {expected}")
    if not target.exists() or (expected and target.stat().st_size != expected):
        part = target.with_name(name + ".part")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=90) as source, part.open("wb") as out:
                    while chunk := source.read(1024 * 1024):
                        out.write(chunk)
                if expected and part.stat().st_size != expected:
                    raise RuntimeError("Incomplete response")
                part.replace(target)
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2 * (attempt + 1))
    digest = hashlib.sha256()
    with target.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    rec = {"dataset": accession, "name": name, "url": url,
           "bytes": target.stat().st_size, "expected_bytes": expected,
           "sha256": digest.hexdigest(), "path": str(target)}
    print(json.dumps(rec), flush=True)
    return rec

if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        manifest = list(pool.map(acquire, files))
    (META / "download_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    for accession in ("GSE138709", "GSE142784", "GSE107943", "GSE125449"):
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?" + urllib.parse.urlencode(
            {"acc": accession, "targ": "gsm", "form": "text", "view": "brief"})
        target = META / f"{accession}_sample_metadata.soft"
        if not target.exists():
            with urllib.request.urlopen(url, timeout=90) as r:
                data = r.read(15_000_001)
            if len(data) > 15_000_000:
                raise RuntimeError("Unexpectedly large SOFT record")
            target.write_bytes(data)
    print("COMPLETE", flush=True)
