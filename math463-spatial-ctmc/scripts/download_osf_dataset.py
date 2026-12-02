#!/usr/bin/env python3
"""Inventory and optionally download the public OSF 75KMU corneal dataset.

Default behavior is inventory-only. Add --download to fetch all public files.
The script preserves OSF folder paths, follows pagination, records file sizes
and SHA-256 hashes, and verifies hashes when the API supplies them.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

NODE_ID = "75kmu"
PROJECT_URL = "https://osf.io/75kmu/"
API_ROOT = f"https://api.osf.io/v2/nodes/{NODE_ID}/files/osfstorage/?page[size]=100"
USER_AGENT = "MATH463-corneal-spatial-CTMC/0.4 (academic research data inventory)"


def request_bytes(url: str, timeout: int = 90, retries: int = 4) -> bytes:
    last_error: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(
            url,
            headers={"User-Agent": USER_AGENT, "Accept": "application/vnd.api+json"},
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as response:
                return response.read()
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_error = exc
            if attempt + 1 < retries:
                time.sleep(min(2 ** attempt, 8))
    raise RuntimeError(f"Request failed for {url}: {last_error}")


def request_json(url: str) -> dict:
    return json.loads(request_bytes(url).decode("utf-8"))


def folder_children_url(item: dict) -> str:
    relationships = item.get("relationships", {})
    files_rel = relationships.get("files", {})
    related = files_rel.get("links", {}).get("related", {}).get("href")
    if related:
        return related if "page[size]" in related else related + ("&" if "?" in related else "?") + "page[size]=100"
    folder_id = item.get("id")
    return f"https://api.osf.io/v2/nodes/{NODE_ID}/files/osfstorage/{folder_id}/?page[size]=100"


def collect_osf_files(root_url: str = API_ROOT) -> list[dict]:
    queue = [root_url]
    seen_urls: set[str] = set()
    seen_file_ids: set[str] = set()
    files: list[dict] = []
    while queue:
        url = queue.pop(0)
        if url in seen_urls:
            continue
        seen_urls.add(url)
        payload = request_json(url)
        for item in payload.get("data", []):
            attrs = item.get("attributes", {})
            kind = attrs.get("kind")
            if kind == "folder":
                queue.append(folder_children_url(item))
                continue
            if kind != "file" or item.get("id") in seen_file_ids:
                continue
            seen_file_ids.add(item.get("id"))
            extra = attrs.get("extra", {}) or {}
            hashes = extra.get("hashes", {}) or {}
            materialized_path = attrs.get("materialized_path") or f"/{attrs.get('name', item.get('id'))}"
            links = item.get("links", {})
            files.append({
                "id": item.get("id"),
                "name": attrs.get("name"),
                "path": materialized_path,
                "kind": kind,
                "size": attrs.get("size"),
                "date_modified": attrs.get("date_modified"),
                "download_url": links.get("download"),
                "sha256": hashes.get("sha256"),
                "md5": hashes.get("md5"),
            })
        next_url = payload.get("links", {}).get("next")
        if next_url:
            queue.append(next_url)
    return sorted(files, key=lambda x: x["path"].lower())


def stream_download(record: dict, root: Path, overwrite: bool = False) -> dict:
    rel = record["path"].lstrip("/")
    destination = root / rel
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not overwrite:
        digest = hashlib.sha256(destination.read_bytes()).hexdigest()
        if record.get("sha256") and digest != record["sha256"]:
            raise RuntimeError(f"Existing file hash mismatch: {destination}")
        if record.get("size") is not None and destination.stat().st_size != int(record["size"]):
            raise RuntimeError(f"Existing file size mismatch: {destination}")
        return {"path": rel, "size": destination.stat().st_size, "sha256": digest, "skipped": True}

    url = record.get("download_url")
    if not url:
        raise RuntimeError(f"No OSF download URL for {record['path']}")
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    temporary = destination.with_suffix(destination.suffix + ".part")
    digest = hashlib.sha256()
    size = 0
    with urllib.request.urlopen(request, timeout=180) as response, temporary.open("wb") as handle:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            handle.write(chunk)
            digest.update(chunk)
            size += len(chunk)
    actual_hash = digest.hexdigest()
    if record.get("size") is not None and size != int(record["size"]):
        temporary.unlink(missing_ok=True)
        raise RuntimeError(f"Size mismatch for {record['path']}: expected {record['size']}, got {size}")
    if record.get("sha256") and actual_hash != record["sha256"]:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(f"SHA-256 mismatch for {record['path']}")
    temporary.replace(destination)
    return {"path": rel, "size": size, "sha256": actual_hash, "skipped": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory-only", action="store_true", help="Only inventory OSF storage (the default)")
    parser.add_argument("--download", action="store_true", help="Download all files after inventory")
    parser.add_argument("--output", type=Path, default=Path("data/raw/osf_75kmu"))
    parser.add_argument("--manifest", type=Path, default=Path("data/manifests/osf_75kmu_inventory.json"))
    parser.add_argument("--max-total-gb", type=float, default=5.0)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    records = collect_osf_files()
    total_bytes = sum(int(x.get("size") or 0) for x in records)
    inventory = {
        "project_url": PROJECT_URL,
        "doi": "10.17605/OSF.IO/75KMU",
        "osf_node_id": NODE_ID,
        "file_count": len(records),
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / (1024 ** 3), 4),
        "extensions": sorted({Path(x["name"]).suffix.lower() for x in records if x.get("name")}),
        "files": records,
        "download_status": "not_downloaded",
    }
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(json.dumps(inventory, indent=2), encoding="utf-8")
    print(f"OSF inventory: {len(records)} files; {total_bytes:,} bytes ({inventory['total_gb']} GiB)")
    print(f"Inventory saved: {args.manifest}")

    if not args.download:
        print("Inventory only. Re-run with --download to fetch the files.")
        return
    if inventory["total_gb"] > args.max_total_gb:
        raise SystemExit(
            f"Dataset size {inventory['total_gb']} GiB exceeds --max-total-gb={args.max_total_gb}. "
            "Review the inventory and raise the limit if appropriate."
        )

    results = []
    with cf.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {pool.submit(stream_download, record, args.output, args.overwrite): record for record in records}
        for future in cf.as_completed(futures):
            result = future.result()
            results.append(result)
            print(f"Fetched {result['path']} ({result['size']:,} bytes)")
    inventory["download_status"] = "downloaded_and_hash_checked"
    inventory["download_results"] = sorted(results, key=lambda x: x["path"].lower())
    args.manifest.write_text(json.dumps(inventory, indent=2), encoding="utf-8")
    print(f"Downloaded files to: {args.output}")


if __name__ == "__main__":
    main()
