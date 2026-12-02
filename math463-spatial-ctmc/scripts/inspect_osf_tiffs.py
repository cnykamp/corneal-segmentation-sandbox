#!/usr/bin/env python3
"""Inspect TIFF page/channel structure in the downloaded OSF corneal dataset.

This is deliberately an inventory and visual-QA step. It does not assume which
TIFF channel/page is the raw image, initial segmentation, cell mask, or guttae.
"""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image, ImageDraw


def split_planes(array: np.ndarray, axes: str) -> list[np.ndarray]:
    if array.ndim == 2:
        return [array]
    if array.ndim == 3:
        if len(axes) == 3 and axes[0] in {"C", "S", "I", "Q"} and array.shape[0] <= 8:
            return [array[i] for i in range(array.shape[0])]
        if len(axes) == 3 and axes[-1] in {"C", "S"} and array.shape[-1] <= 8:
            return [array[..., i] for i in range(array.shape[-1])]
        if array.shape[0] <= 8:
            return [array[i] for i in range(array.shape[0])]
        if array.shape[-1] <= 8:
            return [array[..., i] for i in range(array.shape[-1])]
    if array.ndim >= 4:
        first = array.reshape((-1,) + array.shape[-2:])
        return [first[i] for i in range(min(first.shape[0], 8))]
    raise ValueError(f"Unsupported TIFF array shape {array.shape} (axes={axes})")


def plane_stats(plane: np.ndarray) -> dict:
    arr = np.asarray(plane)
    finite = arr[np.isfinite(arr)] if np.issubdtype(arr.dtype, np.number) else arr.ravel()
    if finite.size == 0:
        return {"min": None, "max": None, "mean": None, "std": None, "unique_count": 0}
    unique_count = int(np.unique(finite).size) if finite.size <= 2_000_000 else None
    return {
        "min": float(np.min(finite)),
        "max": float(np.max(finite)),
        "mean": float(np.mean(finite)),
        "std": float(np.std(finite)),
        "unique_count": unique_count,
    }


def to_preview(plane: np.ndarray) -> Image.Image:
    arr = np.asarray(plane).astype(np.float32)
    lo, hi = np.nanpercentile(arr, [1, 99])
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = float(np.nanmin(arr)), float(np.nanmax(arr) + 1.0)
    scaled = np.clip((arr - lo) / (hi - lo), 0, 1)
    return Image.fromarray((scaled * 255).astype(np.uint8)).convert("RGB")


def inspect_file(path: Path, root: Path) -> tuple[dict, list[tuple[str, Image.Image]]]:
    previews: list[tuple[str, Image.Image]] = []
    series_records = []
    with tifffile.TiffFile(path) as tif:
        page_count = len(tif.pages)
        page_shapes = [list(page.shape) for page in tif.pages[:8]]
        for series_index, series in enumerate(tif.series):
            array = series.asarray()
            axes = series.axes
            planes = split_planes(array, axes)
            series_records.append({
                "series_index": series_index,
                "shape": list(array.shape),
                "axes": axes,
                "dtype": str(array.dtype),
                "plane_count": len(planes),
                "plane_stats": [plane_stats(plane) for plane in planes],
            })
            for plane_index, plane in enumerate(planes):
                previews.append((f"series{series_index}_plane{plane_index}", to_preview(plane)))
    first = series_records[0] if series_records else {}
    record = {
        "path": str(path.relative_to(root)),
        "bytes": path.stat().st_size,
        "tiff_page_count": page_count,
        "page_shapes_first_8": page_shapes,
        "series_count": len(series_records),
        "first_series_shape": first.get("shape"),
        "first_series_axes": first.get("axes"),
        "first_series_dtype": first.get("dtype"),
        "series": series_records,
    }
    return record, previews


def make_contact_sheet(items: list[tuple[str, Image.Image]], output: Path, max_items: int = 36) -> None:
    items = items[:max_items]
    if not items:
        return
    thumb_w, thumb_h, label_h = 260, 200, 28
    tiles = []
    for label, image in items:
        im = image.copy()
        im.thumbnail((thumb_w, thumb_h))
        tile = Image.new("RGB", (thumb_w, thumb_h + label_h), "white")
        tile.paste(im, ((thumb_w - im.width) // 2, 0))
        ImageDraw.Draw(tile).text((6, thumb_h + 6), label[:38], fill="black")
        tiles.append(tile)
    columns = 4
    rows = (len(tiles) + columns - 1) // columns
    sheet = Image.new("RGB", (columns * thumb_w, rows * (thumb_h + label_h)), "#e7edf2")
    for i, tile in enumerate(tiles):
        sheet.paste(tile, ((i % columns) * thumb_w, (i // columns) * (thumb_h + label_h)))
    output.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(output)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path("data/raw/osf_75kmu"))
    parser.add_argument("--output-dir", type=Path, default=Path("data/derived/osf_75kmu_inspection"))
    parser.add_argument("--max-files", type=int, default=None)
    parser.add_argument("--max-preview-planes", type=int, default=36)
    args = parser.parse_args()

    paths = sorted(list(args.data_root.rglob("*.tif")) + list(args.data_root.rglob("*.tiff")))
    if not paths:
        raise SystemExit(f"No TIFF files found under {args.data_root}. Run scripts/download_osf_dataset.py --download first.")
    if args.max_files is not None:
        paths = paths[:args.max_files]

    records = []
    previews = []
    for index, path in enumerate(paths, 1):
        try:
            record, planes = inspect_file(path, args.data_root)
            records.append(record)
            for label, image in planes:
                previews.append((f"{path.name}:{label}", image))
            print(f"[{index}/{len(paths)}] {path.name}: shape={record['first_series_shape']} axes={record['first_series_axes']} pages={record['tiff_page_count']}")
        except Exception as exc:
            records.append({"path": str(path.relative_to(args.data_root)), "error": repr(exc)})
            print(f"[WARN] {path.name}: {exc}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "tiff_inventory.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    pd.DataFrame(records).to_csv(args.output_dir / "tiff_inventory.csv", index=False)
    shape_counts = {}
    for record in records:
        shape = record.get("first_series_shape")
        if shape:
            key = "x".join(map(str, shape))
            shape_counts[key] = shape_counts.get(key, 0) + 1
    summary = {
        "tiff_file_count": len(records),
        "first_series_shape_counts": shape_counts,
        "note": "A TIFF may contain multiple series and/or pages; inspect the per-series inventory before assigning channel semantics.",
    }
    (args.output_dir / "tiff_inventory_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    contact = args.output_dir / "tiff_preview_contact_sheet.png"
    make_contact_sheet(previews, contact, max_items=args.max_preview_planes)
    bundle = args.output_dir / "osf_tiff_inspection_bundle.zip"
    with zipfile.ZipFile(bundle, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        archive.write(args.output_dir / "tiff_inventory.csv", arcname="tiff_inventory.csv")
        archive.write(args.output_dir / "tiff_inventory.json", arcname="tiff_inventory.json")
        archive.write(args.output_dir / "tiff_inventory_summary.json", arcname="tiff_inventory_summary.json")
        if contact.exists():
            archive.write(contact, arcname="tiff_preview_contact_sheet.png")
    print(f"Inventory: {args.output_dir / 'tiff_inventory.csv'}")
    print(f"Preview sheet: {contact}")
    print(f"Inspection bundle: {bundle}")


if __name__ == "__main__":
    main()
