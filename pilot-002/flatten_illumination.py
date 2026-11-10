#!/usr/bin/env python3
"""Stage matching raw and illumination-corrected TIFFs for a Pilot 002 trial."""

import argparse
import json
import math
import shutil
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter


def flatten(image, sigma):
    """Remove a smooth additive background and rescale to 16-bit grayscale."""
    if image.ndim != 2 or image.dtype.kind not in "iuf":
        raise ValueError("Expected a single-channel grayscale image.")
    pixels = image.astype(np.float32)
    if not np.isfinite(pixels).all():
        raise ValueError("Expected finite grayscale intensities.")

    residual = pixels - gaussian_filter(pixels, sigma=sigma)
    low, high = np.percentile(residual, [1, 99])
    if high <= low:
        return np.zeros(pixels.shape, dtype=np.uint16)
    scaled = np.clip((residual - low) / (high - low), 0, 1)
    return np.rint(scaled * 65535).astype(np.uint16)


def selected_images(images, manifest):
    if manifest is None:
        paths = sorted(images.glob("*.tif"))
    else:
        files = json.loads(manifest.read_text(encoding="utf-8"))["files"]
        names = [item["name"] for item in files if item["split"] == "development"]
        if len(names) != len(set(names)):
            raise ValueError("Development image names must be unique.")
        if any(Path(name).name != name or Path(name).suffix != ".tif" for name in names):
            raise ValueError("Development entries must be plain .tif filenames.")
        paths = [images / name for name in names]
    if not paths:
        raise ValueError("No TIFF images selected.")
    for path in paths:
        if not path.is_file():
            raise ValueError(f"Missing input TIFF: {path.name}")
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("images", type=Path, help="Directory containing the original .tif images")
    parser.add_argument("work_dir", type=Path, help="New directory for raw and corrected inputs")
    parser.add_argument(
        "--development-manifest",
        type=Path,
        help="Use only the development split from the public input manifest",
    )
    parser.add_argument("--sigma", type=float, default=60, help="Background blur sigma in pixels")
    args = parser.parse_args()
    if not math.isfinite(args.sigma) or args.sigma <= 0:
        parser.error("--sigma must be finite and greater than zero.")
    try:
        paths = selected_images(args.images, args.development_manifest)
        args.work_dir.mkdir()
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))

    try:
        raw_dir = args.work_dir / "raw"
        raw_dir.mkdir()
        corrected_dir = args.work_dir / "corrected"
        corrected_dir.mkdir()
        for path in paths:
            raw_path = raw_dir / path.name
            shutil.copyfile(path, raw_path)
            with Image.open(raw_path) as image:
                if image.format != "TIFF" or image.n_frames != 1 or image.mode == "P":
                    raise ValueError(f"Expected a single-plane grayscale TIFF: {path.name}")
                corrected = flatten(np.asarray(image), args.sigma)
            Image.fromarray(corrected).save(corrected_dir / path.name)
    except (OSError, ValueError) as exc:
        shutil.rmtree(args.work_dir)
        parser.error(str(exc))


if __name__ == "__main__":
    main()
