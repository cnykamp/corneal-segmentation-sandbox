import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import download_osf_dataset as osf_downloader
from inspect_osf_tiffs import plane_stats, split_planes


def test_osf_inventory_recurses_folders_and_deduplicates(monkeypatch):
    root_url = "https://api.osf.io/root/"
    folder_url = "https://api.osf.io/folder/?page[size]=100"
    payloads = {
        root_url: {
            "data": [
                {
                    "id": "folder1",
                    "attributes": {"kind": "folder", "name": "images"},
                    "relationships": {"files": {"links": {"related": {"href": folder_url}}}},
                },
                {
                    "id": "file1",
                    "attributes": {"kind": "file", "name": "readme.txt", "size": 12,
                                   "materialized_path": "/readme.txt", "extra": {"hashes": {"sha256": "abc"}}},
                    "links": {"download": "https://files.osf.io/readme"},
                },
            ],
            "links": {"next": None},
        },
        folder_url: {
            "data": [
                {
                    "id": "file2",
                    "attributes": {"kind": "file", "name": "sample.tif", "size": 100,
                                   "materialized_path": "/images/sample.tif", "extra": {"hashes": {}}},
                    "links": {"download": "https://files.osf.io/sample"},
                }
            ],
            "links": {"next": None},
        },
    }
    monkeypatch.setattr(osf_downloader, "request_json", lambda url: payloads[url])
    records = osf_downloader.collect_osf_files(root_url)
    assert [r["path"] for r in records] == ["/images/sample.tif", "/readme.txt"]
    assert records[1]["sha256"] == "abc"


def test_split_planes_handles_channel_first_and_channel_last():
    channel_first = np.zeros((2, 12, 16), dtype=np.uint16)
    channel_last = np.zeros((12, 16, 2), dtype=np.uint16)
    assert len(split_planes(channel_first, "CYX")) == 2
    assert all(p.shape == (12, 16) for p in split_planes(channel_first, "CYX"))
    assert len(split_planes(channel_last, "YXS")) == 2
    assert all(p.shape == (12, 16) for p in split_planes(channel_last, "YXS"))


def test_plane_stats_reports_numeric_summary():
    stats = plane_stats(np.array([[1, 2], [3, 4]], dtype=np.uint8))
    assert stats["min"] == 1.0
    assert stats["max"] == 4.0
    assert stats["mean"] == 2.5
    assert stats["unique_count"] == 4