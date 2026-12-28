"""Download the public 2026 PDAC datasets used by the pipelines from Zenodo.

Files are checked against the MD5 checksums Zenodo publishes, and files that
are already present and valid are skipped.

    python scripts/download_data.py                  # scRNA + CosMx slide 1 (~810 MB)
    python scripts/download_data.py --only scrna
    python scripts/download_data.py --only cosmx_s2  # CosMx slide 2 (1.8 GB, opt-in)
"""

from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

DATASETS = {
    # Xu, Okuda, Treutlein, Camp et al. (2026-12-09), CC-BY-4.0
    # https://doi.org/10.5281/zenodo.24991053
    "scrna": {
        "record": "24991053",
        "dest": ROOT / "data/raw/scrna",
        "files": "*.h5ad",  # all 17 samples (~600 MB)
    },
    # Zavala, Shroyer, Powers, Delgado Coka et al., Stony Brook (2026-12-10), CC-BY-4.0
    # https://doi.org/10.5281/zenodo.25063596
    "cosmx": {
        "record": "25063596",
        "dest": ROOT / "data/raw/cosmx",
        "files": ["README.txt", "fov_sections.tsv", "sbu_cosmx_filtered.rds"],
    },
    # Slide 2 of the same record; large, so only fetched when asked for.
    "cosmx_s2": {
        "record": "25063596",
        "dest": ROOT / "data/raw/cosmx",
        "files": ["fov_sections.tsv", "sbu_2_cosmx_filtered.RDS"],
        "optional": True,
    },
}


def md5sum(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record_files(record: str) -> dict[str, dict]:
    with urllib.request.urlopen(f"https://zenodo.org/api/records/{record}") as resp:
        meta = json.load(resp)
    return {f["key"]: f for f in meta["files"]}


def fetch(record: str, name: str, info: dict, dest: Path) -> None:
    expected = info["checksum"].removeprefix("md5:")
    out = dest / name
    if out.exists() and md5sum(out) == expected:
        print(f"  ok      {name}")
        return
    url = f"https://zenodo.org/records/{record}/files/{name}?download=1"
    tmp = out.with_suffix(out.suffix + ".part")
    print(f"  fetch   {name} ({info['size'] / 1e6:.0f} MB)")
    urllib.request.urlretrieve(url, tmp)
    if md5sum(tmp) != expected:
        tmp.unlink()
        sys.exit(f"checksum mismatch for {name}")
    tmp.replace(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", choices=sorted(DATASETS), help="download one dataset")
    args = ap.parse_args()
    for key, ds in DATASETS.items():
        if (args.only and key != args.only) or (not args.only and ds.get("optional")):
            continue
        print(f"[{key}] Zenodo record {ds['record']}")
        ds["dest"].mkdir(parents=True, exist_ok=True)
        available = record_files(ds["record"])
        files = ds["files"]
        if isinstance(files, str):  # glob pattern over the record's files
            files = sorted(fnmatch.filter(available, files))
        for name in files:
            fetch(ds["record"], name, available[name], ds["dest"])


if __name__ == "__main__":
    main()
