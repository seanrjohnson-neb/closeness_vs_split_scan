#!/usr/bin/env python3
"""Download the seven input networks (domainator HDF) from Zenodo into data/hdf.

    python3 scripts/download_data.py [--dest data/hdf] [--force] [--keep-zip]

Uses the Python standard library only, so it runs with any Python >= 3.8, inside the
container (`apptainer run hornung_benchmark.sif download`) or outside it. The archive is
checked against its SHA-256, and every extracted HDF against data/hdf/SHA256SUMS.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import shutil
import sys
import urllib.request
import zipfile
from pathlib import Path

RECORD = "https://doi.org/10.5281/zenodo.23891746"
URL = "https://zenodo.org/records/23891746/files/hdf_converted_from_Hornung_and_Terrapon_2023.zip"
ZIP_SHA256 = "9176549ae2e75b593466b11afc7c9ce71f83e070636f5dde9bcd4402a297e83c"
ZIP_NAME = URL.rsplit("/", 1)[1]
MEMBER = re.compile(r"[A-Za-z0-9_]+\.hdf")      # only plain <FAM>.hdf names are extracted


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def expected_sums(dest: Path) -> dict[str, str]:
    sums = {}
    for line in (dest / "SHA256SUMS").read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            sums[name.lstrip("*")] = digest
    return sums


def verify(dest: Path, sums: dict[str, str]) -> list[str]:
    """Names in SHA256SUMS that are missing or do not match."""
    return [n for n, d in sums.items() if not (dest / n).is_file() or sha256(dest / n) != d]


def download(url: str, out: Path) -> None:
    part = out.with_name(out.name + ".part")
    with urllib.request.urlopen(url) as r, open(part, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        for block in iter(lambda: r.read(1 << 22), b""):
            f.write(block)
            done += len(block)
            if total:
                print(f"\r  {done / 1e6:,.0f} / {total / 1e6:,.0f} MB", end="", file=sys.stderr)
    print(file=sys.stderr)
    part.replace(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    default = Path(__file__).resolve().parent.parent / "data" / "hdf"
    ap.add_argument("--dest", type=Path, default=default, help="folder holding SHA256SUMS (default: %(default)s)")
    ap.add_argument("--force", action="store_true", help="download even if every HDF is already present and valid")
    ap.add_argument("--keep-zip", action="store_true", help="keep the downloaded archive")
    args = ap.parse_args(argv)
    dest = args.dest
    if not (dest / "SHA256SUMS").is_file():
        sys.exit(f"error: {dest}/SHA256SUMS not found; --dest must be the repository's data/hdf folder")
    sums = expected_sums(dest)

    if not args.force and not verify(dest, sums):
        print(f"All {len(sums)} networks are already present and valid in {dest}.")
        return 0

    archive = dest / ZIP_NAME
    if archive.is_file() and sha256(archive) == ZIP_SHA256:
        print(f"Using the archive already in {dest}.")
    else:
        print(f"Downloading {URL}\n  (Zenodo record {RECORD}, ~181 MB)")
        download(URL, archive)
        got = sha256(archive)
        if got != ZIP_SHA256:
            archive.unlink()
            sys.exit(f"error: archive SHA-256 is {got}, expected {ZIP_SHA256}")

    with zipfile.ZipFile(archive) as z:
        for info in z.infolist():
            if MEMBER.fullmatch(info.filename) and info.filename in sums:
                print(f"  extracting {info.filename}")
                with z.open(info) as src, open(dest / info.filename, "wb") as out:
                    shutil.copyfileobj(src, out, 1 << 22)
    if not args.keep_zip:
        archive.unlink()

    bad = verify(dest, sums)
    if bad:
        sys.exit(f"error: missing or corrupt after extraction: {', '.join(bad)}")
    print(f"All {len(sums)} networks downloaded and verified in {dest}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
