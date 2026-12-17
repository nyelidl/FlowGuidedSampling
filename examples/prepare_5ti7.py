"""Stage a verified, unmodified 5TI7 input set. No Python packages required."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile, BadZipFile

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / "runs" / "5ti7"
RELEASE = "v1.0.0-beta.1"
ASSET = "5TI7_initial_epoch400.zip"
ARCHIVE_SHA256 = "ae96ac07e3b4349cf07c60d0a9fa70b7535b3fe89df28a28c264ac09c780c76a"
EXPECTED = {name: digest for digest, name in
            (line.split() for line in (HERE / "5ti7.sha256").read_text().splitlines())}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(directory):
    for name, checksum in EXPECTED.items():
        path = directory / name
        if not path.is_file() or digest(path) != checksum:
            raise ValueError(f"Missing or modified {path}. Keep your work and use a new --output directory.")


def stage(archive, target):
    if digest(archive) != ARCHIVE_SHA256:
        raise ValueError(f"Incorrect SHA-256 for {archive}. Download {ASSET} from {RELEASE} again and use a fresh output directory.")
    with ZipFile(archive) as z:
        for name in EXPECTED:
            destination = target / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            with z.open(f"{Path(ASSET).stem}/{name}") as src, destination.open("xb") as out:
                shutil.copyfileobj(src, out)
    verify(target)


def prepare(archive, output):
    if output.exists():
        verify(output)
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as folder:
        target = Path(folder) / "case"
        if archive is None:
            if not shutil.which("gh"):
                raise ValueError(f"Install and sign in to GitHub CLI, or pass a local {ASSET}.")
            archive = Path(folder) / ASSET
            subprocess.run(["gh", "release", "download", RELEASE, "--repo",
                            "nyelidl/FlowGuidedSampling", "--pattern", ASSET, "--dir", folder],
                           check=True)
        stage(archive, target)
        target.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, help="Local ZIP, or omit to download with gh")
    parser.add_argument("--output", default=DEFAULT, type=Path)
    args = parser.parse_args()
    try:
        prepare(args.archive, args.output)
    except (ValueError, OSError, BadZipFile, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(f"5TI7 setup failed: {exc}")
    print(f"Verified epoch 400 (EMA), prepared inputs and three configs in {args.output}")


if __name__ == "__main__":
    main()
