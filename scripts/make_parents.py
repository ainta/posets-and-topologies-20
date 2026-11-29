"""Regenerate the canonical parent files in their production order."""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path


def file_matches(path, expected):
    if not path.is_file():
        return False
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest() == expected


def generate(generator, directory, report):
    directory.mkdir(parents=True, exist_ok=True)
    for key, expected in sorted(report["parent_fingerprints"].items(), key=lambda item: int(item[0])):
        path = directory / f"parents-{key}.d6"
        if not file_matches(path, expected):
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as temp:
                draft = Path(temp.name)
            try:
                with draft.open("wb") as output:
                    subprocess.run([generator, key, "t", "q"], stdout=output, check=True)
                if not file_matches(draft, expected):
                    raise ValueError(f"Generator output differs from the manifest for n={key}")
                os.replace(draft, path)
            finally:
                if draft.exists():
                    draft.unlink()
        print(f"Verified {path.name}  {expected}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generator", type=Path, default=Path("counter/nauty2_9_3/genposetg"))
    parser.add_argument("--directory", type=Path, default=Path("parents"))
    parser.add_argument("--result", type=Path, default=Path("data/T20-result.json"))
    args = parser.parse_args()
    generate(args.generator, args.directory, json.loads(args.result.read_text()))
