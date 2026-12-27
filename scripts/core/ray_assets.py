"""Package native field payloads as lossless, offline-loadable scripts."""

import argparse
import base64
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from hashing import sha
from script_paths import ROOT
from verification import require

DATA = ROOT / "docs/demo/rays"


def generate(exe, destination):
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=exe.parent) as work:
        subprocess.run([exe, work], check=True)
        folder = Path(work)
        groups = {}
        with (folder / "fields.csv").open() as manifest:
            for row in csv.DictReader(manifest):
                name = row.pop("name")
                method = row.pop("method")
                cap = row.pop("kib")
                key = f"{name}-{method}-{cap}"
                payload = (folder / key).read_bytes()
                field = {k: int(v) for k, v in row.items()}
                require(len(payload) + 64 == field["bytes"] <= int(cap) * 1024, key)
                field["data"] = base64.b64encode(payload).decode("ascii")
                group = name if name == "ring" or int(cap) <= 64 else "detail"
                groups.setdefault(group, {})[key] = field
        for group, fields in groups.items():
            shape = "ring" if group == "ring" else "washer"
            model = json.loads((folder / f"{shape}.json").read_text())
            content = json.dumps(dict(model=model, fields=fields), separators=(",", ":"))
            (destination / f"{group}.js").write_text(f'window.rayData["{group}"]={content};\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    exe = args.exe.resolve()
    if args.check:
        with tempfile.TemporaryDirectory(dir=exe.parent) as check:
            generate(exe, Path(check))
            for file in Path(check).glob("*.js"):
                require(sha(file) == sha(DATA / file.name), f"Changed field data in {file.name}")
    else:
        generate(exe, DATA)
