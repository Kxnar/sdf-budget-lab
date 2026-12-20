"""Capture the source, executable and outputs of a single study run."""

import json
import platform
import shutil
import subprocess

from hashing import sha
from script_paths import ROOT


def write_manifest(folder):
    manifest = folder / "SHA256SUMS.json"
    hashes = {
        path.relative_to(folder).as_posix(): sha(path)
        for path in sorted(folder.rglob("*"))
        if path.is_file() and path != manifest
    }
    manifest.write_text(json.dumps(hashes, indent=2))


def run_study(out, exe, protocol, arguments, *, inputs=None, fixtures=False):
    """Record partial results and propagate the benchmark exit status, even on failure."""
    snapshot = out.with_name(out.name + "-source")
    if out.exists() or snapshot.exists():
        raise ValueError("Use fresh output and source directories")
    snapshot.mkdir(parents=True)
    files = [ROOT / "CMakeLists.txt", ROOT / "docs" / protocol]
    for folder in ("src", "include", "tests", "scripts"):
        files.extend(
            path for path in (ROOT / folder).rglob("*") if path.suffix in (".cpp", ".hpp", ".py")
        )
    if fixtures:
        files.extend(path for path in (ROOT / "fixtures").rglob("*") if path.is_file())
    for src in files:
        dst = snapshot / src.relative_to(ROOT)
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    shutil.copy2(exe, snapshot / exe.name)
    for name, path in (inputs or {}).items():
        shutil.copy2(path, snapshot / name)

    command = [str(exe.resolve()), "--out", str(out.resolve()), *arguments]
    (snapshot / "run.json").write_text(
        json.dumps(dict(command=command, platform=platform.platform()), indent=2)
    )
    write_manifest(snapshot)
    result = subprocess.run(command, check=False)
    if out.exists():
        (out / "EXIT_CODE").write_text(str(result.returncode))
        write_manifest(out)
    return result.returncode
