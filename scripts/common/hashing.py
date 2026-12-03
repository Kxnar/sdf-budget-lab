"""SHA-256 helpers shared by evidence writers and verifiers."""

import hashlib
from pathlib import Path


def sha(path):
    """Return the hex SHA-256 digest of a file, streamed in 1 MiB blocks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
