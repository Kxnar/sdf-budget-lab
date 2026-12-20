"""Repository paths shared by the study scripts.

Scripts live in ``scripts/<group>/`` and are run directly from the repository root, for
example ``python scripts/tail/tail_run.py``. A script that needs a shared helper starts with::

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
    from script_paths import ROOT  # noqa: E402

Importing this module puts every ``scripts/<group>/`` directory on ``sys.path``, so helpers
are imported by module name (``from tail_evidence import rows``) wherever they live.
"""

import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]
ROOT = SCRIPTS.parent
GROUPS = tuple(
    sorted(p for p in SCRIPTS.iterdir() if p.is_dir() and not p.name.startswith(("_", ".")))
)

for _group in reversed(GROUPS):
    if str(_group) not in sys.path:
        sys.path.insert(1, str(_group))


def script_path(name):
    """Return the path of a script given only its file name, e.g. ``"tail_run.py"``."""
    matches = [group / name for group in GROUPS if (group / name).is_file()]
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected exactly one scripts/*/{name}, found {len(matches)}")
    return matches[0]


def source_file(relative):
    """Locate a native source file by its historical repository path.

    ``src/`` may be organized into subdirectories (``src/core``, ``src/apps``, ...). When the
    historical path no longer exists, the file is found by name below the same top-level
    directory.
    """
    path = ROOT / relative
    if path.is_file():
        return path
    top, name = Path(relative).parts[0], Path(relative).name
    matches = sorted((ROOT / top).rglob(name))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected exactly one {top}/**/{name}, found {len(matches)}")
    return matches[0]


def generalization_driver_sources():
    """Shared generalization benchmark driver files, when the native tree provides them."""
    names = (
        "src/apps/generalization_driver.cpp",
        "src/apps/generalization_driver.hpp",
        "src/apps/generalization_io.hpp",
        "src/apps/generalization_rays.cpp",
        "src/apps/generalization_rays.hpp",
        "src/apps/benchmark_io.hpp",
    )
    return [ROOT / name for name in names if (ROOT / name).is_file()]
