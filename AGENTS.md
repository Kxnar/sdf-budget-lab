# Working in sdf-budget-lab

- Put C++ library code in `src/core/` or `src/compact/`, executables in `src/apps/`,
  and public headers in `include/sdf/`. Keep `.cpp` and `.hpp` files out of `src/` itself.
- Put Python drivers, verifiers, and report scripts in `scripts/<study>/`. Reuse
  `scripts/common/script_paths.py` and `scripts/common/hashing.py`. Keep `scripts/` free of
  loose Python files, and use explicit imports in scripts and tests.
- Keep C++ and Python tests in `tests/`, synthetic inputs in `fixtures/`, and study reports,
  protocols, and published evidence in `docs/`.
- Edit files in place and use Git for history. Avoid versioned or amended copies such as
  `*_amended*.py`, `*2.py`, `*3.py`, and `*_v2.py` duplicates.
- Format C++ with `.clang-format` and Python with Black and Ruff settings in `pyproject.toml`.
  Use the 100-column limit and keep statements readable without minified or semicolon-chained code.
- Keep local build artifacts and run or temporary output in the ignored `build*/` and `runs/`
  directories. Keep new archives, binary blobs, and files over 5 MiB out of Git. The frozen
  archives in `docs/` are legacy published evidence. Use snapshot `09ff910` for archival replay.

Enable the pre-commit hook with `git config core.hooksPath .githooks` and run
`python -m unittest discover -s tests -p "test_*.py"` before submitting changes.
