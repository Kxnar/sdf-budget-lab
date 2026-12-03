import ast
import re
import subprocess
import unittest
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
SOURCE_DIRS = {"core", "compact", "apps"}
REQUIRED_FILES = (".clang-format", ".editorconfig", "pyproject.toml", "AGENTS.md", "CLAUDE.md")

# Match inline destinations and reference definitions, allowing angle brackets and link titles.
MARKDOWN_DESTINATION = r"(?:<([^>\n]+)>|((?:[^\s<>()]+|\([^()\n]*\))+))"
INLINE_LINK = re.compile(r"\]\(\s*" + MARKDOWN_DESTINATION + r"(?=\s|\))")
REFERENCE_LINK = re.compile(r"(?m)^ {0,3}\[[^\]\n]+\]:[ \t]*" + MARKDOWN_DESTINATION)
FENCED_CODE = re.compile(r"(?ms)^ {0,3}(`{3,}|~{3,})[^\n]*\n.*?^ {0,3}\1[ \t]*$")


class RepoHygieneTests(unittest.TestCase):
    def test_cpp_sources_live_in_source_subdirectories(self):
        source = ROOT / "src"
        misplaced = []
        for path in source.rglob("*"):
            if path.is_file() and path.suffix in {".cpp", ".hpp"}:
                parts = path.relative_to(source).parts
                if len(parts) == 1 or parts[0] not in SOURCE_DIRS:
                    misplaced.append(path.relative_to(ROOT).as_posix())
        self.assertEqual(sorted(misplaced), [])

    def test_python_scripts_live_in_subdirectories(self):
        loose = sorted(path.name for path in (ROOT / "scripts").glob("*.py") if path.is_file())
        self.assertEqual(loose, [])

    def test_no_amended_or_numbered_duplicate_scripts(self):
        duplicate = re.compile(r"_amended|[2-9]\.py$")
        misplaced = sorted(
            path.relative_to(ROOT).as_posix()
            for path in (ROOT / "scripts").rglob("*.py")
            if path.is_file() and duplicate.search(path.name)
        )
        self.assertEqual(misplaced, [])

    def test_python_imports_are_explicit(self):
        violations = []
        for folder in ("scripts", "tests"):
            for path in sorted((ROOT / folder).rglob("*.py")):
                if path.is_file():
                    relative = path.relative_to(ROOT).as_posix()
                    for node in ast.walk(ast.parse(path.read_bytes(), filename=relative)):
                        if isinstance(node, ast.ImportFrom) and node.names[0].name == "*":
                            violations.append(f"{relative}:{node.lineno}")
        self.assertEqual(violations, [])

    def test_no_root_sprawl_directories(self):
        sprawl = sorted(
            path.name
            for path in ROOT.iterdir()
            if path.is_dir()
            and (
                path.name in {"release_tools", "tmp"}
                or path.name.startswith(("replay-", "restart-"))
            )
        )
        self.assertEqual(sprawl, [])

        # CI and local studies write ignored outputs here. Reject only tracked run files.
        tracked_runs = subprocess.check_output(["git", "ls-files", "--", "runs/"], cwd=ROOT)
        self.assertEqual(tracked_runs, b"")

    def test_relative_markdown_links_resolve(self):
        documents = [
            ROOT / "README.md",
            ROOT / "scripts/README.md",
            *sorted((ROOT / "docs").glob("*.md")),
        ]
        broken = []
        for document in documents:
            markdown = FENCED_CODE.sub("", document.read_text(encoding="utf-8"))
            for pattern in (INLINE_LINK, REFERENCE_LINK):
                for angle_target, bare_target in pattern.findall(markdown):
                    target = urlsplit(angle_target or bare_target)
                    if (
                        target.scheme
                        or target.netloc
                        or not target.path
                        or target.path.startswith("/")
                    ):
                        continue
                    if not (document.parent / unquote(target.path)).exists():
                        broken.append(f"{document.relative_to(ROOT)}: {target.path}")
        self.assertEqual(broken, [])

    def test_gitignore_covers_local_artifacts(self):
        patterns = {line.strip() for line in (ROOT / ".gitignore").read_text().splitlines()}
        required = {"build*/", "runs/", ".venv/", "__pycache__/"}
        self.assertEqual(required - patterns, set())
        self.assertTrue({"*.pyc", "*.py[cod]"} & patterns, ".gitignore must cover *.pyc")

    def test_formatting_and_agent_config_files_exist(self):
        missing = [name for name in REQUIRED_FILES if not (ROOT / name).is_file()]
        self.assertEqual(missing, [])
