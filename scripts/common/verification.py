"""Checks for study inputs and saved evidence, including under python -O."""


def require(condition, message=None):
    """Keep AssertionError for callers that classify failed checks separately."""
    if not condition:
        if message is None:
            raise AssertionError
        raise AssertionError(message)


def require_completed(folder):
    """Check both the native completion marker and the driver's exit status."""
    require((folder / "COMPLETE").exists(), f"Missing completion marker in {folder}")
    require((folder / "EXIT_CODE").read_text() == "0", f"Benchmark failed in {folder}")
