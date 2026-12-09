"""Regression tests for the installed LOGAN package."""

import os
from pathlib import Path

from logan import src


def test_installed_pipeline_scripts_are_executable() -> None:
    """Keep executable scripts executable after a pip install."""
    source_root = Path(__file__).resolve().parents[1]
    installed_root = Path(src.__file__).resolve().parents[1]
    source_scripts = [source_root / "main.py", *sorted((source_root / "bin").iterdir())]
    executable_scripts = [
        path.relative_to(source_root)
        for path in source_scripts
        if path.is_file() and os.access(path, os.X_OK)
    ]
    assert Path("bin/flowcell_lane.py") in executable_scripts

    not_executable = [
        str(path)
        for path in executable_scripts
        if not os.access(installed_root / path, os.X_OK)
    ]
    assert not not_executable, "Installed scripts are missing or not executable: " + (
        ", ".join(not_executable)
    )
