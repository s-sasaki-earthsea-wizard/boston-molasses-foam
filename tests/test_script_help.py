"""Tests of --help of the scripts: each prints its whole header comment.

The header is the comment between the two rules ("# ---...") at the top of
a script. A fixed line range in usage() cut it off when the header grew.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = sorted(p.name for p in (ROOT / "scripts").glob("*.sh") if "usage()" in p.read_text())
RULE = re.compile(r"^# -{10,}$")


def _header(path: Path) -> list[str]:
    """Lines between the first two rules, without "#" and one space."""
    lines = path.read_text().splitlines()
    first, second = [i for i, line in enumerate(lines) if RULE.match(line)][:2]
    return [re.sub(r"^# ?", "", line) for line in lines[first + 1:second]]


def test_scripts_with_usage_are_found() -> None:
    assert {"clean.sh", "prepare_anim_case.sh", "prepare_rest_case.sh", "prepare_tank_case.sh",
            "set_step.sh"} <= set(SCRIPTS)


@pytest.mark.parametrize("script", SCRIPTS)
def test_help_prints_the_whole_header(script: str) -> None:
    path = ROOT / "scripts" / script
    result = subprocess.run(["bash", str(path), "--help"], check=False, capture_output=True, text=True)
    assert result.returncode == 0
    header = _header(path)
    assert len(header) > 1
    assert result.stdout.splitlines() == header
