"""Tests of the bottom of T set by scripts/set_step.sh (GROUND, GROUND_T, SET_DOMAIN).

They run the script on a copy of the inputs of case/ (no OpenFOAM).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from cooling.analytic import contact_temperature
from cooling.properties import GRANITE, MOLASSES, MOLASSES_T0

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ("0.orig/T", "constant/transportProperties", "system/setFieldsDict", "system/blockMeshDict",
          "system/controlDict")


def _copy_inputs(dst: Path) -> None:
    for name in ("0.orig", "system", "constant"):
        shutil.copytree(ROOT / "case" / name, dst / name, ignore=shutil.ignore_patterns("polyMesh"))


def _run(case: Path, step: int, **env: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(ROOT / "scripts/set_step.sh"), str(step), str(case)],
                          check=False, capture_output=True, text=True, env={**os.environ, **env})


def _bottom(case: Path) -> tuple[str, str]:
    text = (case / "0.orig/T").read_text()
    block = re.search(r"\n    bottom\n    \{\n(.*?)\n    \}", text, flags=re.DOTALL)
    assert block, "no bottom entry in 0.orig/T"
    kind = re.search(r"type\s+(\S+);", block.group(1))
    value = re.search(r"value\s+uniform\s+(\S+);", block.group(1))
    return kind.group(1), value.group(1)


def _snapshot(case: Path) -> dict[str, str]:
    return {name: (case / name).read_text() for name in INPUTS}


def test_template_is_step1_without_ground(tmp_path: Path) -> None:
    """case/ as committed is what set_step.sh 1 writes with the default GROUND."""
    _copy_inputs(tmp_path)
    before = _snapshot(tmp_path)
    assert _run(tmp_path, 1).returncode == 0
    assert _snapshot(tmp_path) == before
    assert _bottom(tmp_path)[0] == "zeroGradient"


def test_default_ground_keeps_the_bottom_adiabatic(tmp_path: Path) -> None:
    _copy_inputs(tmp_path)
    assert _run(tmp_path, 5).returncode == 0
    assert _bottom(tmp_path) == ("zeroGradient", "283.15")


@pytest.mark.parametrize("ground_t", [None, 272.65])
def test_granite_fixes_the_contact_temperature(tmp_path: Path, ground_t: float | None) -> None:
    _copy_inputs(tmp_path)
    env = {"GROUND": "granite"} if ground_t is None else {"GROUND": "granite", "GROUND_T": str(ground_t)}
    assert _run(tmp_path, 5, **env).returncode == 0
    kind, value = _bottom(tmp_path)
    expected = contact_temperature(MOLASSES_T0, MOLASSES.effusivity, ground_t or 274.15, GRANITE.effusivity)
    assert kind == "fixedValue"
    assert float(value) == pytest.approx(expected, abs=1e-4)


def test_ground_can_be_switched_back(tmp_path: Path) -> None:
    _copy_inputs(tmp_path)
    assert _run(tmp_path, 5, GROUND="granite").returncode == 0
    assert _run(tmp_path, 5).returncode == 0
    assert _bottom(tmp_path) == ("zeroGradient", "283.15")


@pytest.mark.parametrize("env", [{"GROUND": "rock"}, {"GROUND": "granite", "GROUND_T": "-3"},
                                 {"SET_DOMAIN": "maybe"}, {"MESH_REFINE": "0.3"}, {"END_TIME": "abc"}])
def test_invalid_settings_change_nothing(tmp_path: Path, env: dict[str, str]) -> None:
    _copy_inputs(tmp_path)
    before = _snapshot(tmp_path)
    result = _run(tmp_path, 5, **env)
    assert result.returncode != 0
    assert "Error" in result.stderr
    assert _snapshot(tmp_path) == before


def test_without_domain_leaves_mesh_and_run_time(tmp_path: Path) -> None:
    _copy_inputs(tmp_path)
    before = _snapshot(tmp_path)
    assert _run(tmp_path, 5, SET_DOMAIN="no", GROUND="granite", END_TIME="7").returncode == 0
    after = _snapshot(tmp_path)
    for name in ("system/blockMeshDict", "system/controlDict"):
        assert after[name] == before[name]
    assert after["constant/transportProperties"] != before["constant/transportProperties"]
    assert _bottom(tmp_path)[0] == "fixedValue"


def test_without_domain_ignores_the_domain_settings_and_files(tmp_path: Path) -> None:
    """SET_DOMAIN=no neither checks MESH_REFINE, END_TIME, WRITE_INTERVAL nor needs blockMeshDict, controlDict."""
    _copy_inputs(tmp_path)
    for name in ("system/blockMeshDict", "system/controlDict"):
        (tmp_path / name).unlink()
    result = _run(tmp_path, 5, SET_DOMAIN="no", GROUND="granite", MESH_REFINE="0.3", END_TIME="abc",
                  WRITE_INTERVAL="-1")
    assert result.returncode == 0, result.stderr
    assert _bottom(tmp_path)[0] == "fixedValue"
    assert not (tmp_path / "system/blockMeshDict").exists() and not (tmp_path / "system/controlDict").exists()


def test_old_case_without_bottom_value_fails_cleanly(tmp_path: Path) -> None:
    """A case copied before the bottom had a value entry is refused, not half switched."""
    _copy_inputs(tmp_path)
    path = tmp_path / "0.orig/T"
    path.write_text(re.sub(r"\n        value           uniform 293.15;[^\n]*", "", path.read_text()))
    before = _snapshot(tmp_path)
    result = _run(tmp_path, 5, GROUND="granite")
    assert result.returncode != 0
    assert "boundaryField/bottom/value" in result.stderr
    assert _snapshot(tmp_path) == before
