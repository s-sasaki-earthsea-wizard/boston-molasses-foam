"""Tests of scripts/prepare_rest_case.sh: the inputs of the rest layer (no OpenFOAM)."""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from cooling.analytic import contact_temperature
from cooling.properties import GRANITE, MOLASSES, MOLASSES_T0
from post.foamio import read_entry

ROOT = Path(__file__).resolve().parents[1]


def _prepare(case: Path, variant: str = "central", **env: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(ROOT / "scripts/prepare_rest_case.sh"), str(case), variant],
                          check=False, capture_output=True, text=True, env={**os.environ, **env})


def _faces(case: Path) -> list[float]:
    """Face heights from cellsY and gradingY, as blockMesh builds them."""
    text = (case / "system/blockMeshDict").read_text()
    cells = int(read_entry(text, "cellsY"))
    grading = read_entry(text, "gradingY")
    if grading == "1":
        return [i / cells for i in range(cells + 1)]
    sections = [tuple(float(v) for v in s.split()) for s in re.findall(r"\(([^()]+)\)", grading)]
    total = sum(length for length, _, _ in sections)
    faces, y = [0.0], 0.0
    for length, n, ratio in sections:
        n = int(n)
        r = ratio ** (1.0 / (n - 1)) if n > 1 else 1.0
        first = length / total * ((r - 1.0) / (r**n - 1.0) if r != 1.0 else 1.0 / n)
        for i in range(n):
            y += first * r**i
            faces.append(y)
    assert sum(int(n) for _, n, _ in sections) == cells
    return faces


@pytest.mark.parametrize("dy1", ["5e-4", "1e-3", "2e-3"])
def test_graded_cells_start_at_the_first_cell(tmp_path: Path, dy1: str) -> None:
    result = _prepare(tmp_path / "rest", REST_DY1=dy1)
    assert result.returncode == 0, result.stderr
    faces = _faces(tmp_path / "rest")
    widths = np.diff(faces)
    assert widths[0] == pytest.approx(float(dy1), rel=1e-9)
    assert widths[1] / widths[0] == pytest.approx(1.2, rel=1e-9)
    assert max(widths) == pytest.approx(0.05, rel=0.05)
    assert faces[-1] == pytest.approx(1.0, rel=1e-12)


def test_coarse_first_cell_gives_uniform_cells(tmp_path: Path) -> None:
    assert _prepare(tmp_path / "rest", REST_DY1="0.05").returncode == 0
    text = (tmp_path / "rest/system/blockMeshDict").read_text()
    assert read_entry(text, "cellsY") == "20"
    assert read_entry(text, "gradingY") == "1"


def test_layer_surface_lies_on_a_face(tmp_path: Path) -> None:
    assert _prepare(tmp_path / "rest", REST_DY1="1e-3", REST_DEPTH="0.6").returncode == 0
    depth = float(read_entry((tmp_path / "rest/system/setFieldsDict").read_text(), "layerDepth"))
    faces = _faces(tmp_path / "rest")
    assert min(abs(f - depth) for f in faces) < 1e-9
    assert depth == pytest.approx(0.6, abs=0.05)


def test_shallowest_layer_is_one_uniform_cell_above_the_graded_ones(tmp_path: Path) -> None:
    assert _prepare(tmp_path / "rest", REST_DY1="1e-3", REST_DEPTH="0.296").returncode == 0
    depth = float(read_entry((tmp_path / "rest/system/setFieldsDict").read_text(), "layerDepth"))
    widths = np.diff(_faces(tmp_path / "rest"))
    graded = int(np.argmax(np.isclose(widths, widths[-1], rtol=1e-9)))  # index of the first uniform cell
    assert graded == 22
    # The top of the first uniform cell, not the end of the graded cells (0.271 m)
    assert depth == pytest.approx(widths[: graded + 1].sum(), rel=1e-9)


def test_domain_settings_of_the_steps_are_ignored(tmp_path: Path) -> None:
    """MESH_REFINE and the like of make run-stepN in the environment do not reach the rest layer."""
    result = _prepare(tmp_path / "rest", MESH_REFINE="0.3")
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize(("env", "record", "ground_t"), [
    ({}, "granite 274.15", 274.15),
    ({"GROUND_T": "272.65"}, "granite 272.65", 272.65),
    ({"GROUND_T": ""}, "granite 274.15", 274.15),  # make passes an empty GROUND_T by default
])
def test_ground_is_recorded(tmp_path: Path, env: dict[str, str], record: str, ground_t: float) -> None:
    case = tmp_path / "rest"
    assert _prepare(case, **env).returncode == 0
    assert (case / "GROUND").read_text() == record + "\n"
    bottom = re.search(r"bottom\s*\{([^}]*)\}", (case / "0.orig/T").read_text()).group(1)
    value = float(re.search(r"value\s+uniform\s+(\S+);", bottom).group(1))
    assert value == pytest.approx(contact_temperature(MOLASSES_T0, MOLASSES.effusivity, ground_t,
                                                      GRANITE.effusivity), abs=1e-4)


def test_adiabatic_ground_is_recorded_as_none(tmp_path: Path) -> None:
    assert _prepare(tmp_path / "rest", GROUND="none").returncode == 0
    assert (tmp_path / "rest/GROUND").read_text() == "none\n"


def test_molasses_on_granite_with_one_final_pressure_iteration(tmp_path: Path) -> None:
    case = tmp_path / "rest"
    assert _prepare(case, "high").returncode == 0
    tp = (case / "constant/transportProperties").read_text()
    assert read_entry(tp, "activeStep") == "5"
    assert read_entry(tp, "viscosityVariant") == "high"
    t = (case / "0.orig/T").read_text()
    bottom = re.search(r"bottom\s*\{([^}]*)\}", t).group(1)
    assert "fixedValue" in bottom
    value = float(re.search(r"value\s+uniform\s+(\S+);", bottom).group(1))
    assert value == pytest.approx(contact_temperature(MOLASSES_T0, MOLASSES.effusivity, 274.15,
                                                      GRANITE.effusivity), abs=1e-4)
    final = re.search(r"p_rghFinal\s*\{([^}]*)\}", (case / "system/fvSolution").read_text()).group(1)
    assert re.search(r"minIter\s+1;", final)
    # The numerics are those of case/ otherwise
    assert (case / "system/fvSchemes").read_text() == (ROOT / "case/system/fvSchemes").read_text()
    cd = (case / "system/controlDict").read_text()
    assert read_entry(cd, "endTime") == "600" and read_entry(cd, "writeInterval") == "10"
    assert read_entry(cd, "maxDeltaT") == read_entry((ROOT / "case/system/controlDict").read_text(), "maxDeltaT")


def test_prepare_twice_keeps_one_iteration_entry(tmp_path: Path) -> None:
    case = tmp_path / "rest"
    assert _prepare(case).returncode == 0
    assert _prepare(case).returncode == 0
    assert (case / "system/fvSolution").read_text().count("minIter") == 1


@pytest.mark.parametrize("env", [{"REST_DY1": "0"}, {"REST_DEPTH": "0.95"}, {"END_TIME": "abc"},
                                 {"GROUND": "rock"}])
def test_invalid_settings_fail(tmp_path: Path, env: dict[str, str]) -> None:
    result = _prepare(tmp_path / "rest", **env)
    assert result.returncode != 0
    assert "Error" in result.stderr


@pytest.mark.parametrize(("env", "message"), [
    ({"REST_DY1": "3"}, "REST_DY1 must not exceed 0.05 m"),  # gave cellsY 0 and layerDepth inf
    ({"REST_DY1": "0.0500001"}, "REST_DY1 must not exceed 0.05 m"),
    ({"REST_DY1": "0.25", "REST_DEPTH": "0.89"}, "REST_DY1 must not exceed 0.05 m"),  # gave no air
    ({"REST_DY1": "1e-3", "REST_DEPTH": "0.1"}, "REST_DEPTH must be at least 0.29533 m"),  # gave 0.32 m
    ({"REST_DY1": "1e-3", "REST_DEPTH": "0.29"}, "REST_DEPTH must be at least 0.29533 m"),
    ({"REST_DY1": "0.05", "REST_DEPTH": "0.01"}, "REST_DEPTH must be at least 0.025 m"),  # gave no liquid
])
def test_mesh_without_liquid_or_air_is_refused(tmp_path: Path, env: dict[str, str], message: str) -> None:
    """Refused before anything is written, instead of a mesh or a depth other than asked for."""
    result = _prepare(tmp_path / "rest", **env)
    assert result.returncode != 0
    assert message in result.stderr
    assert not (tmp_path / "rest").exists()
