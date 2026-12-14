"""Tests of scripts/prepare_tank_case.sh: the inputs of the real tank (no OpenFOAM)."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from post.foamio import read_entry, strip_comments

ROOT = Path(__file__).resolve().parents[1]
RADIUS = 90 * 0.3048 / 2  # 90 ft in diameter
DEPTH = (48 * 12 + 10) * 0.0254  # 48 ft 10 in
FIELDS = ("U", "p_rgh", "alpha.water", "T")


def _prepare(case: Path, *args: str, root: Path = ROOT, **env: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(root / "scripts/prepare_tank_case.sh"), str(case), *args],
                          check=False, capture_output=True, text=True, env={**os.environ, **env})


def _snapshot(directory: Path) -> dict[str, tuple[bytes, int]]:
    """Content and modification time of every file below ``directory``."""
    return {str(p.relative_to(directory)): (p.read_bytes(), p.stat().st_mtime_ns)
            for p in sorted(directory.rglob("*")) if p.is_file()}


@pytest.fixture
def repo_copy(tmp_path: Path) -> Path:
    """The scripts and the templates they read, for tests that aim at the templates."""
    repo = tmp_path / "repo"
    shutil.copytree(ROOT / "scripts", repo / "scripts")
    shutil.copytree(ROOT / "tank", repo / "tank")
    for sub in ("0.orig", "system"):
        shutil.copytree(ROOT / "case" / sub, repo / "case" / sub)
    (repo / "case/constant").mkdir()
    for name in ("g", "transportProperties"):
        shutil.copy2(ROOT / "case/constant" / name, repo / "case/constant" / name)
    return repo


def _faces(case: Path) -> np.ndarray:
    """Face heights from cellsY and gradingY, as blockMesh builds them."""
    text = (case / "system/blockMeshDict").read_text()
    sections = [tuple(float(v) for v in s.split())
                for s in re.findall(r"\(([^()]+)\)", read_entry(text, "gradingY"))]
    assert sum(int(n) for _, n, _ in sections) == int(read_entry(text, "cellsY"))
    faces = [0.0]
    for length, n, ratio in sections:
        widths = (ratio ** (1.0 / (n - 1))) ** np.arange(int(n)) if n > 1 else np.ones(1)
        faces += list(faces[-1] + np.cumsum(length * widths / widths.sum()))
    return np.array(faces)


def _patches(text: str) -> dict[str, str]:
    """Boundary conditions by patch, white space normalised."""
    body = strip_comments(text)
    body = body[body.index("boundaryField"):]
    return {name: " ".join(bc.split()) for name, bc in re.findall(r"(\w+)\s*\{([^{}]*)\}", body)}


@pytest.mark.parametrize("geometry", ["wedge", "slice"])
def test_tank_lies_on_cell_faces(tmp_path: Path, geometry: str) -> None:
    case = tmp_path / "tank"
    result = _prepare(case, geometry)
    assert result.returncode == 0, result.stderr
    bmd = (case / "system/blockMeshDict").read_text()
    dx = float(read_entry(bmd, "lengthX")) / int(read_entry(bmd, "cellsX"))
    assert dx == pytest.approx(0.508)
    assert RADIUS / dx == pytest.approx(round(RADIUS / dx), abs=1e-6)
    faces = _faces(case)
    assert faces[-1] == pytest.approx(20.0)
    assert np.abs(faces - DEPTH).min() < 1e-4
    sfd = (case / "system/setFieldsDict").read_text()
    assert float(read_entry(sfd, "tankRadius")) == pytest.approx(RADIUS)
    assert float(read_entry(sfd, "tankDepth")) == pytest.approx(DEPTH, abs=1e-4)
    assert (case / "GEOMETRY").read_text() == geometry + "\n"


@pytest.mark.parametrize("dy1", ["1e-3", "2e-3", "1e-2", "0.05"])
def test_first_cell(tmp_path: Path, dy1: str) -> None:
    case = tmp_path / "tank"
    assert _prepare(case, "wedge", TANK_DY1=dy1).returncode == 0
    widths = np.diff(_faces(case))
    assert widths[0] == pytest.approx(float(dy1), rel=0.02)
    # No jump between neighbours beyond the growth of the graded cells
    assert max(np.maximum(widths[1:] / widths[:-1], widths[:-1] / widths[1:])) < 1.25


def test_default_first_cell(tmp_path: Path) -> None:
    # 0.05 m, the cells of Step 5 up to y = 2.5 m, with no graded section (#6)
    case = tmp_path / "tank"
    assert _prepare(case, "wedge").returncode == 0
    widths = np.diff(_faces(case))
    assert widths[:50] == pytest.approx(np.full(50, 0.05))
    assert int(read_entry((case / "system/blockMeshDict").read_text(), "cellsY")) == 123


def test_domains(tmp_path: Path) -> None:
    for geometry, length in (("wedge", 200.0), ("slice", 400.0)):
        assert _prepare(tmp_path / geometry, geometry).returncode == 0
        text = (tmp_path / geometry / "system/blockMeshDict").read_text()
        assert float(read_entry(text, "lengthX")) == pytest.approx(length, rel=1e-3)


def test_refinement_along_x_keeps_the_length(tmp_path: Path) -> None:
    for name, env in (("one", {}), ("two", {"TANK_REFINE_X": "2"})):
        assert _prepare(tmp_path / name, "wedge", **env).returncode == 0
    one, two = ((tmp_path / n / "system/blockMeshDict").read_text() for n in ("one", "two"))
    assert read_entry(one, "lengthX") == read_entry(two, "lengthX")
    assert int(read_entry(two, "cellsX")) == 2 * int(read_entry(one, "cellsX"))


def test_step5_molasses_and_numerics(tmp_path: Path) -> None:
    case = tmp_path / "tank"
    assert _prepare(case, "wedge", "high").returncode == 0
    tp = (case / "constant/transportProperties").read_text()
    assert read_entry(tp, "activeStep") == "5"
    assert read_entry(tp, "viscosityVariant") == "high"
    cd = (case / "system/controlDict").read_text()
    assert read_entry(cd, "endTime") == "600" and read_entry(cd, "writeInterval") == "0.5"
    assert (case / "system/fvSchemes").read_text() == (ROOT / "case/system/fvSchemes").read_text()
    assert (case / "system/fvSolution").read_text().count("minIter") == 1
    assert _patches((case / "0.orig/T").read_text())["bottom"].startswith("type zeroGradient;")


def test_ground_reaches_the_wedge(tmp_path: Path) -> None:
    assert _prepare(tmp_path / "tank", "wedge", GROUND="granite").returncode == 0
    bottom = _patches((tmp_path / "tank/0.orig/T").read_text())["bottom"]
    assert bottom == "type fixedValue; value uniform 276.8907;"


@pytest.mark.parametrize("name", FIELDS)
def test_wedge_has_the_boundary_conditions_of_the_slice(name: str) -> None:
    """Except for the wall of the slice and its two planes."""
    case = _patches((ROOT / "case/0.orig" / name).read_text())
    wedge = _patches((ROOT / "tank/wedge/0.orig" / name).read_text())
    for patch in ("right", "top"):
        assert wedge.pop(patch) == case[patch]
    # The entries of T that set_step.sh changes may differ
    if name == "T":
        wedge.pop("bottom")
    else:
        assert wedge.pop("bottom") == case["bottom"]
    assert wedge == {"axis": "type empty;", "front": "type wedge;", "back": "type wedge;"}


def test_changing_the_geometry_replaces_the_inputs(tmp_path: Path) -> None:
    case = tmp_path / "tank"
    assert _prepare(case, "wedge").returncode == 0
    assert _prepare(case, "slice").returncode == 0
    assert "left" in _patches((case / "0.orig/U").read_text())
    assert "wedge" not in strip_comments((case / "system/blockMeshDict").read_text())


# Settings checked by set_step.sh, after the inputs are built
LATE_CHECKS = [
    (("slice", "bogus"), {}, "viscosity variant must be low, central or high"),
    (("slice",), {"GROUND": "concrete"}, "GROUND must be none or granite"),
    (("slice",), {"GROUND_T": "-5"}, "GROUND_T must be a positive number"),
]


@pytest.mark.parametrize(("args", "env", "message"), [
    (("cone",), {}, "GEOMETRY must be wedge or slice"),
    (("wedge",), {"TANK_DY1": "0"}, "TANK_DY1 must be a positive number"),
    (("wedge",), {"TANK_DY1": "0.06"}, "TANK_DY1 must not exceed 0.05 m"),
    (("wedge",), {"TANK_REFINE_X": "1.5"}, "TANK_REFINE_X must be a whole number"),
    (("wedge",), {"END_TIME": "abc"}, "END_TIME must be a positive number"),
    *LATE_CHECKS,
])
def test_invalid_settings_write_nothing(tmp_path: Path, args: tuple[str, ...], env: dict[str, str],
                                        message: str) -> None:
    result = _prepare(tmp_path / "tank", *args, **env)
    assert result.returncode != 0
    assert message in result.stderr
    assert not (tmp_path / "tank").exists()


@pytest.mark.parametrize(("args", "env", "message"), LATE_CHECKS)
def test_invalid_settings_leave_a_case_as_it_was(tmp_path: Path, args: tuple[str, ...], env: dict[str, str],
                                                 message: str) -> None:
    """A bad setting must not mix the inputs of two runs in a case that holds results."""
    case = tmp_path / "tank"
    assert _prepare(case, "wedge", "high").returncode == 0
    before = _snapshot(case)
    result = _prepare(case, *args, **env)
    assert result.returncode != 0
    assert message in result.stderr
    assert _snapshot(case) == before


@pytest.mark.parametrize("geometry", ["wedge", "slice"])
@pytest.mark.parametrize("via_link", [False, True])
@pytest.mark.parametrize("template", ["case", "tank", "tank/wedge"])
def test_templates_are_refused(repo_copy: Path, template: str, via_link: bool, geometry: str) -> None:
    before = _snapshot(repo_copy)
    dst = repo_copy / template
    if via_link:
        link = repo_copy.parent / "link"
        link.symlink_to(dst, target_is_directory=True)
        dst = link
    result = _prepare(dst, geometry, root=repo_copy)
    assert result.returncode != 0
    assert f"is the template {template}/" in result.stderr
    assert _snapshot(repo_copy) == before


def test_a_link_to_a_case_directory_is_followed(tmp_path: Path) -> None:
    """As for the runs kept on the NAS: the link stays, the inputs go to its target."""
    target = tmp_path / "nas/case-tank"
    target.mkdir(parents=True)
    link = tmp_path / "case-tank"
    link.symlink_to(target, target_is_directory=True)
    assert _prepare(link, "wedge").returncode == 0
    assert link.is_symlink()
    assert (target / "GEOMETRY").read_text() == "wedge\n"
    assert (target / "0.orig/U").is_file()
