"""Tests of post/rest_layer.py on synthetic rest-layer cases (no OpenFOAM).

A case holds the inputs of scripts/prepare_rest_case.sh, the mesh points
and cell centres of its column (in a shuffled cell order), and fields
written from a temperature profile given per time.
"""

from __future__ import annotations

import math
import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from cooling.column import Adiabatic, Column, FixedTemperature, Layer
from post.foamio import read_entry
from post.rest_layer import compare, exact_stiff_layer, main, read_case, stiff_layer
from tests.foamcase import _scalars, _vectors
from tests.test_rest_case import _faces

ROOT = Path(__file__).resolve().parents[1]
TIMES = (10.0, 60.0)


def _write_case(path: Path, profile, dy1: str = "2e-3", times: tuple[float, ...] = TIMES) -> Path:
    """Prepare a rest case and write fields: ``profile(case, t)`` gives T on the cells sorted by height."""
    subprocess.run(["bash", str(ROOT / "scripts/prepare_rest_case.sh"), str(path)], check=True,
                   capture_output=True, env={**os.environ, "REST_DY1": dy1})
    faces = np.array(_faces(path))
    points = np.array([(x, y, z) for z in (0.0, 1.0) for y in faces for x in (0.0, 0.5)])
    (path / "constant/polyMesh").mkdir(parents=True, exist_ok=True)
    (path / "constant/polyMesh/points").write_text(_vectors("points", "vectorField", points, False))
    centres_y = 0.5 * (faces[:-1] + faces[1:])
    order = np.random.default_rng(0).permutation(centres_y.size)  # file index -> sorted index
    centres = np.column_stack([np.full(order.size, 0.25), centres_y[order], np.full(order.size, 0.5)])
    (path / "0").mkdir(exist_ok=True)
    (path / "0/C").write_text(_vectors("C", "volVectorField", centres))
    case = read_case(path)
    alpha = (centres_y < case.depth).astype(float)
    for t in times:
        d = path / f"{t:g}"
        d.mkdir()
        (d / "T").write_text(_scalars("T", profile(case, t)[order]))
        (d / "alpha.water").write_text(_scalars("alpha.water", alpha[order]))
        (d / "U").write_text(_vectors("U", "volVectorField", np.zeros((order.size, 3))))
    return path


def _column_profile(case, t):
    """The column on the cells of the case, air cells at the initial air temperature."""
    n = case.liquid_cells
    col = Column([Layer(case.liquid, case.depth, case.initial)], Adiabatic(), FixedTemperature(case.bottom),
                 cell_widths=[case.widths[:n]])
    result = col.run(t, dt=case.max_dt)
    return np.concatenate([result.temperature[-1], np.full(case.widths.size - n, 277.15)])


def test_reads_the_prepared_inputs(tmp_path: Path) -> None:
    case = read_case(_write_case(tmp_path / "rest", _column_profile))
    assert case.widths[0] == pytest.approx(2e-3, rel=1e-9)
    assert case.liquid.conductivity == 0.31 and case.initial == 283.15
    assert case.bottom == pytest.approx(276.8907)
    assert case.mu0 == 55.0 and case.max_dt == 0.05
    assert math.isclose(float(case.widths[: case.liquid_cells].sum()), case.depth, rel_tol=1e-9)
    assert case.revision != "unknown"


def test_the_column_itself_matches_to_round_off(tmp_path: Path) -> None:
    result = compare(read_case(_write_case(tmp_path / "rest", _column_profile)), TIMES)
    for row in result.rows:  # the fields are written with 10 digits: 1e-7 K at 283 K
        assert row.max_dt_column < 1e-7
        assert row.flux == pytest.approx(row.flux_column, rel=1e-6)
        assert row.heat == pytest.approx(row.heat_column, rel=1e-6)
        assert row.max_dt_erfc == pytest.approx(row.max_dt_erfc_column, abs=1e-7)
        assert row.alpha_min == 0.0 and row.alpha_max == 1.0 and row.speed_max == 0.0


def test_uniform_profile_has_no_heat_loss_and_a_wall_layer_only(tmp_path: Path) -> None:
    """Cells still at the initial temperature: no heat lost, stiff layer d1/2 (1 - mu_i / mu_b)."""
    case_dir = _write_case(tmp_path / "rest", lambda case, t: np.full(case.widths.size, case.initial))
    case = read_case(case_dir)
    row = compare(case, TIMES).rows[0]
    assert row.heat == 0.0
    ratio = math.exp(case.b * (1.0 / case.bottom - 1.0 / case.initial))
    assert row.stiff_layer == pytest.approx(0.5 * case.widths[0] * (1.0 - 1.0 / ratio), rel=1e-12)
    assert row.first_cell == case.initial


def test_stiff_layer_converges_to_the_exact_one(tmp_path: Path) -> None:
    case = read_case(_write_case(tmp_path / "rest", _column_profile))
    t = 600.0
    a = case.liquid.diffusivity
    for dy, tol in ((2e-4, 0.01), (5e-5, 0.0025)):
        faces = np.concatenate([[0.0], np.cumsum(np.full(int(0.05 / dy), dy))])
        centres = 0.5 * (faces[:-1] + faces[1:])
        temp = case.bottom + (case.initial - case.bottom) * np.array(
            [math.erf(y / (2 * math.sqrt(a * t))) for y in centres])
        delta = stiff_layer(temp, centres, faces, case.bottom, case)
        assert delta == pytest.approx(exact_stiff_layer(t, case), rel=tol)


def test_missing_times_and_adiabatic_bottoms_are_refused(tmp_path: Path, capsys) -> None:
    case_dir = _write_case(tmp_path / "rest", _column_profile)
    with pytest.raises(FileNotFoundError, match="not written: 120"):
        compare(read_case(case_dir), (10.0, 120.0))
    t_file = case_dir / "0.orig/T"
    t_file.write_text(re.sub(r"type\s+fixedValue;", "type            zeroGradient;", t_file.read_text(), count=1))
    assert main([str(case_dir), "--times", "10"]) == 1
    assert "not a fixedValue" in capsys.readouterr().err


def test_json_output(tmp_path: Path) -> None:
    case_dir = _write_case(tmp_path / "rest", _column_profile)
    out = tmp_path / "out.json"
    assert main([str(case_dir), "--times", "10", "60", "--json", str(out)]) == 0
    text = out.read_text()
    assert '"max_dt_column"' in text and '"stiff_layer_exact"' in text
    assert read_entry((case_dir / "system/controlDict").read_text(), "endTime") == "600"


def test_figure_is_reproducible(tmp_path: Path) -> None:
    """Two cases, written at the times of the figure: the SVG is the same byte for byte."""
    cases = [_write_case(tmp_path / f"rest{dy}", _column_profile, dy1=dy, times=(60.0, 600.0))
             for dy in ("2e-3", "5e-2")]
    first, second = tmp_path / "a.svg", tmp_path / "b.svg"
    assert main([*map(str, cases), "--times", "60", "600", "--plot", str(first)]) == 0
    assert main([*map(str, cases), "--times", "60", "600", "--plot", str(second)]) == 0
    assert first.read_bytes() == second.read_bytes()
    assert "50 mm: one cell" in first.read_text()


def test_figure_needs_its_times(tmp_path: Path, capsys) -> None:
    case = _write_case(tmp_path / "rest", _column_profile)  # 10 and 60 s only
    assert main([str(case), "--times", "60", "--plot", str(tmp_path / "a.svg")]) == 1
    assert "600 s not written" in capsys.readouterr().err
