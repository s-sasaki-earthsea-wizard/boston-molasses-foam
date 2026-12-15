"""Tests of the molasses viscosity variants of scripts/set_step.sh (VARIANT).

They run the script on a copy of the inputs of case/ (no OpenFOAM). The
values of the four thin variants are checked against their sources where a
formula gives them (the Andrade law of the solver, the Broadfoot & Steindl
correlation of the wiki page "Molasses properties"); the two values read off
the slides of Sharp et al. (2016) are checked as numbers only.
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from cooling.properties import MOLASSES, MOLASSES_B, MOLASSES_MU0, MOLASSES_T0, andrade_viscosity
from cooling.weather import DAYS
from post.foamio import read_entry

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ("0.orig/T", "constant/transportProperties", "system/setFieldsDict", "system/blockMeshDict",
          "system/controlDict")
# [Pa s] at T0; low, central and high are January (Broadfoot & Steindl at 10 degC)
VARIANTS = {"low": 20.0, "central": 55.0, "high": 200.0,
            "jan-sharp-exp2": 3.7, "jan-sharp-est": 6.0, "jul-bs78": 8.0, "jul-andrade": 6.7}
THIN = ("jan-sharp-exp2", "jan-sharp-est", "jul-bs78", "jul-andrade")
AIR_T = 277.15  # [K], the air of the template, 4 degC


def _copy_inputs(dst: Path) -> None:
    for name in ("0.orig", "system", "constant"):
        shutil.copytree(ROOT / "case" / name, dst / name, ignore=shutil.ignore_patterns("polyMesh"))


def _run(case: Path, step: int, variant: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(ROOT / "scripts/set_step.sh"), str(step), str(case), variant],
                          check=False, capture_output=True, text=True, env=os.environ.copy())


def _snapshot(case: Path) -> dict[str, str]:
    return {name: (case / name).read_text() for name in INPUTS}


def _broadfoot_steindl(ds: float, purity: float, temperature_c: float, shear_rate: float) -> float:
    """Broadfoot & Steindl (1980) as printed by Rackemann (2005, eq. 2.10) [Pa s]."""
    ds_star = ds - 0.19 * (temperature_c - 50.0)
    return 0.111 * purity**-1.3 * shear_rate**-0.16 * math.exp(3.7 * ds_star / (113.5 - ds_star))


@pytest.mark.parametrize("step", [4, 5])
@pytest.mark.parametrize(("variant", "mu0"), VARIANTS.items())
def test_variant_changes_only_mu0(tmp_path: Path, step: int, variant: str, mu0: float) -> None:
    """mu0 and nu follow the variant; rho, B and the January temperatures do not."""
    _copy_inputs(tmp_path)
    assert _run(tmp_path, step, variant).returncode == 0
    tp = (tmp_path / "constant/transportProperties").read_text()
    assert read_entry(tp, "viscosityVariant") == variant
    assert float(read_entry(tp, "mu0", "liquidViscosity")) == mu0
    assert float(read_entry(tp, "rho", "water")) == MOLASSES.density
    assert float(read_entry(tp, "nu", "water")) == pytest.approx(mu0 / MOLASSES.density, rel=1e-6)
    assert float(read_entry(tp, "B", "liquidViscosity")) == MOLASSES_B
    assert float(read_entry(tp, "T0", "liquidViscosity")) == MOLASSES_T0
    fields = (tmp_path / "system/setFieldsDict").read_text()
    assert float(read_entry(fields, "liquidT")) == MOLASSES_T0
    # The air of the template stays at 4 degC, in 0.orig/T and in the
    # defaultFieldValues that setFields writes over it
    assert f"internalField   uniform {AIR_T};" in (tmp_path / "0.orig/T").read_text()
    assert f"volScalarFieldValue T {AIR_T}\n" in fields.split("defaultFieldValues", 1)[1].split(");", 1)[0]


def test_january_variants_are_those_of_the_cooling_column() -> None:
    for variant, mu0 in MOLASSES_MU0.items():
        assert VARIANTS[variant] == mu0


def test_jul_andrade_is_central_moved_to_the_july_start() -> None:
    july = DAYS["summer"]
    assert july.day.month == 7
    mu = float(andrade_viscosity(july.molasses_initial, MOLASSES_MU0["central"], MOLASSES_B, MOLASSES_T0))
    assert round(mu, 1) == VARIANTS["jul-andrade"]


def test_jul_bs78_is_the_correlation_at_the_july_start() -> None:
    """78 % dry substance and 40 % purity, as for central at 10 degC, at 10 1/s."""
    july_c = DAYS["summer"].molasses_initial - 273.15
    assert round(_broadfoot_steindl(78.0, 40.0, july_c, 10.0), 1) == VARIANTS["jul-bs78"]
    # The same correlation gives central at 10 degC
    assert round(_broadfoot_steindl(78.0, 40.0, 10.0, 10.0)) == pytest.approx(VARIANTS["central"], abs=1)


def test_thin_variants_lie_below_low() -> None:
    assert all(VARIANTS[v] < VARIANTS["low"] for v in THIN)


@pytest.mark.parametrize("step", [1, 2, 3])
@pytest.mark.parametrize("variant", [v for v in VARIANTS if v != "central"])
def test_water_steps_refuse_the_molasses_variants(tmp_path: Path, step: int, variant: str) -> None:
    _copy_inputs(tmp_path)
    before = _snapshot(tmp_path)
    result = _run(tmp_path, step, variant)
    assert result.returncode != 0
    assert "applies to Steps 4-5 only" in result.stderr
    assert _snapshot(tmp_path) == before


@pytest.mark.parametrize("variant", ["july", "jul", "jan-sharp", "JUL-BS78", "jul-bs78 "])
def test_unknown_variant_changes_nothing(tmp_path: Path, variant: str) -> None:
    _copy_inputs(tmp_path)
    before = _snapshot(tmp_path)
    result = _run(tmp_path, 5, variant)
    assert result.returncode != 0
    assert "viscosity variant must be" in result.stderr
    assert _snapshot(tmp_path) == before
