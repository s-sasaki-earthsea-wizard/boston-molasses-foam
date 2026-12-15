"""Tests of the figure of the viscosity sources (cooling/viscosity_sources.py)."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from cooling import viscosity_sources as vs
from cooling.properties import MOLASSES_MU0, MOLASSES_MU0_THIN


def test_variants_are_the_seven_of_the_runs_thinnest_first() -> None:
    mu = vs.variants()
    assert mu == {**MOLASSES_MU0, **MOLASSES_MU0_THIN}
    assert list(mu.values()) == sorted(mu.values())
    assert set(vs.VARIANT_BASIS) == set(mu)


def test_july_sources_round_to_the_july_variants() -> None:
    """The open markers at 31.4 degC are the sources of jul-bs78 and jul-andrade."""
    july = vs.july_points()
    assert set(july) == {"jul-bs78", "jul-andrade"}
    for name, value in july.items():
        assert round(value, 1) == MOLASSES_MU0_THIN[name]


def test_shah_samples_give_the_range_of_the_wiki() -> None:
    """6.6-17.8 Pa s at 10 1/s near 81 Brix (wiki "Molasses properties", jul-bs78)."""
    mu = vs.shah_viscosities()
    assert (round(mu.min(), 1), round(mu.max(), 1)) == (6.6, 17.8)
    np.testing.assert_allclose(vs.shah_viscosities(1.0), [k for _, k in vs.SHAH_SAMPLES])


def test_shah_samples_are_those_of_table_3_6_in_order() -> None:
    """Samples 20161108pm, 20161109am, 20161109pm and 20161110 (n, K), as on the wiki page."""
    table = ((0.83, 9.82), (0.77, 17.90), (0.80, 12.97), (0.78, 29.56))
    np.testing.assert_allclose(vs.shah_viscosities(), [k * 10.0 ** (n - 1.0) for n, k in table])


def test_sharp_exp2_at_the_run_temperature_is_the_thinnest_variant() -> None:
    assert vs.RUN_C == 10.0
    assert dict(vs.SHARP_RUNS["Exp 2"])[vs.RUN_C] == MOLASSES_MU0_THIN["jan-sharp-exp2"]
    assert vs.SHARP_ESTIMATE[0] == MOLASSES_MU0_THIN["jan-sharp-est"]


def test_figure_is_reproducible_and_names_its_revision(tmp_path: Path) -> None:
    first = vs.figure(tmp_path / "a" / "v.svg", "abc1234")
    second = vs.figure(tmp_path / "b" / "v.svg", "abc1234")
    assert first.read_bytes() == second.read_bytes()
    text = first.read_text()
    assert "Date" not in text.split("</metadata>")[0]
    for label in ("abc1234", "Exp 2", "jan-sharp-exp2", "B&amp;S, DS 78 %", "31.4"):
        assert label in text


def test_main_writes_the_figure(tmp_path: Path, capsys) -> None:
    out = tmp_path / "viscosity-sources.svg"
    assert vs.main(["--out", str(out)]) == 0
    assert out.exists() and "working tree" in out.read_text()
    assert str(out) in capsys.readouterr().out
