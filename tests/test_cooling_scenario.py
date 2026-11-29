"""Tests of the scenario runs of the cooling column: set-up, viscosity measures, summary and figures."""

from __future__ import annotations

import json

import numpy as np
import pytest

from cooling.analytic import contact_temperature
from cooling.column import Adiabatic
from cooling.figures import _spread, profile_figure
from cooling.properties import GRANITE, MOLASSES
from cooling.scenario import (
    THICKNESSES,
    Case,
    all_cases,
    budget_error,
    build_column,
    doubling_hours,
    dump_summary,
    flow_weighted,
    run_case,
    sensitivity_cases,
    summarise,
    viscosity_ratio,
)
from cooling.surface import SurfaceBalance
from cooling.weather import DAYS


@pytest.fixture(scope="module")
def winter_5cm():
    return run_case(Case("winter", 0.05))


def test_case_rejects_unknown_inputs() -> None:
    with pytest.raises(ValueError, match="day"):
        Case("spring", 0.1)
    with pytest.raises(ValueError, match="path"):
        Case("winter", 0.1, path="air")


def test_columns_of_the_three_paths() -> None:
    both = build_column(Case("winter", 0.1))
    assert [layer.material.name for layer in both.layers] == ["concrete", "granite", "molasses"]
    assert sum(layer.thickness for layer in both.layers[:-1]) == pytest.approx(2.0)
    assert isinstance(both.surface, SurfaceBalance)
    assert isinstance(both.bottom, Adiabatic)
    assert both.layers[0].initial_temperature == DAYS["winter"].ground_initial
    assert both.layers[-1].initial_temperature == DAYS["winter"].molasses_initial

    surface = build_column(Case("winter", 0.1, path="surface"))
    assert [layer.material.name for layer in surface.layers] == ["molasses"]
    assert isinstance(build_column(Case("winter", 0.1, path="ground")).surface, Adiabatic)

    warm = build_column(Case("summer", 0.1, ground_initial=299.15, ground="granite"))
    assert [(layer.material.name, layer.initial_temperature) for layer in warm.layers[:-1]] == [("granite", 299.15)]


def test_viscosity_ratio() -> None:
    assert viscosity_ratio(np.array([284.35]), 284.35)[0] == pytest.approx(1.0)
    # B was fitted to a factor of 3 between 10 and 0 degC
    assert viscosity_ratio(np.array([273.15]), 283.15)[0] == pytest.approx(3.0, rel=1e-3)


def test_flow_weighted_viscosity() -> None:
    h, n = 0.1, 1000
    widths = np.full(n, h / n)
    height = (np.arange(n) + 0.5) * h / n
    assert flow_weighted(np.full((1, n), 3.0), height, widths, h)[0] == pytest.approx(3.0)
    # (H - z)^2 puts 7/8 of the weight on the bottom half
    stiff_bottom = np.where(height < h / 2, 2.0, 1.0)[None, :]
    assert flow_weighted(stiff_bottom, height, widths, h)[0] == pytest.approx(1.0 / (7 / 16 + 1 / 8), rel=1e-4)
    stiff_top = np.where(height < h / 2, 1.0, 2.0)[None, :]
    assert flow_weighted(stiff_top, height, widths, h)[0] == pytest.approx(1.0 / (7 / 8 + 1 / 16), rel=1e-4)


def test_doubling_hours() -> None:
    hours = np.array([0.0, 1.0, 2.0, 3.0])
    assert doubling_hours(hours, np.array([1.0, 1.5, 2.5, 3.0])) == pytest.approx(1.5)
    assert doubling_hours(hours, np.array([2.2, 2.0, 2.5, 3.0])) == 0.0
    assert doubling_hours(hours, np.array([1.0, 1.9, 1.5, 1.2])) is None


def test_run_starts_from_rest_and_closes_its_budget(winter_5cm) -> None:
    r = winter_5cm
    day = DAYS["winter"]
    assert r.budget_error < 1e-9
    assert r.hours[0] == 0.0
    assert r.hours[-1] == pytest.approx(12.0)
    assert r.ratio_flow[0] == pytest.approx(1.0)
    assert r.ratio_surface[0] == pytest.approx(1.0)
    # On contact the molasses at the ground takes the temperature of two semi-infinite bodies ...
    expected = contact_temperature(day.molasses_initial, MOLASSES.effusivity, day.ground_initial, GRANITE.effusivity)
    assert r.contact[0] == pytest.approx(expected)
    # ... and keeps it while both still look semi-infinite (10 min)
    assert r.contact[1] == pytest.approx(expected, abs=0.1)
    assert r.profile_ratio.shape == (4, r.profile_depth.size)
    assert set(r.surface_terms) == {"convection", "longwave", "shortwave"}


def test_column_of_a_case_records_its_boundaries_at_zero_plus() -> None:
    case = Case("winter", 0.05)
    column = build_column(case)
    result = column.run(600.0, 30.0)
    day = DAYS["winter"]
    expected = contact_temperature(day.molasses_initial, MOLASSES.effusivity, day.ground_initial, GRANITE.effusivity)
    assert result.interface_temperature[0, -1] == pytest.approx(expected, rel=1e-12)  # 4.11 degC
    assert result.surface_temperature[0] == day.molasses_initial
    # The surface already loses (here: gains) heat at t = 0+, at the temperature of the molasses
    terms = column.surface.terms(0.0, day.molasses_initial)
    assert result.surface_flux[0] == pytest.approx(terms.net_loss, rel=1e-12)
    assert result.surface_flux[0] < -200.0  # the sun of 12:40; measured -239.5 W/m2
    assert result.surface_flux[1] == pytest.approx(column.surface.terms(600.0, result.surface_temperature[1]).net_loss)


def test_budget_error_is_scaled_by_the_largest_change_of_the_molasses() -> None:
    # The molasses gains 5e5 J/m2 in the afternoon and loses nearly all of it at night
    molasses = np.array([0.0, 5e5, 1e3])
    gap = np.array([0.0, 1e-4, 2e-4])
    assert budget_error(gap, np.zeros(3), molasses) == pytest.approx(2e-4 / 5e5)
    # Heat exchanged with the ground alone: nothing crosses the faces, and the budget closes
    assert budget_error(np.zeros(3), np.zeros(3), molasses) == 0.0
    assert budget_error(np.zeros(3), np.zeros(3), np.zeros(3)) == 0.0
    assert budget_error(gap, np.zeros(3), np.zeros(3)) == float("inf")


def test_budget_error_stays_small_where_the_net_change_vanishes() -> None:
    # In July, the afternoon gain and the night loss of an 11.4 cm layer with an
    # insulated bottom nearly cancel (mean +0.0008 K after 12 h); scaled by the
    # net change, the error was 3.3e-8, 800 times that of 10 cm
    r = run_case(Case("summer", 0.114, path="surface", label="surface only"))
    assert abs(r.mean_temperature[-1] - r.mean_temperature[0]) < 0.01
    assert r.budget_error < 1e-9


def test_paths() -> None:
    ground = run_case(Case("summer", 0.02, path="ground"))
    assert ground.budget_error < 1e-9
    assert not ground.surface_terms
    # The flow weighting looks at the bottom, which a 1 m layer keeps at its start for 12 h
    surface = run_case(Case("winter", 1.0, path="surface"))
    assert surface.ratio_flow[-1] == pytest.approx(1.0, abs=0.01)
    assert surface.ratio_surface[-1] > 2.0


def test_sensitivity_cases() -> None:
    cases = sensitivity_cases("winter", 0.1)
    assert cases[0] == Case("winter", 0.1)
    labels = [c.label for c in cases]
    assert len(set(labels)) == len(labels) == 18
    assert all(c.path == "both" and c.day == "winter" and c.thickness == 0.1 for c in cases)
    assert Case("winter", 0.1, ground_initial=272.65, label="ground cold") in cases
    assert len(all_cases()) == len(DAYS) * len(THICKNESSES) * (18 + 2)


def test_summary_lists_one_run_per_line_with_its_changes(winter_5cm) -> None:
    other = run_case(Case("winter", 0.05, wind=4.0, label="wind 4 m/s"))
    text = dump_summary(summarise([winter_5cm, other], "abc1234"))
    loaded = json.loads(text)
    assert loaded["revision"] == "abc1234"
    assert loaded["start_viscosity_Pa_s"]["winter"]["central"] == pytest.approx(48.46, abs=0.01)
    assert [run["case"] for run in loaded["runs"]] == [
        {"day": "winter", "thickness": 0.05, "path": "both", "label": "base"},
        {"day": "winter", "thickness": 0.05, "path": "both", "wind": 4.0, "label": "wind 4 m/s"},
    ]
    assert "series" in loaded["runs"][0]
    assert "series" not in loaded["runs"][1]
    assert loaded["runs"][0]["doubling_hours"]["contact"] == 0.0
    # Both ends of the Andrade fit are flagged: the winter start (11.2 degC) is above it already
    assert loaded["andrade_fit_range_C"] == [0.0, 10.0]
    assert loaded["runs"][0]["below_fit_range"] and loaded["runs"][0]["above_fit_range"]
    assert text.count('\n  {"case"') == 2


def test_spread_keeps_order_gap_and_bounds() -> None:
    values = np.random.default_rng(1).uniform(0.0, 1.0, 6)
    pos = _spread(values, 0.1, 0.0, 1.0)
    np.testing.assert_array_equal(np.argsort(pos), np.argsort(values))
    assert np.min(np.diff(np.sort(pos))) >= 0.1 - 1e-12
    assert -1e-12 <= pos.min() and pos.max() <= 1.0 + 1e-12
    far = np.array([0.1, 0.5, 0.9])
    np.testing.assert_allclose(_spread(far, 0.1, 0.0, 1.0), far)


def test_figures_are_byte_reproducible(tmp_path) -> None:
    results = [run_case(Case(day, 0.2)) for day in DAYS]
    first = profile_figure(results, tmp_path / "a.svg", "abc1234").read_bytes()
    second = profile_figure(results, tmp_path / "b.svg", "abc1234").read_bytes()
    assert first == second
    assert b"<dc:date>" not in first
    assert b"abc1234" in first  # the revision of the footer


def test_labels_and_legend_of_the_surface_terms_do_not_overlap(tmp_path, monkeypatch) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    from cooling import figures

    drawn = []
    save = figures._save

    def keep(fig, out, revision, title):
        drawn.append(fig)
        return save(fig, out, revision, title)

    monkeypatch.setattr(figures, "_save", keep)
    figures.terms_figure([run_case(Case(day, figures.TERMS_THICKNESS)) for day in DAYS], tmp_path / "t.svg", "")
    fig = drawn[0]
    renderer = FigureCanvasAgg(fig).get_renderer()
    boxes = []
    for ax in fig.axes:
        labels = [(t.get_text(), t.get_window_extent(renderer)) for t in ax.texts if t.get_text() != "sunset"]
        bottom = ax.get_window_extent(renderer).y0
        assert all(box.y0 > bottom for _, box in labels), "a label reaches below the axis"
        boxes += labels
        if ax.get_legend() is not None:
            boxes.append(("legend", ax.get_legend().get_window_extent(renderer)))
    assert len(boxes) == 9  # three end labels and the sun on each day, one legend
    for i, (a, box_a) in enumerate(boxes):
        for b, box_b in boxes[i + 1:]:
            assert not box_a.overlaps(box_b), f"{a!r} overlaps {b!r}"
