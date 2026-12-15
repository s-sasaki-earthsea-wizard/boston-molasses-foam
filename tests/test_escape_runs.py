"""Tests of the run side of post.escape (fronts, summary, CLI, figures) on synthetic cases."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from post import escape, metrics
from post.escape import (
    REACTION_RANGE,
    REACTION_TIME,
    SPRINT_T50,
    RunFronts,
    mean_speed,
    min_safe_distance,
    read_fronts,
    runner_distance,
    summarise,
)
from post.frames import load_case
from tests.foamcase import column_alpha, write_case

X_FACES = np.linspace(0.0, 60.0, 121)  # 0.5 m cells
Y_FACES = np.concatenate([np.linspace(0.0, 2.0, 41), [2.5, 3.0, 4.0]])  # 0.05 m cells up to 2 m
X = 0.5 * (X_FACES[:-1] + X_FACES[1:])
COLUMN = 2.0  # [m] initial depth over x < 10 m
# Time -> (end of the layer 0.3 m deep, end of the layer 0.15 m deep) [m]
LAYERS = {"1": (18.0, 20.0), "2": (26.0, 30.0), "3": (33.0, 39.0), "4": (38.0, 46.0),
          "5": (41.0, 51.0), "6": (42.0, 54.0), "8": (40.0, 56.0), "10": (9.0, 57.0)}


def _case(path: Path, layers: dict[str, tuple[float, float]] = LAYERS, **kwargs) -> Path:
    """A run that ends at its last layer time; ``kwargs`` go to ``write_case``."""
    fields = {"0": column_alpha(Y_FACES, np.where(X < 10.0, COLUMN, 0.0))}
    for name, (deep, shallow) in layers.items():
        fields[name] = column_alpha(Y_FACES, np.where(X < deep, 0.3, np.where(X < shallow, 0.15, 0.0)))
    case = write_case(path, X_FACES, Y_FACES, {k: (a, np.zeros_like(a)) for k, a in fields.items()},
                      **kwargs)
    control = case / "system" / "controlDict"
    end = max(layers, key=float)
    control.write_text(re.sub(r"^endTime\s+[^;]+;", f"endTime         {end};", control.read_text(),
                              count=1, flags=re.M))
    return case


@pytest.fixture
def figures(monkeypatch: pytest.MonkeyPatch) -> list:
    """Figures the plot functions would save."""
    saved: list = []
    monkeypatch.setattr(metrics, "_save", lambda fig, results, out: saved.append(fig))
    return saved


def test_fronts_are_those_of_post_metrics(tmp_path: Path) -> None:
    case = _case(tmp_path / "case")
    run = read_fronts(case)
    m = metrics.evaluate(case)
    assert run.x0 == load_case(case).x_dam == 10.0
    assert (run.variant, run.mu0, run.geometry) == ("central", 55.0, None)
    np.testing.assert_array_equal(run.times, [0, 1, 2, 3, 4, 5, 6, 8, 10])
    np.testing.assert_array_equal(run.fronts[metrics.FRONT_DEPTH], m.front_x)
    np.testing.assert_array_equal(run.fronts[metrics.FRONT_DEPTH_THIN], m.front_x_thin)
    # The last cell centres inside each layer
    assert run.fronts[0.25][1] == 17.75 and run.fronts[0.1][1] == 19.75


def test_summary_holds_the_quoted_range_and_curve(tmp_path: Path) -> None:
    run = read_fronts(_case(tmp_path / "case"))
    s = summarise(run)
    assert (s["case"], s["variant"], s["x0"]) == ("case", "central", 10.0)
    for depth, front in run.fronts.items():
        for sex in ("men", "women"):
            r = s["fronts"][f"{depth:g}"][sex]
            v = mean_speed(SPRINT_T50[sex])
            assert r["speed"] == v
            quoted = min_safe_distance(run.times, front, run.x0, v, REACTION_TIME)
            assert (r["quoted"]["distance"], r["quoted"]["time"]) == (quoted.distance, quoted.time)
            assert [e["reaction_time"] for e in r["range"]] == list(REACTION_RANGE)
            for e in r["range"]:
                assert e["distance"] == min_safe_distance(run.times, front, run.x0, v, e["reaction_time"]).distance
            curve = r["curve"]
            assert curve["reaction_time"][0] == 0.0 and curve["reaction_time"][-1] == 5.0
            assert len(curve["reaction_time"]) == len(curve["distance"]) == len(curve["time"]) == 51
            i = curve["reaction_time"].index(REACTION_TIME)
            assert curve["distance"][i] == quoted.distance
            assert np.all(np.diff(curve["distance"]) >= 0)


def test_range_ends_keep_their_own_closest_time() -> None:
    """A front slower than both runners is closest when the runner starts: t* = t_r."""
    front = np.array([0.0, 3.0])
    run = RunFronts("slow", None, 55.0, None, 0.0, np.array([0.0, 3.0]), {0.25: front, 0.1: front})
    for per_sex in summarise(run)["fronts"].values():
        for r in per_sex.values():
            assert (r["quoted"]["distance"], r["quoted"]["time"]) == pytest.approx((REACTION_TIME, REACTION_TIME))
            for e, tr in zip(r["range"], REACTION_RANGE, strict=True):
                assert (e["distance"], e["time"]) == pytest.approx((tr, tr))


def test_a_front_that_never_forms_has_no_distance(tmp_path: Path) -> None:
    """No column 0.25 m deep after t = 0: no d_min at that depth, the table says so."""
    shallow = {name: (0.0, s) for name, (_, s) in LAYERS.items()}
    run = read_fronts(_case(tmp_path / "case", shallow))
    # The initial column is 2 m deep, so the 0.25 m front exists at t = 0 only
    assert np.isfinite(run.fronts[0.25][0]) and not np.isfinite(run.fronts[0.25][1:]).any()
    s = summarise(run)
    assert s["fronts"]["0.25"]["men"]["quoted"]["distance"] == pytest.approx(9.75 - 10.0)
    run_none = escape.RunFronts(run.case, run.variant, run.mu0, run.geometry, run.x0, run.times,
                                {0.25: np.full(run.times.size, np.nan), 0.1: run.fronts[0.1]})
    s_none = summarise(run_none)
    assert s_none["fronts"]["0.25"] is None
    assert "| case | central | 55 | – | – |" in escape.table([s_none])


def test_main_writes_the_json_and_prints_the_table(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    a = _case(tmp_path / "a")
    b = _case(tmp_path / "b", {k: (d + 2.0, s + 2.0) for k, (d, s) in LAYERS.items()}, variant="low")
    out = tmp_path / "out" / "summary.json"
    assert escape.main([str(a), str(b), "--require-finished", "--json", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "| a | central | 55 |" in printed and "| b | low | 20 |" in printed
    data = json.loads(out.read_text())
    assert data["inputs"]["sprint_t50"] == SPRINT_T50
    assert data["inputs"]["front_depths"] == [0.25, 0.1]
    assert [r["variant"] for r in data["runs"]] == ["central", "low"]
    for run in data["runs"]:
        r = run["fronts"]["0.25"]["men"]
        q, (lo, hi) = r["quoted"], r["range"]
        assert f"{q['distance']:.1f} (t* {q['time']:g} s); {lo['distance']:.1f}–{hi['distance']:.1f}" in printed
    first = out.read_bytes()
    assert escape.main([str(a), str(b), "--json", str(out)]) == 0
    assert out.read_bytes() == first
    curve, runner = tmp_path / "figs" / "curve.svg", tmp_path / "figs" / "runner.svg"
    assert escape.main([str(a), str(b), "--curve", str(curve), "--runner", str(runner),
                        "--runner-variant", "low"]) == 0
    assert curve.read_text().lstrip().startswith("<?xml") and runner.read_text().lstrip().startswith("<?xml")
    assert "low (20 Pa s)" in runner.read_text() and "central (55 Pa s)" not in runner.read_text()


def test_unfinished_run_is_refused_before_any_output(tmp_path: Path) -> None:
    case = _case(tmp_path / "case", finished=False)
    out = tmp_path / "summary.json"
    assert escape.main([str(case), "--require-finished", "--json", str(out)]) == 1
    assert not out.exists()


@pytest.mark.parametrize("variants", [("low",), ("central", "central")])
def test_runner_needs_exactly_one_case_of_its_variant(tmp_path: Path, variants: tuple[str, ...]) -> None:
    cases = [str(_case(tmp_path / f"c{i}", variant=v)) for i, v in enumerate(variants)]
    out = tmp_path / "runner.svg"
    assert escape.main([*cases, "--runner", str(out)]) == 1
    assert not out.exists()


def test_curves_have_a_panel_per_front_and_speed(tmp_path: Path, figures: list) -> None:
    runs = [read_fronts(_case(tmp_path / "a", variant="high")), read_fronts(_case(tmp_path / "b"))]
    escape.plot_curves(runs, tmp_path / "curve.svg")
    (fig,) = figures
    axes = fig.axes
    assert len(axes) == 4
    curve = escape.reaction_curve()
    for ax, (depth, sex) in zip(axes, [(0.25, "men"), (0.25, "women"), (0.1, "men"), (0.1, "women")]):
        lines = [line for line in ax.get_lines() if not line.get_label().startswith("_")]
        # Thinnest first, as in the legend of post.metrics
        assert [line.get_label() for line in lines] == ["central (55 Pa s)", "high (200 Pa s)"]
        assert [line.get_color() for line in lines] == metrics.ramp_colours(2)
        assert [line.get_linestyle() for line in lines] == ["-", "-"]
        for line, run in zip(lines, runs[::-1]):
            expected, _ = escape.min_safe_distance_curve(run.times, run.fronts[depth], run.x0,
                                                         mean_speed(SPRINT_T50[sex]), curve)
            np.testing.assert_array_equal(line.get_ydata(), expected)


def test_runs_of_the_same_viscosity_differ_in_label_and_pattern(tmp_path: Path, figures: list) -> None:
    """Two central runs (Step 4 and 5, or two meshes) are named by their case and dashed apart."""
    shifted = {k: (d + 2.0, s + 2.0) for k, (d, s) in LAYERS.items()}
    runs = [read_fronts(_case(tmp_path / "step4")), read_fronts(_case(tmp_path / "step5", shifted)),
            read_fronts(_case(tmp_path / "c", variant="high"))]
    escape.plot_curves(runs, tmp_path / "curve.svg")
    (fig,) = figures
    for ax in fig.axes:
        lines = [line for line in ax.get_lines() if not line.get_label().startswith("_")]
        assert [line.get_label() for line in lines] == ["step4 (55 Pa s)", "step5 (55 Pa s)", "high (200 Pa s)"]
        colours = [line.get_color() for line in lines]
        assert colours[0] == colours[1] == metrics.ramp_colours(2)[0] and colours[2] == metrics.ramp_colours(2)[1]
        assert [line.get_linestyle() for line in lines] == ["-", "--", "-"]


def test_runner_touches_the_front_at_its_closest_time(tmp_path: Path, figures: list) -> None:
    run = read_fronts(_case(tmp_path / "case"))
    escape.plot_runner(run, tmp_path / "runner.svg")
    (fig,) = figures
    (ax,) = fig.axes
    dots = [line for line in ax.get_lines() if line.get_marker() == "o"]
    assert len(dots) == 2
    for dot, sex in zip(dots, ("men", "women")):
        esc = min_safe_distance(run.times, run.fronts[0.25], run.x0, mean_speed(SPRINT_T50[sex]), REACTION_TIME)
        (t,), (y,) = dot.get_xdata(), dot.get_ydata()
        assert t == esc.time
        front = np.interp(t, run.times, run.fronts[0.25]) - run.x0
        assert y == pytest.approx(front)
        assert not math.isclose(esc.distance, 0.0)
    _assert_runners(ax, run, escape.RUNNER_END)


def _assert_runners(ax, run: RunFronts, end: float) -> None:
    """The runners wait at d_min until t_r, then run at v; axis, fronts and runners end at ``end``."""
    assert ax.get_xlim() == (0.0, end)
    runners = [line for line in ax.get_lines() if line.get_label().startswith("runner,")]
    fronts = [line for line in ax.get_lines() if line.get_label().startswith("front at")]
    assert len(runners) == 2 and len(fronts) == 2
    for line, sex in zip(runners, ("men", "women")):
        v = mean_speed(SPRINT_T50[sex])
        esc = min_safe_distance(run.times, run.fronts[0.25], run.x0, v, REACTION_TIME)
        x, y = np.asarray(line.get_xdata()), np.asarray(line.get_ydata())
        assert x[0] == 0.0 and x[-1] == end
        np.testing.assert_allclose(y[x <= REACTION_TIME], esc.distance)
        np.testing.assert_allclose(y, esc.distance + v * np.maximum(x - REACTION_TIME, 0.0))
        np.testing.assert_allclose(y, esc.distance + runner_distance(x, v, REACTION_TIME))
    for line, depth in zip(fronts, (0.25, 0.1)):
        keep = run.times <= end
        np.testing.assert_array_equal(line.get_xdata(), run.times[keep])
        np.testing.assert_array_equal(line.get_ydata(), run.fronts[depth][keep] - run.x0)


def test_runner_axis_reaches_a_late_closest_time(figures: list) -> None:
    """A front at 7 m/s until 20 s outruns both runners until then.

    t* = 20 s, on the end of the shortest axis: the axis goes on to 25 s, at
    least 1 s after t*.
    """
    t = np.arange(0.0, 40.25, 0.5)
    front = 7.0 * np.minimum(t, 20.0)
    run = RunFronts("late", "low", 20.0, None, 0.0, t, {0.25: front, 0.1: front + 2.0})
    escape.plot_runner(run, Path("runner.svg"))
    (fig,) = figures
    (ax,) = fig.axes
    dots = [line for line in ax.get_lines() if line.get_marker() == "o"]
    assert [line.get_xdata()[0] for line in dots] == [20.0, 20.0]
    _assert_runners(ax, run, 25.0)


def test_overshoot_is_clipped_and_the_threshold_depth_counts(tmp_path: Path) -> None:
    """alpha outside [0, 1] is clipped, and a column exactly as deep as a threshold reaches it.

    Over x < 20 m: 0.24 m of liquid at alpha 1.05 (0.252 m unclipped, 0.242 m
    clipped); over 20 <= x < 30 m: two full cells, 0.1 m, under an empty cell
    at alpha -0.2 (0.09 m unclipped).
    """
    over = column_alpha(Y_FACES, np.where(X < 20.0, 0.24, 0.0)) * 1.05
    band = (X >= 20.0) & (X < 30.0)
    exact = column_alpha(Y_FACES, np.where(band, 0.1, 0.0))
    exact[2, band] = -0.2
    initial = column_alpha(Y_FACES, np.where(X < 10.0, COLUMN, 0.0))
    fields = {"0": initial, "1": over + exact}
    case = write_case(tmp_path / "case", X_FACES, Y_FACES, {k: (a, np.zeros_like(a)) for k, a in fields.items()})
    grid = load_case(case).grid
    h = grid.column_sum(np.clip(fields["1"], 0.0, 1.0))
    assert h[band].min() == 0.1
    assert grid.column_sum(fields["1"])[band].max() == pytest.approx(0.09)
    assert grid.column_sum(fields["1"])[X < 20.0].min() == pytest.approx(0.252)
    run = read_fronts(case)
    m = metrics.evaluate(case)
    np.testing.assert_array_equal(run.fronts[0.25], m.front_x)
    np.testing.assert_array_equal(run.fronts[0.1], m.front_x_thin)
    assert math.isnan(run.fronts[0.25][1])
    assert run.fronts[0.1][1] == 29.75
