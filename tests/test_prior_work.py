"""Tests of post.prior_work: front speeds, radii and the CLI, on series and synthetic cases."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from post import metrics, prior_work
from post.escape import RunFronts
from post.prior_work import (
    HISTORICAL_SPEED,
    Run,
    comparison_times,
    equivalent_radius,
    farthest_so_far,
    interval_speeds,
    peak_speed,
    radius_at,
    spans_at_least,
    summarise,
    summary,
)
from tests.foamcase import column_alpha, write_case

NAN = float("nan")


def _run(times, f25, f10, axisymmetric: bool = True, mu0: float = 55.0, case: str = "cases/run",
         variant: str = "central") -> Run:
    fronts = RunFronts(case=case, variant=variant, mu0=mu0, geometry="wedge" if axisymmetric else "slice",
                       x0=13.716,
                       times=np.asarray(times, dtype=float),
                       fronts={0.25: np.asarray(f25, dtype=float), 0.1: np.asarray(f10, dtype=float)})
    return Run(fronts=fronts, dx=0.5, ritter_speed=24.2, axisymmetric=axisymmetric)


def test_historical_speed_is_35_mph() -> None:
    assert HISTORICAL_SPEED == pytest.approx(15.6464, abs=1e-4)


def test_farthest_so_far_keeps_the_maximum_and_leading_nan() -> None:
    out = farthest_so_far([NAN, 1.0, 3.0, 2.0, NAN, 4.0])
    np.testing.assert_array_equal(out, [NAN, 1.0, 3.0, 3.0, 3.0, 4.0])


def test_interval_speeds_are_differences_over_the_intervals() -> None:
    t_a, t_b, u = interval_speeds([0.0, 0.5, 1.5], [10.0, 15.0, 17.0])
    np.testing.assert_array_equal(t_a, [0.0, 0.5])
    np.testing.assert_array_equal(t_b, [0.5, 1.5])
    np.testing.assert_allclose(u, [10.0, 2.0])
    # A missing front makes both intervals around it unknown
    _, _, u = interval_speeds([0.0, 1.0, 2.0, 3.0], [0.0, NAN, 4.0, 5.0])
    assert np.isnan(u[:2]).all() and u[2] == 1.0


@pytest.mark.parametrize(("times", "front"), [
    ([0.0, 1.0], [1.0]),
    ([0.0], [1.0]),
    ([0.0, 1.0, 1.0], [1.0, 2.0, 3.0]),
    ([0.0, 2.0, 1.0], [1.0, 2.0, 3.0]),
])
def test_interval_speeds_refuse_bad_series(times, front) -> None:
    with pytest.raises(ValueError):
        interval_speeds(times, front)


def test_peak_speed_is_the_first_largest_and_ignores_nan() -> None:
    t_a, t_b = np.array([0.0, 1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0, 4.0])
    assert peak_speed(t_a, t_b, np.array([NAN, 5.0, 7.0, 7.0])) == {"speed": 7.0, "start": 2.0, "end": 3.0}
    assert peak_speed(t_a, t_b, np.full(4, NAN)) is None
    # An infinite speed is not finite either
    assert peak_speed(t_a, t_b, np.array([10.0, np.inf, 7.0, -np.inf])) == {"speed": 10.0, "start": 0.0, "end": 1.0}


def test_peak_speed_takes_rounding_noise_as_a_tie() -> None:
    """Two intervals over the same number of cells differ only in the last digits."""
    t_a, t_b = np.arange(4.0), np.arange(1.0, 5.0)
    peak = peak_speed(t_a, t_b, np.array([NAN, 17.27185, 17.27189, 3.0]))
    assert (peak["start"], peak["end"]) == (1.0, 2.0)
    assert peak["speed"] == 17.27185
    assert peak_speed(t_a, t_b, np.array([NAN, 17.0, 17.5, 3.0]))["start"] == 2.0


def test_summary_uses_35_mph_not_its_rounded_value() -> None:
    """15.62 m/s is above the 15.6 printed but below 15.6464 m/s; 15.70 m/s is above both."""
    s = summarise(_run([0, 1, 2], [0.0, 15.62, 31.32], [0.0, 15.62, 31.32]))
    for depth in ("0.25", "0.1"):
        assert s["fronts"][depth]["at_least_historical"] == [[1.0, 2.0]]


def test_spans_merge_adjacent_intervals_and_include_the_threshold() -> None:
    t_a, t_b = np.arange(6.0), np.arange(1.0, 7.0)
    u = np.array([1.0, 2.0, 2.0, NAN, 2.5, 1.9])
    assert spans_at_least(t_a, t_b, u, 2.0) == [[1.0, 3.0], [4.0, 5.0]]
    assert spans_at_least(t_a, t_b, u, 3.0) == []


def test_equivalent_radius() -> None:
    assert equivalent_radius(math.pi * 80.0**2) == pytest.approx(80.0)
    assert equivalent_radius(0.020e6) == pytest.approx(79.79, abs=0.01)
    with pytest.raises(ValueError):
        equivalent_radius(-1.0)


def test_radius_at_interpolates_linearly_inside_the_written_times() -> None:
    times, front = np.array([0.0, 1.0, 3.0, 4.0]), np.array([10.0, 20.0, NAN, 40.0])
    assert radius_at(times, front, 1.0) == 20.0
    assert radius_at(times, front, 0.25) == pytest.approx(12.5)
    assert radius_at(times, front, 3.0) is None
    assert radius_at(times, front, 2.0) is None  # a missing front next to it
    assert radius_at(times, front, 3.5) is None
    assert radius_at(times, front, 4.0) == 40.0
    assert radius_at(times, front, 4.5) is None
    assert radius_at(times, front, -0.5) is None


def test_comparison_times_hold_each_time_of_the_prior_work_once() -> None:
    times = comparison_times()
    assert times == sorted(set(times))
    assert times.count(35.0) == 1
    assert {3.0, 612.0, 3600.0, 2.8 * 3600.0} <= set(times)


def test_summary_measures_the_farthest_front_so_far() -> None:
    """A front that goes back and comes again gives no negative and no catch-up speed."""
    run = _run([0, 1, 2, 3, 4], [10.0, 25.0, 5.0, 30.0, 35.0], [10.0, 12.0, 14.0, 26.0, 27.0])
    s = summarise(run)
    deep = s["fronts"]["0.25"]
    # Raw speeds would be 15, -20, 25, 5; the farthest so far gives 15, 0, 5, 5
    assert deep["peak"] == {"speed": 15.0, "start": 0.0, "end": 1.0}
    assert deep["at_least_historical"] == []
    thin = s["fronts"]["0.1"]
    assert thin["peak"] == {"speed": 12.0, "start": 2.0, "end": 3.0}
    assert thin["at_least_historical"] == []
    assert s["speed_step"] == 0.5
    assert set(s["radius"]) == {f"{t:g}" for t in comparison_times()}
    assert s["radius"]["3"] == 26.0
    assert s["radius"]["35"] is None


def test_radius_is_the_front_itself_not_the_farthest_so_far() -> None:
    """The radius is where the front is at that time, also after it went back."""
    s = summarise(_run([0, 1, 2, 3], [1.0, 10.0, 30.0, 22.0], [1.0, 10.0, 30.0, 22.0]))
    assert s["radius"]["3"] == 22.0


def test_summary_of_a_slice_has_no_radius() -> None:
    s = summarise(_run([0, 1], [10.0, 20.0], [10.0, 21.0], axisymmetric=False))
    assert "radius" not in s
    assert s["fronts"]["0.1"]["peak"]["speed"] == 11.0


def test_summary_records_the_inputs() -> None:
    data = summary([_run([0, 1], [10.0, 20.0], [10.0, 21.0])])
    inputs = data["inputs"]
    assert inputs["historical_speed"] == {"mph": 35.0, "m_per_s": HISTORICAL_SPEED}
    assert [e["m_per_s"] for e in inputs["sharp_speeds"]] == [15.5, 17.0]
    assert inputs["ward"][-1]["equivalent_radius"] == pytest.approx(equivalent_radius(0.020e6))
    assert len(data["runs"]) == 1
    json.dumps(data, allow_nan=False)


# Synthetic runs: a column 2 m deep over x < 10 m that spreads as layers of 0.3 m and 0.15 m
X_FACES = np.linspace(0.0, 60.0, 121)  # 0.5 m cells
Y_FACES = np.concatenate([np.linspace(0.0, 2.0, 41), [2.5, 3.0, 4.0]])
X = 0.5 * (X_FACES[:-1] + X_FACES[1:])
# Time -> (end of the 0.3 m layer, end of the 0.15 m layer) [m]
LAYERS = {"1": (18.0, 20.0), "2": (26.0, 30.0), "3": (33.0, 39.0), "4": (38.0, 46.0), "5": (41.0, 51.0)}


def _case(path: Path, wedge: bool, finished: bool = True) -> Path:
    fields = {"0": column_alpha(Y_FACES, np.where(X < 10.0, 2.0, 0.0))}
    for name, (deep, shallow) in LAYERS.items():
        fields[name] = column_alpha(Y_FACES, np.where(X < deep, 0.3, np.where(X < shallow, 0.15, 0.0)))
    case = write_case(path, X_FACES, Y_FACES, {k: (a, np.zeros_like(a)) for k, a in fields.items()},
                      wedge=wedge, finished=finished)
    control = case / "system" / "controlDict"
    control.write_text(re.sub(r"^endTime\s+[^;]+;", "endTime         5;", control.read_text(),
                              count=1, flags=re.M))
    return case


def test_read_run_takes_the_grid_and_the_column(tmp_path: Path) -> None:
    wedge = prior_work.read_run(_case(tmp_path / "wedge", wedge=True))
    slice_ = prior_work.read_run(_case(tmp_path / "slice", wedge=False))
    assert wedge.axisymmetric and not slice_.axisymmetric
    assert slice_.dx == 0.5
    assert slice_.ritter_speed == pytest.approx(2.0 * math.sqrt(9.81 * 2.0), rel=1e-3)
    # The front of the slice moves from 17.75 to 25.75 m between 1 and 2 s
    _, _, u = interval_speeds(slice_.fronts.times, slice_.fronts.fronts[0.25])
    assert u[1] == 8.0


def test_main_writes_json_and_figures_reproducibly(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    cases = [str(_case(tmp_path / "wedge", wedge=True)), str(_case(tmp_path / "slice", wedge=False))]
    out = tmp_path / "out"
    args = [*cases, "--require-finished", "--json", str(out / "s.json"),
            "--speed", str(out / "speed.svg"), "--radius", str(out / "radius.svg")]
    assert prior_work.main(args) == 0
    printed = capsys.readouterr().out
    assert "| Run |" in printed and "Front at h ≥ 0.1 m of the wedges" in printed
    # Rows of the printed tables, worked out from LAYERS: the fronts at 0.25 and 0.1 m move from 9.75 to
    # 17.75 and 19.75 m in the first second, and the front at 0.1 m is at 38.75 m at 3 s. Both cases share
    # the variant and have no geometry record, so the case names the rows of the first table.
    assert "| wedge | 55 | 0.50 | 8.0 (0–1 s) | – | 10.0 (0–1 s) | – |" in printed
    assert "| slice | 55 | 0.50 | 8.0 (0–1 s) | – | 10.0 (0–1 s) | – |" in printed
    assert "| central | 38.8 |" in printed
    data = json.loads((out / "s.json").read_text())
    assert [("radius" in r) for r in data["runs"]] == [True, False]
    first = {name: (out / name).read_bytes() for name in ("s.json", "speed.svg", "radius.svg")}
    assert prior_work.main(args) == 0
    assert {name: (out / name).read_bytes() for name in first} == first


def test_main_refuses_unfinished_runs_and_radius_without_wedge(tmp_path: Path) -> None:
    unfinished = str(_case(tmp_path / "unfinished", wedge=True, finished=False))
    out = tmp_path / "s.json"
    assert prior_work.main([unfinished, "--require-finished", "--json", str(out)]) == 1
    assert not out.exists()
    slice_ = str(_case(tmp_path / "slice", wedge=False))
    assert prior_work.main([slice_, "--radius", str(tmp_path / "r.svg"), "--json", str(out)]) == 1
    assert not out.exists() and not (tmp_path / "r.svg").exists()


def test_plot_radius_refuses_runs_without_a_wedge(tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        prior_work.plot_radius([_run([0, 1], [10.0, 20.0], [10.0, 21.0], axisymmetric=False)],
                               tmp_path / "r.svg")


def test_plot_speed_draws_every_run_and_the_references(monkeypatch: pytest.MonkeyPatch) -> None:
    saved: list = []
    monkeypatch.setattr(metrics, "_save", lambda fig, runs, out: saved.append((fig, runs)))
    runs = [_run([0, 1, 2], [10.0, 25.0, 30.0], [10.0, 26.0, 31.0]),
            _run([0, 1, 2], [10.0, 30.0, 40.0], [10.0, 31.0, 42.0], axisymmetric=False)]
    prior_work.plot_speed(runs, Path("speed.svg"))
    (fig, given), = saved
    assert given == runs
    for ax in fig.axes:
        # Both runs, and the historical speed and Ritter's speed of the slice as unlabelled lines
        labelled = [line.get_label() for line in ax.get_lines() if not line.get_label().startswith("_")]
        assert labelled == ["wedge central (55 Pa s)", "slice central (55 Pa s)"]
        levels = {round(float(line.get_ydata()[0]), 4) for line in ax.get_lines()
                  if line.get_label().startswith("_")}
        assert {round(HISTORICAL_SPEED, 4), 24.2} <= levels


def _run_lines(ax) -> list:
    return [line for line in ax.get_lines() if not line.get_label().startswith("_")]


def test_plot_speed_draws_the_farthest_front_so_far_in_the_colours_of_the_viscosity(
        monkeypatch: pytest.MonkeyPatch) -> None:
    """The steps hold each interval's speed, the last one repeated; the slice is dashed."""
    saved: list = []
    monkeypatch.setattr(metrics, "_save", lambda fig, runs, out: saved.append(fig))
    runs = [_run([0, 1, 2, 3], [10.0, 25.0, 5.0, 30.0], [10.0, 30.0, 15.0, 36.0], mu0=20.0),
            _run([0, 1, 2, 3], [10.0, 30.0, 40.0, 45.0], [10.0, 31.0, 42.0, 48.0], axisymmetric=False)]
    prior_work.plot_speed(runs, Path("speed.svg"))
    (fig,) = saved
    for ax, expected in zip(fig.axes, ([15.0, 0.0, 5.0, 5.0], [20.0, 0.0, 6.0, 6.0])):
        lines = _run_lines(ax)
        np.testing.assert_allclose(lines[0].get_ydata(), expected)
        assert [line.get_color() for line in lines] == metrics.ramp_colours(2)
        assert lines[0].get_linestyle() == "-" and lines[1].get_linestyle() != "-"


def test_runs_that_share_a_variant_are_told_apart(monkeypatch: pytest.MonkeyPatch,
                                                  capsys: pytest.CaptureFixture) -> None:
    """A mesh check next to its run: the case names it, in its own dash pattern."""
    saved: list = []
    monkeypatch.setattr(metrics, "_save", lambda fig, runs, out: saved.append(fig))
    runs = [_run([0, 1, 2], [10.0, 25.0, 30.0], [10.0, 26.0, 31.0], case="cases/central-600s"),
            _run([0, 1, 2], [10.0, 24.0, 29.0], [10.0, 25.0, 30.0], case="cases/central-dx025"),
            _run([0, 1, 2], [10.0, 30.0, 40.0], [10.0, 31.0, 42.0], axisymmetric=False)]
    prior_work.plot_speed(runs, Path("speed.svg"))
    prior_work.plot_radius(runs, Path("radius.svg"))
    speed, radius = saved
    for ax in (*speed.axes, *radius.axes):
        lines = _run_lines(ax)
        labels = [line.get_label() for line in lines]
        assert labels[:2] == ["wedge central-600s (55 Pa s)", "wedge central-dx025 (55 Pa s)"]
        assert lines[0].get_linestyle() == "-" and lines[1].get_linestyle() != "-"
    # The slice keeps its variant, and its dash differs from that of the mesh check
    speed_lines = _run_lines(speed.axes[0])
    assert speed_lines[2].get_label() == "slice central (55 Pa s)"
    styles = prior_work._styles(runs)
    assert styles[1]["ls"] != styles[2]["ls"]
    printed = prior_work.table(prior_work.summary(runs)["runs"])
    assert "| wedge central-600s |" in printed and "| wedge central-dx025 |" in printed
    assert "| slice central |" in printed
    assert "| central-600s |" in printed and "| central-dx025 |" in printed


def test_plot_radius_draws_the_prior_work_markers(monkeypatch: pytest.MonkeyPatch) -> None:
    saved: list = []
    monkeypatch.setattr(metrics, "_save", lambda fig, runs, out: saved.append(fig))
    prior_work.plot_radius([_run([0, 1, 10], [10.0, 20.0, 50.0], [10.0, 25.0, 60.0])], Path("r.svg"))
    (ax,) = saved[0].axes
    by_marker = {line.get_marker(): (line.get_xdata(), line.get_ydata()) for line in ax.get_lines()}
    np.testing.assert_allclose(by_marker["^"], [[35.0], [118.0]])
    np.testing.assert_allclose(by_marker["o"], [[35.0, 3600.0, 10080.0], [77.0, 141.0, 160.0]])
    np.testing.assert_allclose(by_marker["s"][0], [t for t, _ in prior_work.WARD_AREAS])
    np.testing.assert_allclose(by_marker["s"][1], [equivalent_radius(a) for _, a in prior_work.WARD_AREAS])


def test_read_run_loads_the_case_once(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from post import frames

    case = _case(tmp_path / "wedge", wedge=True)
    calls: list = []
    real = frames.load_case
    monkeypatch.setattr(frames, "load_case", lambda path: calls.append(path) or real(path))
    run = prior_work.read_run(case)
    assert calls == [case]
    assert run.fronts.times.size == len(LAYERS) + 1
