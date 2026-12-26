"""Tests of post.talk_figures: the drag on a leg, the figures of the talk and the CLI, on synthetic cases."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
import pytest

from post import talk_figures as tf
from post.prior_work import HISTORICAL_SPEED, SHARP_SPEEDS, read_run
from post.talk_figures import SPEED_DEPTH, leg_drag, leg_figure, read_start, speed_figure
from tests.foamcase import column_alpha, write_case

pytestmark = pytest.mark.filterwarnings("ignore:Glyph")  # drawn without the font of the deck

X_FACES = np.linspace(0.0, 60.0, 121)  # 0.5 m cells
Y_FACES = np.concatenate([np.linspace(0.0, 2.0, 41), [2.5, 3.0, 4.0]])
X = 0.5 * (X_FACES[:-1] + X_FACES[1:])
# Time -> the layer reaches x < this, 0.3 m deep: 16, 16, 18 and 6 m/s
REACH = {"0.5": 18.0, "1": 26.0, "1.5": 35.0, "2": 38.0}


def _case(path: Path, wedge: bool = True, finished: bool = True) -> Path:
    fields = {"0": column_alpha(Y_FACES, np.where(X < 10.0, 2.0, 0.0))}
    fields |= {name: column_alpha(Y_FACES, np.where(X < x, 0.3, 0.0)) for name, x in REACH.items()}
    return write_case(path, X_FACES, Y_FACES, {k: (a, 0.0 * a) for k, a in fields.items()}, wedge=wedge,
                      finished=finished)


def _at(run, mu0: float, faster: float = 1.0):
    """The run with another viscosity and its front ``faster`` times as far from where it started."""
    front = run.fronts.fronts[SPEED_DEPTH]
    front = front[0] + faster * (front - front[0])
    return dataclasses.replace(run, fronts=dataclasses.replace(run.fronts, mu0=mu0, fronts={SPEED_DEPTH: front}))


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> list:
    """Wedges at 3.7, 55 and 200 Pa s, peaking at 18, 9 and 4.5 m/s, and a slice at 55 Pa s, at 21.6 m/s."""
    path = tmp_path_factory.mktemp("runs")
    wedge = read_start(_case(path / "wedge"))
    slice_ = read_start(_case(path / "slice", wedge=False))
    return [_at(wedge, 200.0, 0.25), _at(slice_, 55.0, 1.2), _at(wedge, 3.7), _at(wedge, 55.0, 0.5)]


@pytest.mark.parametrize(("mu", "speed"), [(55.0, 0.5), (55.0, 2.0), (3.7, 1.0)])
def test_leg_drag_is_the_drag_of_a_cylinder(mu: float, speed: float) -> None:
    reynolds = 1430.0 * speed * 0.12 / mu
    cd = 1.0 + 10.0 / np.cbrt(reynolds) ** 2
    assert leg_drag(speed, mu) == pytest.approx(cd * 0.5 * 1430.0 * speed**2 * 0.12 * 0.4)


def test_leg_drag_grows_faster_than_the_speed() -> None:
    """Between the viscous limit, U^(4/3), and the inertial one, U^2; nothing at rest."""
    assert leg_drag(0.0, 55.0) == 0.0
    u = np.array([0.01, 0.5, 1.0, 2.0, 1e4])
    for mu in (3.7, 55.0):
        force = leg_drag(u, mu)
        exponent = np.diff(np.log(force)) / np.diff(np.log(u))
        assert ((exponent > 4 / 3) & (exponent < 2.0)).all()
    np.testing.assert_array_less(leg_drag(u, 3.7), leg_drag(u, 55.0))


@pytest.mark.parametrize("bad", [{"speed": -0.1}, {"speed": np.nan}, {"mu": 0.0}, {"depth": -1.0}, {"rho": 0.0}])
def test_leg_drag_refuses_what_is_not_physical(bad: dict) -> None:
    with pytest.raises(ValueError, match="must be"):
        leg_drag(**{"speed": 1.0, "mu": 55.0, **bad})


@pytest.mark.parametrize("wedge", [True, False])
def test_read_start_is_read_run_up_to_its_time(tmp_path: Path, wedge: bool) -> None:
    case = _case(tmp_path / "case", wedge=wedge)
    start, whole = read_start(case, 1.0), read_run(case)
    np.testing.assert_array_equal(start.fronts.times, [0.0, 0.5, 1.0])
    np.testing.assert_array_equal(start.fronts.fronts[SPEED_DEPTH], whole.fronts.fronts[SPEED_DEPTH][:3])
    assert (start.dx, start.ritter_speed, start.axisymmetric) == (whole.dx, whole.ritter_speed, wedge)


def test_speed_figure_fills_the_peaks_that_reach_the_35_mph(runs: list) -> None:
    left, right = speed_figure(runs).axes
    peaks = [line for line in right.get_lines() if line.get_marker() in ("o", "D")]
    # The wedges by viscosity, then the slice, set apart
    np.testing.assert_allclose([line.get_ydata()[0] for line in peaks], [18.0, 9.0, 4.5, 21.6], rtol=2e-4)
    assert [line.get_marker() for line in peaks] == ["o", "o", "o", "D"]
    assert [line.get_markerfacecolor() == line.get_markeredgecolor() for line in peaks] == [True, False, False, True]
    assert [t.get_text() for t in right.get_xticklabels()] == ["3.7", "55", "200", "55"]
    assert {"18.0", "9.0", "4.5", "21.6"} <= {t.get_text() for t in right.texts}
    # Both panels hold the 35 mph and the band of Sharp et al., on one axis
    assert left.get_ylim() == right.get_ylim()
    for ax in (left, right):
        level = [line for line in ax.get_lines() if list(line.get_xdata()) == [0, 1]]
        assert [list(line.get_ydata()) for line in level] == [[HISTORICAL_SPEED] * 2]
        band = ax.patches[0].get_bbox()
        values = [v for _, v in SHARP_SPEEDS]
        assert (band.y0, band.y1) == (min(values), max(values))


def test_speed_figure_draws_the_speeds_against_the_time(runs: list) -> None:
    """The slice, then the wedges at 3.7 and 55 Pa s; each mean is held over its 0.5 s."""
    left = speed_figure(runs).axes[0]
    drawn = [line for line in left.get_lines() if len(line.get_xdata()) == 5]
    assert [line.get_color() for line in drawn] == [tf.STRAIGHT, tf.ROUND_THIN, tf.ROUND]
    for line, factor in zip(drawn, (1.2, 1.0, 0.5)):
        np.testing.assert_allclose(line.get_xdata(), [0.0, 0.5, 1.0, 1.5, 2.0])
        np.testing.assert_allclose(line.get_ydata(), factor * np.array([16.0, 16.0, 18.0, 6.0, 6.0]), rtol=2e-4)
        assert line.get_drawstyle() == "steps-post"


def test_speed_figure_needs_one_slice_and_the_two_named_wedges(runs: list) -> None:
    high, slice_, thin, central = runs
    for wrong in ([high, thin, central], [high, slice_, central], [*runs, thin], [*runs, slice_]):
        with pytest.raises(ValueError, match="need one slice and wedges of distinct viscosities"):
            speed_figure(wrong)


def test_leg_figure_marks_the_values_it_names() -> None:
    (ax,) = leg_figure().axes
    marks = [line for line in ax.get_lines() if line.get_marker() == "o"]
    assert len(marks) == 2
    for line, mu in zip(marks, (55.0, 3.7)):
        np.testing.assert_allclose(line.get_ydata(), leg_drag(np.array([0.5, 1.0, 2.0]), mu) / 9.80665)
    named = {t.get_text() for t in ax.texts}
    assert {f"{v:.1f}" for v in marks[0].get_ydata()} <= named
    assert {f"{v:.1f}" for v in marks[1].get_ydata()[1:]} <= named
    # The dashed line is proportional to the speed and meets the 55 Pa s curve at 0.5 m/s
    (straight,) = [line for line in ax.get_lines() if line.get_linestyle() == "--"]
    x, y = straight.get_xdata(), straight.get_ydata()
    np.testing.assert_allclose(y, x * leg_drag(0.5, 55.0) / 9.80665 / 0.5)


def test_figures_are_byte_identical(tmp_path: Path, runs: list) -> None:
    for draw in (lambda: speed_figure(runs), leg_figure):
        for name in ("a.svg", "b.svg"):
            tf.save(draw(), tmp_path / name)
        first = (tmp_path / "a.svg").read_bytes()
        assert first == (tmp_path / "b.svg").read_bytes()
        assert b"<dc:date>" not in first


def test_main_writes_the_leg_figure(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(tf, "use_deck_font", lambda: None)
    out = tmp_path / "new" / "leg.svg"
    assert tf.main(["leg", "--out", str(out)]) == 0
    assert out.read_text().startswith("<?xml")


def test_main_refuses_unfinished_runs_and_a_missing_font(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                                                         capsys: pytest.CaptureFixture) -> None:
    out = tmp_path / "speed.svg"
    monkeypatch.setattr(tf, "use_deck_font", lambda: None)
    case = _case(tmp_path / "case", finished=False)
    assert tf.main(["speed", str(case), "--out", str(out)]) == 1
    assert "does not end with End" in capsys.readouterr().err
    monkeypatch.undo()
    with pytest.raises(FileNotFoundError, match="make -C lt-slides fonts"):
        tf.use_deck_font(tmp_path)
    assert not out.exists()
