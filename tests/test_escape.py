"""Tests of post.escape on synthetic fronts of which d_min is known (#16)."""

from __future__ import annotations

import numpy as np
import pytest

from post.escape import (
    REACTION_CURVE,
    REACTION_RANGE,
    REACTION_TIME,
    SPRINT_T50,
    mean_speed,
    min_safe_distance,
    min_safe_distance_curve,
    runner_distance,
)

X0 = 13.716  # [m] tank wall of the wedge
DT = 0.5  # [s] write interval of the tank runs


def _times(end: float = 20.0, dt: float = DT) -> np.ndarray:
    return np.arange(0.0, end + dt / 2, dt)


def _reference(times: np.ndarray, front: np.ndarray, x0: float, speed: float, reaction_time: float,
               n: int = 200_001) -> float:
    """Brute force: the front linear between written times, the gap on a dense grid."""
    t = np.linspace(times[0], times[-1], n)
    x = np.interp(t, times, front)
    return float(np.max(x - x0 - speed * np.clip(t - reaction_time, 0.0, None)))


def test_mean_speed_of_the_survey_times() -> None:
    assert mean_speed(SPRINT_T50["men"]) == pytest.approx(50 / 7.4)
    assert mean_speed(SPRINT_T50["women"]) == pytest.approx(50 / 9.1)
    assert round(mean_speed(7.4), 2) == 6.76 and round(mean_speed(9.1), 2) == 5.49
    with pytest.raises(ValueError):
        mean_speed(0.0)


@pytest.mark.parametrize("t50", [-1.0, np.inf, np.nan])
def test_mean_speed_needs_a_finite_positive_time(t50: float) -> None:
    with pytest.raises(ValueError, match="run time must be positive"):
        mean_speed(t50)


def test_reaction_times_agreed_in_16() -> None:
    assert REACTION_TIME == 1.5 and REACTION_RANGE == (0.2, 2.5) and REACTION_CURVE == (0.0, 5.0)
    assert REACTION_CURVE[0] <= REACTION_RANGE[0] < REACTION_TIME < REACTION_RANGE[1] <= REACTION_CURVE[1]


def test_runner_waits_then_runs() -> None:
    np.testing.assert_allclose(runner_distance([0.0, 1.0, 1.5, 3.5], 6.0, 1.5), [0.0, 0.0, 0.0, 12.0])


def test_front_faster_than_the_runner_catches_up_to_the_end() -> None:
    """x_f = x0 + U t with U > v: the gap grows to the last written time."""
    t = _times()
    u, v, tr = 9.0, 6.0, 1.0
    r = min_safe_distance(t, X0 + u * t, X0, v, tr)
    assert r.time == t[-1]
    assert r.distance == pytest.approx(u * t[-1] - v * (t[-1] - tr))


def test_front_that_stops_is_closest_when_it_stops() -> None:
    """x_f = x0 + U min(t, ts): with ts > t_r the maximum is at ts."""
    t = _times()
    u, ts, v, tr = 12.0, 5.0, 6.0, 1.0
    r = min_safe_distance(t, X0 + u * np.minimum(t, ts), X0, v, tr)
    assert r == pytest.approx((u * ts - v * (ts - tr), ts))


def test_front_that_stops_before_the_runner_starts() -> None:
    """With ts < t_r the gap stays at U ts from ts to t_r; t* is the earliest time."""
    t = _times()
    u, ts, v, tr = 12.0, 1.0, 6.0, 2.5
    r = min_safe_distance(t, X0 + u * np.minimum(t, ts), X0, v, tr)
    assert r == pytest.approx((u * ts, ts))


def test_reaction_time_between_written_times() -> None:
    """A front slower than the runner is closest at t_r, here between two writes.

    Taking only the written times would give max(5.0, 5.75) = 5.75 m instead of 6.25 m.
    """
    t = _times()
    u, v, tr = 5.0, 7.0, 1.25
    r = min_safe_distance(t, X0 + u * t, X0, v, tr)
    assert r == pytest.approx((u * tr, tr))


def test_reaction_time_on_a_written_time() -> None:
    t = _times()
    r = min_safe_distance(t, X0 + 5.0 * t, X0, 7.0, 1.5)
    assert r == pytest.approx((7.5, 1.5))


@pytest.mark.parametrize("tr", [0.0, 0.3, 4.75, 25.0])
def test_reaction_time_at_or_beyond_the_ends(tr: float) -> None:
    t = _times()
    front = X0 + 5.0 * np.minimum(t, 10.0)
    r = min_safe_distance(t, front, X0, 7.0, tr)
    assert r.distance == pytest.approx(_reference(t, front, X0, 7.0, tr), abs=1e-3)


def test_front_that_never_leaves_the_column_gives_a_negative_distance() -> None:
    """The formula as it stands: no clipping at zero."""
    t = _times()
    r = min_safe_distance(t, np.full_like(t, X0 - 0.254), X0, 6.0, 0.0)
    assert r == pytest.approx((-0.254, 0.0))


def test_times_without_a_front_are_left_out() -> None:
    """The front at 0.25 m can vanish late in a thin wedge (NaN)."""
    t = _times()
    front = X0 + 12.0 * np.minimum(t, 5.0)
    gone = front.copy()
    gone[t > 15.0] = np.nan
    assert min_safe_distance(t, gone, X0, 6.0, 1.0) == min_safe_distance(t, front, X0, 6.0, 1.0)


def test_reaction_time_next_to_a_missing_front_is_left_out() -> None:
    """The front at t_r cannot be interpolated; the written times decide."""
    t = _times()
    front = X0 + 5.0 * t
    front[t == 1.5] = np.nan
    r = min_safe_distance(t, front, X0, 7.0, 1.25)
    assert r == pytest.approx((5.0, 1.0))  # 5 m at 1.0 s, 10 - 7 * 0.75 = 4.75 m at 2.0 s


def test_reaction_time_after_a_missing_front_is_left_out() -> None:
    """The same with the front missing on the left of t_r: 6.5 m at 2 s, not NaN."""
    r = min_safe_distance(np.array([0.0, 1.0, 2.0]), np.array([0.0, np.nan, 10.0]), 0.0, 7.0, 1.5)
    assert r == pytest.approx((10.0 - 7.0 * 0.5, 2.0))


def test_a_front_that_is_not_finite_is_left_out() -> None:
    """+inf counts as no front, as NaN: the gap is 0 at 0 s and -1 m at 1 s."""
    r = min_safe_distance(np.array([0.0, 0.5, 1.0]), np.array([X0, np.inf, X0 + 5.0]), X0, 6.0, 0.0)
    assert r == pytest.approx((0.0, 0.0))


def test_written_times_need_not_start_at_zero() -> None:
    t = _times()[3:]
    front = X0 + 5.0 * t
    r = min_safe_distance(t, front, X0, 7.0, 2.25)
    assert r == pytest.approx((5.0 * 2.25, 2.25))


@pytest.mark.parametrize("seed", range(20))
def test_random_fronts_against_brute_force(seed: int) -> None:
    rng = np.random.default_rng(seed)
    dt = rng.uniform(0.2, 1.0)
    t = np.cumsum(np.r_[0.0, rng.uniform(0.5, 1.5, 40) * dt])
    front = X0 + np.cumsum(np.r_[0.0, rng.normal(3.0, 4.0, 40) * dt])  # may also go back
    v = rng.uniform(4.0, 9.0)
    tr = rng.uniform(0.0, 6.0)
    d = min_safe_distance(t, front, X0, v, tr).distance
    # The dense grid misses the maximum by at most its spacing times the steepest slope
    slope = np.max(np.abs(np.diff(front) / np.diff(t))) + v
    tol = slope * (t[-1] - t[0]) / 200_000
    assert _reference(t, front, X0, v, tr) <= d + 1e-12
    assert d <= _reference(t, front, X0, v, tr) + tol


def test_curve_matches_the_single_values_and_grows_with_the_reaction_time() -> None:
    t = _times(30.0)
    front = X0 + 30.0 * (1.0 - np.exp(-t / 4.0)) * 4.0  # slows down from 30 m/s
    trs = np.linspace(*REACTION_CURVE, 21)
    d, ts = min_safe_distance_curve(t, front, X0, mean_speed(7.4), trs)
    assert d.shape == ts.shape == trs.shape
    for k, tr in enumerate(trs):
        assert (d[k], ts[k]) == tuple(min_safe_distance(t, front, X0, mean_speed(7.4), tr))
    assert np.all(np.diff(d) >= 0)
    # A slower runner needs a larger distance
    d_slow, _ = min_safe_distance_curve(t, front, X0, mean_speed(9.1), trs)
    assert np.all(d_slow >= d)


def test_curve_keeps_the_shape_of_the_reaction_times() -> None:
    t, front = np.array([0.0, 5.0]), np.array([X0, X0 + 50.0])
    trs = np.array([[0.0, 1.0], [2.0, 3.0]])
    d, ts = min_safe_distance_curve(t, front, X0, 6.0, trs)
    assert d.shape == ts.shape == (2, 2)
    for tr, dk, tk in zip(trs.ravel(), d.ravel(), ts.ravel()):
        assert (dk, tk) == tuple(min_safe_distance(t, front, X0, 6.0, tr))


@pytest.mark.parametrize(("times", "front", "speed", "tr", "message"), [
    ([0.0, 1.0], [X0, X0, X0], 6.0, 0.0, "same length"),
    ([], [], 6.0, 0.0, "not empty"),
    ([0.0, 1.0, 1.0], [X0, X0, X0], 6.0, 0.0, "increase strictly"),
    ([0.0, 1.0], [np.nan, np.nan], 6.0, 0.0, "undefined at every written time"),
    ([0.0, 1.0], [X0, X0], 0.0, 0.0, "speed must be positive"),
    ([0.0, 1.0], [X0, X0], np.nan, 0.0, "speed must be positive"),
    ([0.0, 1.0], [X0, X0], np.inf, 0.0, "speed must be positive"),
    ([0.0, 1.0], [X0, X0], 6.0, -0.5, "reaction time must be zero or positive"),
    ([0.0, 1.0], [X0, X0], 6.0, np.inf, "reaction time must be zero or positive"),
    ([0.0, 1.0], [X0, X0], 6.0, np.nan, "reaction time must be zero or positive"),
])
def test_bad_inputs_are_refused(times: list, front: list, speed: float, tr: float, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        min_safe_distance(np.array(times), np.array(front), X0, speed, tr)


@pytest.mark.parametrize("x0", [np.nan, np.inf])
def test_x0_must_be_finite(x0: float) -> None:
    with pytest.raises(ValueError, match="x0 must be finite"):
        min_safe_distance(np.array([0.0, 1.0]), np.array([10.0, 15.0]), x0, 6.0, 0.0)
