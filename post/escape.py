"""Smallest distance from the tank at which a runner escapes the front (#16).

A runner starts at a distance d from the face of the liquid column, at x0,
waits for a reaction time t_r after the instant opening of the tank (t = 0 of
the runs) and then runs straight away at a constant speed v. The runner is
caught when the front x_f(t) reaches them, so the smallest safe distance is

    d_min = max_t [ x_f(t) - x0 - v max(0, t - t_r) ]

and t* is the time of that maximum, when the front comes closest. The
formula is taken as it stands: d_min is negative if the front never reaches
x0 + v max(0, t - t_r) for any d >= 0.

The front is known at the written times only and is taken as linear in
between. The gap x_f(t) - x0 - v max(0, t - t_r) is then piecewise linear,
with corners at the written times and at t_r, so its maximum over the run is
reached at one of them; ``min_safe_distance`` evaluates exactly these points.
Written times without a front (NaN, e.g. no column as deep as the
threshold) are left out, and so is t_r when one of the two written times
around it has no front.

The inputs agreed in #16: v = 50 m / T50 with T50 = 7.4 s (men) and 9.1 s
(women), the mean 50 m times at age 18 of the FY2025 survey of the Japan
Sports Agency; t_r as a variable from 0 to 5 s, quoted at 1.5 s, with 0.2 to
2.5 s as the range; x0 the face of the column (the tank wall in a wedge).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

RUN_DISTANCE = 50.0  # [m] the timed run of the survey
SPRINT_T50 = {"men": 7.4, "women": 9.1}  # [s] mean 50 m time at age 18 (FY2025 survey, table 1-3)
REACTION_TIME = 1.5  # [s] value quoted in the text (driver braking under surprise, Green 2000)
REACTION_RANGE = (0.2, 2.5)  # [s] sprint start to AASHTO stopping sight distance
REACTION_CURVE = (0.0, 5.0)  # [s] span of the curve d_min(t_r)


class Escape(NamedTuple):
    """Smallest safe distance and the time the front comes closest.

    Attributes:
        distance: d_min [m].
        time: t* [s], the earliest time at which the maximum is reached.
    """

    distance: float
    time: float


def mean_speed(t50: float, distance: float = RUN_DISTANCE) -> float:
    """Mean speed [m/s] of a run of ``distance`` [m] in ``t50`` [s]."""
    if not t50 > 0:
        raise ValueError(f"the run time must be positive (got {t50})")
    return distance / t50


def runner_distance(t: np.ndarray | float, speed: float, reaction_time: float) -> np.ndarray:
    """Distance [m] the runner has covered at time ``t``: v max(0, t - t_r)."""
    return speed * np.maximum(np.asarray(t, dtype=float) - reaction_time, 0.0)


def _check(times: np.ndarray, front: np.ndarray, speed: float, reaction_time: float) -> None:
    if times.ndim != 1 or times.shape != front.shape:
        raise ValueError(f"times and front must be 1D and of the same length (got {times.shape}, {front.shape})")
    if times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("times must be finite and not empty")
    if np.any(np.diff(times) <= 0):
        raise ValueError("times must increase strictly")
    if not np.isfinite(front).any():
        raise ValueError("the front is undefined at every written time")
    if not (np.isfinite(speed) and speed > 0):
        raise ValueError(f"the speed must be positive (got {speed})")
    if not (np.isfinite(reaction_time) and reaction_time >= 0):
        raise ValueError(f"the reaction time must be zero or positive (got {reaction_time})")


def min_safe_distance(times: np.ndarray, front: np.ndarray, x0: float, speed: float,
                      reaction_time: float = 0.0) -> Escape:
    """d_min and t* for a front written at ``times``.

    Args:
        times: Written times [s], strictly increasing.
        front: Front position x_f [m] at ``times``; NaN where there is none.
        x0: Face of the liquid column at t = 0 [m], where d is counted from.
        speed: Speed of the runner v [m/s].
        reaction_time: t_r [s] after t = 0 at which the runner starts.

    Raises:
        ValueError: On inputs of the wrong shape, times that do not increase,
            a front that is NaN everywhere, a speed that is not positive or a
            negative reaction time.
    """
    times = np.asarray(times, dtype=float)
    front = np.asarray(front, dtype=float)
    _check(times, front, speed, reaction_time)
    valid = np.isfinite(front)
    t = times[valid]
    x = front[valid]
    # The corner at t_r, if it lies strictly between two written times that both have a front
    k = int(np.searchsorted(times, reaction_time))
    if 0 < k < times.size and times[k] != reaction_time and valid[k - 1] and valid[k]:
        w = (reaction_time - times[k - 1]) / (times[k] - times[k - 1])
        x_r = front[k - 1] + w * (front[k] - front[k - 1])
        at = int(np.searchsorted(t, reaction_time))
        t = np.insert(t, at, reaction_time)
        x = np.insert(x, at, x_r)
    gap = x - x0 - runner_distance(t, speed, reaction_time)
    i = int(np.argmax(gap))
    return Escape(float(gap[i]), float(t[i]))


def min_safe_distance_curve(times: np.ndarray, front: np.ndarray, x0: float, speed: float,
                            reaction_times: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """d_min(t_r) and t*(t_r) for each reaction time of ``reaction_times``.

    Returns:
        Two arrays of the shape of ``reaction_times``: d_min [m] and t* [s].
    """
    reaction_times = np.asarray(reaction_times, dtype=float)
    results = [min_safe_distance(times, front, x0, speed, float(tr)) for tr in reaction_times.ravel()]
    distance = np.array([r.distance for r in results]).reshape(reaction_times.shape)
    time = np.array([r.time for r in results]).reshape(reaction_times.shape)
    return distance, time
