"""Boundary distance d_min(t_r) of a runner against the front of a run (#16).

A runner starts at a distance d from the face of the liquid column, at x0,
waits for a reaction time t_r after the instant opening of the tank (t = 0 of
the runs) and then runs straight away at a constant speed v. The runner is
caught when the front x_f(t) reaches them, so they escape only if d > d_min,

    d_min = max_t [ x_f(t) - x0 - v max(0, t - t_r) ]

d_min is the boundary distance: the front touches a runner who starts there
at t*, the time of that maximum, when the front comes closest. The formula
is taken as it stands: d_min is negative if the front never reaches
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

Command line (host: uv; reads alpha.water of every written time)::

    python -m post.escape CASE [CASE ...] [--json FILE] [--curve FILE]
        [--runner FILE] [--runner-variant VARIANT] [--require-finished]

prints d_min at the quoted t_r with the range for both fronts of
``post.metrics`` (h >= 0.25 m and h >= 0.1 m) and both speeds, and writes
the summary with the curves d_min(t_r) as JSON, the curves as a figure, and
the fronts of one run against the runners as a second figure.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

if TYPE_CHECKING:
    from post.frames import CaseInfo

RUN_DISTANCE = 50.0  # [m] the timed run of the survey
SPRINT_T50 = {"men": 7.4, "women": 9.1}  # [s] mean 50 m time at age 18 (FY2025 survey, table 1-3)
REACTION_TIME = 1.5  # [s] value quoted in the text (driver braking under surprise, Green 2000)
REACTION_RANGE = (0.2, 2.5)  # [s] sprint start to AASHTO stopping sight distance
REACTION_CURVE = (0.0, 5.0)  # [s] span of the curve d_min(t_r)


class Escape(NamedTuple):
    """Boundary distance and the time the front comes closest.

    Attributes:
        distance: d_min [m].
        time: t* [s], the earliest time at which the maximum is reached.
    """

    distance: float
    time: float


def mean_speed(t50: float, distance: float = RUN_DISTANCE) -> float:
    """Mean speed [m/s] of a run of ``distance`` [m] in ``t50`` [s]."""
    if not (np.isfinite(t50) and t50 > 0):
        raise ValueError(f"the run time must be positive (got {t50})")
    return distance / t50


def runner_distance(t: np.ndarray | float, speed: float, reaction_time: float) -> np.ndarray:
    """Distance [m] the runner has covered at time ``t``: v max(0, t - t_r)."""
    return speed * np.maximum(np.asarray(t, dtype=float) - reaction_time, 0.0)


def _check(times: np.ndarray, front: np.ndarray, x0: float, speed: float, reaction_time: float) -> None:
    if times.ndim != 1 or times.shape != front.shape:
        raise ValueError(f"times and front must be 1D and of the same length (got {times.shape}, {front.shape})")
    if times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("times must be finite and not empty")
    if np.any(np.diff(times) <= 0):
        raise ValueError("times must increase strictly")
    if not np.isfinite(front).any():
        raise ValueError("the front is undefined at every written time")
    if not np.isfinite(x0):
        raise ValueError(f"x0 must be finite (got {x0})")
    if not (np.isfinite(speed) and speed > 0):
        raise ValueError(f"the speed must be positive (got {speed})")
    if not (np.isfinite(reaction_time) and reaction_time >= 0):
        raise ValueError(f"the reaction time must be zero or positive (got {reaction_time})")


def min_safe_distance(times: np.ndarray, front: np.ndarray, x0: float, speed: float,
                      reaction_time: float = 0.0) -> Escape:
    """d_min and t* for a front written at ``times``.

    The runner escapes only if they start farther than d_min; the front
    touches a runner who starts at d_min at t*.

    Args:
        times: Written times [s], strictly increasing.
        front: Front position x_f [m] at ``times``; NaN (or any value that is
            not finite) where there is none.
        x0: Face of the liquid column at t = 0 [m], where d is counted from.
        speed: Speed of the runner v [m/s].
        reaction_time: t_r [s] after t = 0 at which the runner starts.

    Raises:
        ValueError: On inputs of the wrong shape, times that do not increase,
            a front that is NaN everywhere, an x0 that is not finite, a speed
            that is not positive or a reaction time that is negative (or not
            finite).
    """
    times = np.asarray(times, dtype=float)
    front = np.asarray(front, dtype=float)
    _check(times, front, x0, speed, reaction_time)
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


# --- Runs: the fronts of the written times, summary, table and figures -------

CURVE_STEP = 0.1  # [s] step of the curve d_min(t_r)
CURVE_DEPTH = 0.25  # [m] front of the runner figure (the main front of #16)
RUNNER_END = 20.0  # [s] shortest time axis of the runner figure
RUNNER_TICK = 5.0  # [s] a longer axis ends on a multiple of this, at least 1 s after the latest t*
SEXES = ("men", "women")


@dataclass(frozen=True)
class RunFronts:
    """Fronts of one run at its written times.

    Attributes:
        case: Case directory as given.
        variant: ``viscosityVariant`` of the case (None if absent).
        mu0: Liquid viscosity mu0 [Pa s].
        geometry: "wedge" or "slice" of the real tank, None otherwise.
        x0: Face of the liquid column at t = 0 [m] (``CaseInfo.x_dam``).
        times: Written times [s].
        fronts: Depth threshold [m] -> front x_f [m] at ``times`` (NaN where
            no column is that deep), as ``post.metrics.front_position``.
    """

    case: str
    variant: str | None
    mu0: float
    geometry: str | None
    x0: float
    times: np.ndarray
    fronts: dict[float, np.ndarray] = field(default_factory=dict)

    @property
    def label(self) -> str:
        return f"{self.variant or Path(self.case).name} ({self.mu0:g} Pa s)"


def read_fronts(path: Path, info: CaseInfo | None = None) -> RunFronts:
    """Fronts at ``post.metrics.FRONT_DEPTH`` and ``FRONT_DEPTH_THIN``.

    Only alpha.water is read; the depth and the front are those of
    ``post.frames.Frame.depth`` and ``post.metrics.front_position``. A caller
    that has loaded the case already passes its ``info``, so the grid and the
    time directories are read once.
    """
    from post.foamio import field_path, read_entry, read_internal_field, read_text
    from post.frames import LIQUID, load_case
    from post.metrics import FRONT_DEPTH, FRONT_DEPTH_THIN, READ_THREADS

    if info is None:
        info = load_case(path)
    grid = info.grid
    depths = (FRONT_DEPTH, FRONT_DEPTH_THIN)

    def fronts(name: str) -> list[float]:
        alpha = grid.to_2d(read_internal_field(field_path(path / name, LIQUID), grid.n_cells))
        h = grid.column_sum(np.clip(alpha, 0.0, 1.0))
        return [float(grid.x[h >= d].max()) if (h >= d).any() else float("nan") for d in depths]

    with ThreadPoolExecutor(max_workers=READ_THREADS) as pool:
        rows = np.array(list(pool.map(fronts, info.times)))
    try:
        variant = read_entry(read_text(path / "constant" / "transportProperties"), "viscosityVariant")
    except KeyError:
        variant = None
    return RunFronts(
        case=str(path), variant=variant, mu0=info.mu0_liquid, geometry=info.geometry, x0=info.x_dam,
        times=np.array([float(n) for n in info.times]),
        fronts={d: rows[:, i] for i, d in enumerate(depths)},
    )


def reaction_curve() -> np.ndarray:
    """Reaction times [s] of the curve: ``REACTION_CURVE`` in steps of ``CURVE_STEP``."""
    lo, hi = REACTION_CURVE
    return np.linspace(lo, hi, int(round((hi - lo) / CURVE_STEP)) + 1)


def summarise(run: RunFronts) -> dict:
    """d_min and t* of a run: quoted t_r, range ends and curve, per front and speed."""
    curve = reaction_curve()
    fronts = {}
    for depth, front in run.fronts.items():
        if not np.isfinite(front).any():
            fronts[f"{depth:g}"] = None
            continue
        per_sex = {}
        for sex in SEXES:
            v = mean_speed(SPRINT_T50[sex])
            quoted = min_safe_distance(run.times, front, run.x0, v, REACTION_TIME)
            ends = [min_safe_distance(run.times, front, run.x0, v, tr) for tr in REACTION_RANGE]
            distance, time = min_safe_distance_curve(run.times, front, run.x0, v, curve)
            per_sex[sex] = {
                "speed": v,
                "quoted": {"reaction_time": REACTION_TIME, "distance": quoted.distance, "time": quoted.time},
                "range": [{"reaction_time": tr, "distance": e.distance, "time": e.time}
                          for tr, e in zip(REACTION_RANGE, ends)],
                "curve": {"reaction_time": curve.tolist(), "distance": distance.tolist(), "time": time.tolist()},
            }
        fronts[f"{depth:g}"] = per_sex
    return {"case": Path(run.case).name, "variant": run.variant, "mu0": run.mu0, "geometry": run.geometry,
            "x0": run.x0, "fronts": fronts}


def summary(runs: list[RunFronts]) -> dict:
    """The JSON of ``--json``: the inputs and ``summarise`` of each run."""
    return {
        "inputs": {
            "run_distance": RUN_DISTANCE, "sprint_t50": SPRINT_T50, "reaction_time": REACTION_TIME,
            "reaction_range": list(REACTION_RANGE), "reaction_curve": list(REACTION_CURVE),
            "curve_step": CURVE_STEP, "front_depths": [float(d) for d in runs[0].fronts] if runs else [],
        },
        "runs": [summarise(r) for r in runs],
    }


def table(summaries: list[dict]) -> str:
    """Markdown table: d_min (t*) at the quoted t_r and its range, per front and speed."""
    depths = list(summaries[0]["fronts"])
    head = ["Run", "Variant", "mu0 [Pa s]"] + [f"h >= {d} m, 50 m in {SPRINT_T50[s]:g} s" for d in depths for s in SEXES]
    rows = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for s in summaries:
        cells = [s["case"], s["variant"] or "–", f"{s['mu0']:g}"]
        for d in depths:
            for sex in SEXES:
                r = (s["fronts"][d] or {}).get(sex)
                if r is None:
                    cells.append("–")
                    continue
                q, (lo, hi) = r["quoted"], r["range"]
                cells.append(f"{q['distance']:.1f} (t* {q['time']:g} s); {lo['distance']:.1f}–{hi['distance']:.1f}")
        rows.append("| " + " | ".join(cells) + " |")
    note = (f"d_min [m] at t_r = {REACTION_TIME:g} s (t*: front closest); "
            f"after the semicolon t_r = {REACTION_RANGE[0]:g} and {REACTION_RANGE[1]:g} s")
    return note + "\n\n" + "\n".join(rows)


def _figure(salt: str, size: tuple[float, float], rows: int, cols: int):
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.figure import Figure

    from post import plot as pp

    mpl.rcParams.update(pp._RC)
    mpl.rcParams["svg.hashsalt"] = salt
    fig = Figure(figsize=size, facecolor=pp.SURFACE)
    return fig, fig.subplots(rows, cols, sharex=True, sharey=True, squeeze=False)


def _styles(runs: list[RunFronts]) -> tuple[list[str], list[dict]]:
    """Legend label and line style of each run of the curves.

    The colour tells the viscosity, as in ``post.metrics``. Runs of the same
    viscosity (Step 4 and 5, the mesh checks) differ in the pattern: the first
    one given is solid, each other one dashed in its own pattern. A label that
    two runs share names the case instead of the variant.
    """
    from collections import Counter

    from post.metrics import _MESH_DASHES, ramp_colours

    levels = sorted({r.mu0 for r in runs})
    ramp = ramp_colours(len(levels))
    shared = Counter(r.label for r in runs)
    labels, styles, seen = [], [], Counter()
    for r in runs:
        labels.append(r.label if shared[r.label] == 1 else f"{Path(r.case).name} ({r.mu0:g} Pa s)")
        style: dict = {"color": ramp[levels.index(r.mu0)]}
        if k := seen[r.mu0]:
            style["ls"] = _MESH_DASHES[(k - 1) % len(_MESH_DASHES)]
        seen[r.mu0] += 1
        styles.append(style)
    return labels, styles


def plot_curves(runs: list[RunFronts], out: Path) -> None:
    """d_min(t_r) of each run: rows the fronts, columns the speeds."""
    from post import plot as pp
    from post.metrics import _save

    order = sorted(range(len(runs)), key=lambda i: runs[i].mu0)
    labels, styles = _styles(runs)
    depths = list(runs[0].fronts)
    curve = reaction_curve()
    fig, axes = _figure("escape-curve", (pp.FIG_WIDTH, 7.2), len(depths), len(SEXES))
    for row, depth in enumerate(depths):
        for col, sex in enumerate(SEXES):
            ax = axes[row, col]
            v = mean_speed(SPRINT_T50[sex])
            ax.axvspan(*REACTION_RANGE, color=pp.NEUTRAL, lw=0, zorder=0)
            ax.axvline(REACTION_TIME, color=pp.INK_MUTED, lw=0.8, ls=pp.DASH)
            for i in order:
                run = runs[i]
                if not np.isfinite(run.fronts[depth]).any():
                    continue
                distance, _ = min_safe_distance_curve(run.times, run.fronts[depth], run.x0, v, curve)
                ax.plot(curve, distance, lw=1.8, label=labels[i], **styles[i])
            ax.set_title(f"front at h ≥ {depth:g} m, 50 m in {SPRINT_T50[sex]:g} s ({v:.2f} m/s)",
                         fontsize=9, color=pp.INK_SECONDARY)
            ax.grid(True, color=pp.GRIDLINE, linewidth=0.6)
            if row == len(depths) - 1:
                ax.set_xlabel("reaction time t_r [s]")
            if col == 0:
                ax.set_ylabel("boundary distance d_min [m]")
    axes[0, 0].set_xlim(*REACTION_CURVE)
    axes[0, 0].set_ylim(bottom=0)
    from matplotlib.patches import Patch

    handles, _ = axes[0, 0].get_legend_handles_labels()
    handles.append(Patch(facecolor=pp.NEUTRAL, edgecolor=pp.AXIS, lw=0.6,
                         label=f"t_r {REACTION_RANGE[0]:g}–{REACTION_RANGE[1]:g} s (dashed: {REACTION_TIME:g} s)"))
    # Inside the first panel: its upper left stays empty, the curves rise with t_r
    axes[0, 0].legend(handles=handles, loc="upper left", fontsize=7.5, frameon=False)
    _save(fig, runs, out)


def plot_runner(run: RunFronts, out: Path) -> None:
    """Fronts of one run against the runners who start at d_min of the front at ``CURVE_DEPTH``.

    The time axis runs to ``RUNNER_END``, or further when a runner is touched
    later, so that both t* lie on it.
    """
    from post import plot as pp
    from post.metrics import _save

    fig, axes = _figure("escape-runner", (pp.FIG_WIDTH, 4.6), 1, 1)
    ax = axes[0, 0]
    t = run.times
    speeds = [mean_speed(SPRINT_T50[sex]) for sex in SEXES]
    escapes = [min_safe_distance(t, run.fronts[CURVE_DEPTH], run.x0, v, REACTION_TIME) for v in speeds]
    end = max(RUNNER_END, RUNNER_TICK * math.ceil((max(e.time for e in escapes) + 1.0) / RUNNER_TICK))
    keep = t <= end
    for depth, ls in zip(run.fronts, ("-", pp.DASH)):
        ax.plot(t[keep], run.fronts[depth][keep] - run.x0, color=pp.SERIES, lw=2.0, ls=ls,
                label=f"front at h ≥ {depth:g} m")
    tt = np.array([0.0, REACTION_TIME, end])  # the runner's corners
    for sex, v, esc, colour, ls in zip(SEXES, speeds, escapes, (pp.INK, pp.INK_SECONDARY),
                                       ("-", (0, (6, 2, 1.5, 2)))):
        ax.plot(tt, esc.distance + runner_distance(tt, v, REACTION_TIME), color=colour, lw=1.4, ls=ls,
                label=f"runner, 50 m in {SPRINT_T50[sex]:g} s, from d_min = {esc.distance:.1f} m")
        ax.plot([esc.time], [esc.distance + float(runner_distance(esc.time, v, REACTION_TIME))], "o",
                color=colour, ms=4)
    ax.axvline(REACTION_TIME, color=pp.INK_MUTED, lw=0.8, ls=pp.DASH)
    ax.text(REACTION_TIME + 0.2, 0.97, f"t_r = {REACTION_TIME:g} s", transform=ax.get_xaxis_transform(),
            color=pp.INK_SECONDARY, va="top", fontsize=8)
    ax.set(xlim=(0, end), ylim=(0, None), xlabel="time [s]",
           ylabel="distance from the tank wall [m]")
    ax.grid(True, color=pp.GRIDLINE, linewidth=0.6)
    ax.set_title(f"{run.label}; runners from d_min, touched by the front at t* (dots)", fontsize=9,
                 color=pp.INK_SECONDARY)
    # Lower right: the fronts level off below the runners there
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    _save(fig, [run], out)


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.escape", description=__doc__.split("\n")[0])
    p.add_argument("cases", type=Path, nargs="+", help="case directories with results")
    p.add_argument("--json", type=Path, help="write the summary with the curves d_min(t_r) as JSON")
    p.add_argument("--curve", type=Path, help="plot d_min(t_r) of every run to this file")
    p.add_argument("--runner", type=Path, help="plot the fronts of one run against the runners to this file")
    p.add_argument("--runner-variant", default="central",
                   help="viscosityVariant of the run of --runner (default central)")
    p.add_argument("--require-finished", action="store_true",
                   help="fail before any output unless every run finished (as post.metrics)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    from post.metrics import check_finished

    args = parse_args(argv)
    errors = check_finished(args.cases) if args.require_finished else []
    runner_ok = [c for c in args.cases if _variant(c) == args.runner_variant]
    if args.runner and len(runner_ok) != 1:
        errors.append(f"--runner needs exactly one case of variant {args.runner_variant} "
                      f"(got {len(runner_ok)})")
    if errors:
        for line in errors:
            print(f"Error: {line}", file=sys.stderr)
        return 1
    runs = [read_fronts(c) for c in args.cases]
    data = summary(runs)
    print(table(data["runs"]))
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
        print(f"\nwrote {args.json}")
    if args.curve:
        plot_curves(runs, args.curve)
        print(f"wrote {args.curve}")
    if args.runner:
        plot_runner(next(r for r in runs if r.variant == args.runner_variant), args.runner)
        print(f"wrote {args.runner}")
    return 0


def _variant(case: Path) -> str | None:
    from post.foamio import read_entry, read_text

    try:
        return read_entry(read_text(case / "constant" / "transportProperties"), "viscosityVariant")
    except (KeyError, FileNotFoundError):
        return None


if __name__ == "__main__":
    sys.exit(main())
