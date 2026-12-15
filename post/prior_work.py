"""Fronts of the real tank against the accounts and the prior work of the flood.

Two comparisons, both from the fronts of ``post.escape.read_fronts``
(alpha.water only; the last column at least 0.25 m or 0.1 m deep):

- **Front speed.** The speed of each front between two written times,
  u = (x_f(t_b) - x_f(t_a)) / (t_b - t_a), with x_f the farthest the front
  has reached so far (``farthest_so_far``), against the 35 mph (15.6 m/s) of
  the historical accounts and the speeds at the start that Sharp, Kennedy &
  Rubinstein (2016) estimate for an axisymmetric gravity current, 15.5 m/s
  (Huppert & Simpson 1980) and 17.0 m/s (von Kármán 1940). The front moves
  by whole cells, so u comes in steps of the cell width over the write
  interval (``speed_step`` of the summary), and it is a mean over that
  interval, not the largest speed within it. The farthest front so far is
  used because a front goes back once the layer behind it thins below its
  depth (README, "Fronts of a thin layer"), which is not a motion of the
  liquid: at 0.25 m in the thin wedges it falls back by up to 16 m in 0.5 s.
- **Radius.** The front at 0.1 m of the wedges against time, with the radii
  that Sharp et al. plot for their inertial and viscous models and the radius
  of a circle of the area that Ward (2017) shows as flooded. Both were read
  off by us; the values and what they mean are on the wiki page "Prior work
  on the flood". Neither is a front at a depth of 0.1 m: Sharp et al.'s
  viscous radius is the nose of Huppert's (1982) current, and Ward's area
  includes the buildings, the hill and the loss into the harbour.

Command line (host: uv; reads alpha.water of every written time)::

    python -m post.prior_work CASE [CASE ...] [--json FILE] [--speed FILE]
        [--radius FILE] [--require-finished]

prints the peak speeds and the radii at the times of the prior work, and
writes them as JSON, the speeds of every run as a figure, and the radii of
the wedges as a second figure.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from post.escape import RunFronts

MPH = 0.44704  # [m/s] one mile per hour (exact)
HISTORICAL_MPH = 35.0  # the speed of the wave in the historical accounts
HISTORICAL_SPEED = HISTORICAL_MPH * MPH  # [m/s], 15.6 m/s
# [m/s] Sharp et al. (2016), slides: speed at the start of an axisymmetric current
SHARP_SPEEDS = (("Huppert & Simpson (1980)", 15.5), ("von Kármán (1940)", 17.0))
# Sharp et al. (2016), slides, read off by us: (model, t [s], radius [m]);
# "~35 s" is the start of their viscous curve
SHARP_RADII = (
    ("inertial", 35.0, 118.0),
    ("viscous", 35.0, 77.0),
    ("viscous", 3600.0, 141.0),
    ("viscous", 2.8 * 3600.0, 160.0),
)
# Ward (2017), map clip, read off by us: (t [s], flooded area [m^2])
WARD_AREAS = (
    (3.0, 0.002e6), (6.0, 0.004e6), (11.0, 0.008e6), (26.0, 0.011e6),
    (52.0, 0.015e6), (312.0, 0.020e6), (612.0, 0.020e6),
)
PEAK_TOLERANCE = 1e-3  # [m/s] far below a step of one cell per written interval
SPEED_DEPTHS = (0.25, 0.1)  # [m] post.metrics.FRONT_DEPTH, FRONT_DEPTH_THIN
RADIUS_DEPTH = 0.1  # [m] the front of the radius figure (the distance reached, README)
SPEED_T_MAX = 12.0  # [s] time axis of the speed figure
RADIUS_T = (0.5, 3.0 * 3600.0)  # [s] time axis of the radius figure (log)


@dataclass(frozen=True)
class Run:
    """Fronts of a run with what the comparisons need of its case.

    Attributes:
        fronts: Fronts at the written times (``post.escape.read_fronts``).
        dx: Cell width along x at the front [m] (the median width).
        ritter_speed: Ritter's front speed 2 sqrt(g H) of the column [m/s].
        axisymmetric: Whether the grid is a wedge (x is the radius), as
            ``post.metrics`` tells it from the mesh points.
    """

    fronts: RunFronts
    dx: float
    ritter_speed: float
    axisymmetric: bool

    @property
    def case(self) -> str:
        return self.fronts.case


def farthest_so_far(front: np.ndarray) -> np.ndarray:
    """Running maximum of a front [m]; NaN until the first written front."""
    return np.fmax.accumulate(np.asarray(front, dtype=float))


def interval_speeds(times: np.ndarray, front: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Speed of a front between consecutive written times.

    Args:
        times: Written times [s], increasing.
        front: Front at ``times`` [m]; NaN where no column is deep enough.

    Returns:
        Start and end of each interval [s] and the mean speed over it [m/s],
        NaN where the front is missing at either end.

    Raises:
        ValueError: If the arrays differ in length, have fewer than two
            entries, or the times do not increase.
    """
    t = np.asarray(times, dtype=float)
    x = np.asarray(front, dtype=float)
    if t.shape != x.shape or t.ndim != 1 or t.size < 2:
        raise ValueError(f"need two 1D series of the same length, at least 2 (got {t.shape} and {x.shape})")
    if not np.all(np.diff(t) > 0):
        raise ValueError("the written times must increase")
    return t[:-1], t[1:], np.diff(x) / np.diff(t)


def peak_speed(t_a: np.ndarray, t_b: np.ndarray, u: np.ndarray, tolerance: float = PEAK_TOLERANCE) -> dict | None:
    """Largest speed and its first interval; None if no speed is known.

    Speeds within ``tolerance`` of the largest count as equal to it: the
    written cell centres carry rounding noise of about 1e-5 m, so two
    intervals over the same number of cells differ in the last digits, and
    the first of them is kept.
    """
    finite = np.isfinite(u)
    if not finite.any():
        return None
    k = int(np.flatnonzero(finite & (u >= np.max(u[finite]) - tolerance))[0])
    return {"speed": float(u[k]), "start": float(t_a[k]), "end": float(t_b[k])}


def spans_at_least(t_a: np.ndarray, t_b: np.ndarray, u: np.ndarray, threshold: float) -> list[list[float]]:
    """Spans [start, end] [s] over which the speed is at least ``threshold``.

    Adjacent intervals at or above it are merged into one span.
    """
    spans: list[list[float]] = []
    for a, b, v in zip(t_a, t_b, u):
        if not (np.isfinite(v) and v >= threshold):
            continue
        if spans and math.isclose(spans[-1][1], a):
            spans[-1][1] = float(b)
        else:
            spans.append([float(a), float(b)])
    return spans


def equivalent_radius(area: float) -> float:
    """Radius [m] of a circle of ``area`` [m^2]."""
    if area < 0:
        raise ValueError(f"an area cannot be negative (got {area:g} m²)")
    return math.sqrt(area / math.pi)


def radius_at(times: np.ndarray, front: np.ndarray, t: float) -> float | None:
    """Front at time ``t``, linear between the written times as in ``post.escape``.

    None if ``t`` lies outside the written times or the front is missing at
    either written time around it.
    """
    times = np.asarray(times, dtype=float)
    front = np.asarray(front, dtype=float)
    if not times[0] <= t <= times[-1]:
        return None
    k = int(np.searchsorted(times, t))
    if times[k] == t:
        return float(front[k]) if np.isfinite(front[k]) else None
    pair = front[k - 1:k + 1]
    if not np.isfinite(pair).all():
        return None
    return float(np.interp(t, times[k - 1:k + 1], pair))


def comparison_times() -> list[float]:
    """Times [s] of the radii of the prior work, each once, in order."""
    return sorted({t for _, t, _ in SHARP_RADII} | {t for t, _ in WARD_AREAS})


def summarise(run: Run) -> dict:
    """Peak speeds, spans at the historical speed and, for a wedge, the radii."""
    f = run.fronts
    write = float(np.median(np.diff(f.times)))
    fronts = {}
    for depth in SPEED_DEPTHS:
        t_a, t_b, u = interval_speeds(f.times, farthest_so_far(f.fronts[depth]))
        fronts[f"{depth:g}"] = {
            "peak": peak_speed(t_a, t_b, u),
            "at_least_historical": spans_at_least(t_a, t_b, u, HISTORICAL_SPEED),
        }
    out = {
        "case": Path(f.case).name, "variant": f.variant, "mu0": f.mu0, "geometry": f.geometry,
        "x0": f.x0, "speed_step": run.dx / write, "fronts": fronts,
    }
    if run.axisymmetric:
        out["radius"] = {f"{t:g}": radius_at(f.times, f.fronts[RADIUS_DEPTH], t) for t in comparison_times()}
    return out


def summary(runs: list[Run]) -> dict:
    """Inputs of the comparisons and the summary of every run."""
    return {
        "inputs": {
            "historical_speed": {"mph": HISTORICAL_MPH, "m_per_s": HISTORICAL_SPEED},
            "sharp_speeds": [{"estimate": name, "m_per_s": v} for name, v in SHARP_SPEEDS],
            "sharp_radii": [{"model": m, "t": t, "radius": r} for m, t, r in SHARP_RADII],
            "ward": [{"t": t, "area": a, "equivalent_radius": equivalent_radius(a)} for t, a in WARD_AREAS],
            "speed_depths": list(SPEED_DEPTHS),
            "radius_depth": RADIUS_DEPTH,
        },
        "runs": [summarise(r) for r in runs],
    }


def _peak(p: dict | None) -> str:
    return "–" if p is None else f"{p['speed']:.1f} ({p['start']:g}–{p['end']:g} s)"


def _spans(spans: list[list[float]]) -> str:
    return ", ".join(f"{a:g}–{b:g} s" for a, b in spans) or "–"


def table(summaries: list[dict]) -> str:
    """Peak speeds and the spans at the historical speed, then the radii, as Markdown."""
    head = ["Run", "mu0 [Pa s]", "step [m/s]"] + [
        f"{what}, h ≥ {d:g} m" for d in SPEED_DEPTHS for what in ("peak [m/s]", f"≥ {HISTORICAL_SPEED:.1f} m/s")]
    rows = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    names = _names([(s["geometry"], s["variant"], s["case"]) for s in summaries])
    for s, name in zip(summaries, names):
        cells = [f"{s['geometry'] or ''} {name}".strip(), f"{s['mu0']:g}", f"{s['speed_step']:.2f}"]
        for d in SPEED_DEPTHS:
            front = s["fronts"][f"{d:g}"]
            cells += [_peak(front["peak"]), _spans(front["at_least_historical"])]
        rows.append("| " + " | ".join(cells) + " |")
    wedges = [s for s in summaries if "radius" in s]
    if wedges:
        times = comparison_times()
        rows += ["", f"Front at h ≥ {RADIUS_DEPTH:g} m of the wedges [m] at the times of the prior work:", "",
                 "| Wedge | " + " | ".join(f"{t:g} s" for t in times) + " |", "|" + "---|" * (len(times) + 1)]
        wedge_names = _names([(s["geometry"], s["variant"], s["case"]) for s in wedges])
        for s, name in zip(wedges, wedge_names):
            rows.append(f"| {name} | "
                        + " | ".join("–" if s["radius"][f"{t:g}"] is None else f"{s['radius'][f'{t:g}']:.1f}"
                                     for t in times) + " |")
    return "\n".join(rows)


def _names(runs: list[tuple[str | None, str | None, str]]) -> list[str]:
    """Name of each run: its variant, or its case where two runs of the same geometry share the variant.

    Each run is given as (geometry, variant, case), so a mesh check next to
    its run gets its own row and legend entry.
    """
    from collections import Counter

    shared = Counter((g, v) for g, v, _ in runs)
    return [v if v and shared[(g, v)] == 1 else Path(c).name for g, v, c in runs]


def _styles(runs: list[Run]) -> list[dict]:
    """Colour by viscosity, as in ``post.metrics``; a slice is dashed and thinner.

    A run of the same geometry and viscosity as an earlier one (a mesh check)
    gets a dash pattern of ``post.metrics``; a wedge starts after the pattern
    of the slice, so a mesh check of a wedge is not drawn like a slice.
    """
    from collections import Counter

    from post.metrics import _MESH_DASHES, ramp_colours

    levels = sorted({r.fronts.mu0 for r in runs})
    ramp = ramp_colours(len(levels))
    styles, seen = [], Counter()
    for r in runs:
        style: dict = {"color": ramp[levels.index(r.fronts.mu0)], "lw": 1.5}
        if not r.axisymmetric:
            style.update(ls=(0, (4, 2)), lw=1.3)
        key = (r.axisymmetric, r.fronts.mu0)
        if k := seen[key]:
            style.update(ls=_MESH_DASHES[(k + (not r.axisymmetric)) % len(_MESH_DASHES)], lw=1.3)
        seen[key] += 1
        styles.append(style)
    return styles


def _labels(runs: list[Run]) -> list[str]:
    """Legend label of each run, with the case where ``_names`` falls back to it."""
    names = _names([(r.fronts.geometry, r.fronts.variant, r.fronts.case) for r in runs])
    return [f"{r.fronts.geometry + ' ' if r.fronts.geometry else ''}{name} ({r.fronts.mu0:g} Pa s)"
            for r, name in zip(runs, names)]


def plot_speed(runs: list[Run], out: Path) -> None:
    """Front speed against time, one panel per front depth."""
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    from post import plot as pp
    from post.metrics import _save

    mpl.rcParams.update(pp._RC)
    mpl.rcParams["svg.hashsalt"] = "boston-molasses-front-speed"
    fig = Figure(figsize=(8.0, 6.4), facecolor=pp.SURFACE)
    axes = fig.subplots(len(SPEED_DEPTHS), 1, sharex=True, sharey=True)
    styles, labels = _styles(runs), _labels(runs)
    planar = [r for r in runs if not r.axisymmetric]
    lo, hi = min(v for _, v in SHARP_SPEEDS), max(v for _, v in SHARP_SPEEDS)
    for ax, depth in zip(axes, SPEED_DEPTHS):
        ax.axhspan(lo, hi, color=pp.NEUTRAL, lw=0, zorder=0)
        ax.axhline(HISTORICAL_SPEED, color=pp.INK, lw=1.0, zorder=1)
        if planar:
            ax.axhline(planar[0].ritter_speed, color=pp.REFERENCE, lw=1.0, ls=pp.DASH, zorder=1)
        for r, style, label in zip(runs, styles, labels):
            t_a, t_b, u = interval_speeds(r.fronts.times, farthest_so_far(r.fronts.fronts[depth]))
            keep = t_a < SPEED_T_MAX
            # Each interval's mean speed holds over the interval
            ax.step(np.r_[t_a[keep], t_b[keep][-1]], np.r_[u[keep], u[keep][-1]], where="post",
                    label=label, zorder=2, **style)
        ax.set(xlim=(0, SPEED_T_MAX), ylim=(0, 26), ylabel=f"front speed, depth ≥ {depth:g} m [m/s]")
        ax.grid(True, color=pp.GRIDLINE, lw=0.6)
        ax.annotate(f"{HISTORICAL_MPH:g} mph = {HISTORICAL_SPEED:.1f} m/s, the historical accounts",
                    (SPEED_T_MAX * 0.99, hi), xytext=(0, 2), textcoords="offset points",
                    ha="right", va="bottom", color=pp.INK, fontsize=8)
        if planar:
            ax.annotate(f"Ritter 2√(gH) = {planar[0].ritter_speed:.1f} m/s (planar, frictionless)",
                        (SPEED_T_MAX * 0.99, planar[0].ritter_speed), xytext=(0, 2), textcoords="offset points",
                        ha="right", va="bottom", color=pp.INK_SECONDARY, fontsize=8)
    axes[-1].set_xlabel("time [s]")
    handles, _ = axes[0].get_legend_handles_labels()
    handles.append(Patch(color=pp.NEUTRAL, label=f"Sharp et al. (2016): {lo:g}–{hi:g} m/s at the start"))
    axes[0].legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.02), fontsize=7.5,
                   ncols=3, frameon=False)
    steps = sorted({round(r.dx / float(np.median(np.diff(r.fronts.times))), 2) for r in runs})
    axes[0].annotate(f"speed of the farthest front so far, the mean between written times:\n"
                     f"steps of one cell per interval ({', '.join(f'{s:g}' for s in steps)} m/s)",
                     (0.01, 0.9), xycoords="axes fraction", ha="left", va="top",
                     color=pp.INK_SECONDARY, fontsize=7.5)
    _save(fig, runs, out)


def plot_radius(runs: list[Run], out: Path) -> None:
    """Front at 0.1 m of the wedges against time (log), with the radii of the prior work."""
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    from post import plot as pp
    from post.metrics import _save

    wedges = [r for r in runs if r.axisymmetric]
    if not wedges:
        raise ValueError("the radius figure needs at least one wedge")
    mpl.rcParams.update(pp._RC)
    mpl.rcParams["svg.hashsalt"] = "boston-molasses-radius-prior-work"
    fig = Figure(figsize=(8.0, 4.8), facecolor=pp.SURFACE)
    ax = fig.subplots()
    for r, style, label in zip(wedges, _styles(wedges), _labels(wedges)):
        t = r.fronts.times
        keep = t >= RADIUS_T[0]
        ax.plot(t[keep], r.fronts.fronts[RADIUS_DEPTH][keep], label=label, **style)
    end = max(float(r.fronts.times[-1]) for r in wedges)
    ax.axvline(end, color=pp.AXIS, lw=0.8)
    ax.annotate(f"runs end ({end:g} s)", (end, 2), xytext=(-3, 0), textcoords="offset points",
                rotation=90, ha="right", va="bottom", color=pp.INK_SECONDARY, fontsize=8)
    x0 = wedges[0].fronts.x0
    ax.axhline(x0, color=pp.AXIS, lw=0.8)
    ax.annotate(f"tank wall ({x0:g} m)", (RADIUS_T[1], x0), xytext=(0, 2), textcoords="offset points",
                ha="right", va="bottom", color=pp.INK_SECONDARY, fontsize=8)
    marker = {"color": pp.INK, "ls": "none", "ms": 6, "zorder": 3}
    viscous = [(t, r) for m, t, r in SHARP_RADII if m == "viscous"]
    ax.plot(*zip(*viscous), marker="o", mfc=pp.SURFACE, **marker)
    ax.plot(*zip(*[(t, r) for m, t, r in SHARP_RADII if m == "inertial"]), marker="^", mfc=pp.INK, **marker)
    ax.plot([t for t, _ in WARD_AREAS], [equivalent_radius(a) for _, a in WARD_AREAS], marker="s",
            mfc=pp.INK_MUTED, mec=pp.INK_MUTED, **{**marker, "color": pp.INK_MUTED})
    ax.set(xscale="log", xlim=RADIUS_T, ylim=(0, 180), xlabel="time [s] (log)",
           ylabel=f"radius: front at depth ≥ {RADIUS_DEPTH:g} m [m]")
    ax.set_xticks([1, 10, 60, 600, 3600, 10800], ["1", "10", "1 min", "10 min", "1 h", "3 h"])
    ax.grid(True, color=pp.GRIDLINE, lw=0.6)
    handles, _ = ax.get_legend_handles_labels()
    handles += [
        Line2D([], [], color=pp.INK, marker="o", mfc=pp.SURFACE, ls="none",
               label="Sharp et al. (2016), viscous model, nose (read off)"),
        Line2D([], [], color=pp.INK, marker="^", ls="none",
               label="Sharp et al. (2016), inertial model at 35 s (read off)"),
        Line2D([], [], color=pp.INK_MUTED, marker="s", ls="none",
               label="Ward (2017): radius of a circle of the flooded area (read off)"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.02), fontsize=7.5, ncols=2,
              frameon=False)
    _save(fig, wedges, out)


def read_run(path: Path) -> Run:
    """Fronts of a case and its cell width and Ritter speed; the case is loaded once."""
    from post.escape import read_fronts
    from post.frames import load_case

    info = load_case(path)
    fronts = read_fronts(path, info)
    dx = float(np.median(np.diff(np.unique(info.grid.x))))
    return Run(fronts=fronts, dx=dx, ritter_speed=info.front_speed, axisymmetric=info.grid.axisymmetric)


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.prior_work", description=__doc__.split("\n")[0])
    p.add_argument("cases", type=Path, nargs="+", help="case directories with results")
    p.add_argument("--json", type=Path, help="write the summary as JSON")
    p.add_argument("--speed", type=Path, help="plot the front speeds of every run to this file")
    p.add_argument("--radius", type=Path, help="plot the radii of the wedges against the prior work to this file")
    p.add_argument("--require-finished", action="store_true",
                   help="fail before any output unless every run finished (as post.metrics)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    from post.metrics import check_finished

    args = parse_args(argv)
    errors = check_finished(args.cases) if args.require_finished else []
    if errors:
        for line in errors:
            print(f"Error: {line}", file=sys.stderr)
        return 1
    runs = [read_run(c) for c in args.cases]
    if args.radius and not any(r.axisymmetric for r in runs):
        print("Error: --radius needs at least one wedge", file=sys.stderr)
        return 1
    data = summary(runs)
    print(table(data["runs"]))
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
        print(f"\nwrote {args.json}")
    if args.speed:
        plot_speed(runs, args.speed)
        print(f"wrote {args.speed}")
    if args.radius:
        plot_radius(runs, args.radius)
        print(f"wrote {args.radius}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
