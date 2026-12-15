"""Side view of the collapse of the real tank: runs stacked, with the speed of their fronts.

Usage (from the project root; ``make anim-collapse`` wraps this):

    uv run python -m post.collapse CASE [CASE ...] [--t-max 10] [--x-max 130] [--speed-max 20] [...]

Clip A of #13. Each run is a strip at true scale (no vertical exaggeration),
the liquid coloured by its speed on one fixed scale for all runs and frames,
with a mark at its front at a depth of 0.1 m. Below the strips, the speed of
the farthest front so far at that depth, the mean over each interval of
``SPEED_WINDOW``, the definition of ``post.prior_work`` and of the README
(where the 600 s runs are written every 0.5 s), against the 35 mph of the
accounts, with a cursor at the time of the frame.

The runs must have written the same times up to ``--t-max``, every multiple of
``SPEED_WINDOW`` among them; the dense reruns of 0-30 s write every 0.02 s. The
frames are rendered once at ``--dpi``. One mp4 is encoded per ``--speed`` (e.g.
1 and 0.5 for real time and half speed), padded to even pixel sizes, and the
GIF for the README from the same frames at the first speed, from the first
frame to the last (0 and ``--t-max``).
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from post.animate import FRAME_PATTERN, GIF_SIZE_BUDGET, encode_gif, encode_mp4
from post.frames import CaseInfo, load_case, load_frame
from post.metrics import FRONT_DEPTH_THIN as FRONT_DEPTH  # [m] the front of the README's speeds and radii

SPEED_WINDOW = 0.5  # [s] interval of the front speed: the written interval of the 600 s runs
TIME_TOLERANCE = 1e-6  # [s] written times that differ by less are the same
T_MAX = 10.0  # [s] end of the clip (default)
X_MAX = 130.0  # [m] right end of the strips (default): the front at 0.1 m of 3.7 Pa s is at 119 m at 10 s
SPEED_MAX = 20.0  # [m/s] top of the colour scale and of the speed axis (default)

# Layout [in], as post.plot where it shares a meaning
SPEED_PANEL = 1.6
AXIS_LABEL = 0.62  # below the last strip, for its x label
LINE_WIDTHS = (1.4, 2.8)  # [pt] of the darkest and the lightest run: a thin line on a thick one stays visible
TANK_LABEL = "tank wall"


@dataclass(frozen=True)
class Run:
    """A run cut to the clip, with its front and the speed of its front.

    Attributes:
        info: Case of the run, with ``times`` cut to the clip.
        name: Variant of the run, or its case where two runs share the variant.
        front: Front at ``FRONT_DEPTH`` at ``info.times`` [m]; NaN where no
            column is that deep.
        t_a: Start of each interval of ``SPEED_WINDOW`` [s].
        t_b: End of each interval [s].
        speed: Mean speed of the farthest front so far over each interval [m/s].
    """

    info: CaseInfo
    name: str
    front: np.ndarray
    t_a: np.ndarray
    t_b: np.ndarray
    speed: np.ndarray

    @property
    def label(self) -> str:
        return f"{self.name}, μ₀ = {self.info.mu0_liquid:g} Pa s"


def clip_times(infos: list[CaseInfo], t_max: float) -> tuple[str, ...]:
    """Written times from 0 to ``t_max`` that every run has.

    Args:
        infos: Cases of the runs.
        t_max: Last time of the clip [s].

    Returns:
        Time names of the first case, from 0 to ``t_max``.

    Raises:
        ValueError: If a run has not written the times of another up to
            ``t_max``, fewer than two times are left, or the runs end
            before ``t_max``.
    """
    def cut(info: CaseInfo) -> list[str]:
        return [n for n in info.times if float(n) <= t_max + TIME_TOLERANCE]

    first = cut(infos[0])
    for info in infos[1:]:
        other = cut(info)
        if len(other) != len(first) or not np.allclose([float(n) for n in other], [float(n) for n in first],
                                                       rtol=0.0, atol=TIME_TOLERANCE):
            raise ValueError(f"{info.path} and {infos[0].path} have not written the same times up to {t_max:g} s")
    if len(first) < 2:
        raise ValueError(f"{infos[0].path} has fewer than two written times up to {t_max:g} s")
    if float(first[-1]) < t_max - TIME_TOLERANCE:
        raise ValueError(f"{infos[0].path} has written up to {first[-1]} s only, not to {t_max:g} s")
    return tuple(first)


def window_speeds(times: np.ndarray, front: np.ndarray,
                  window: float = SPEED_WINDOW) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Speed of the farthest front so far over each interval of ``window``.

    The front is taken at the boundaries of the intervals, the multiples of
    ``window`` from 0 to the last written time, and the running maximum is
    formed from those, as for runs written every ``window``; a front that went
    farther between them and came back is not counted.

    Args:
        times: Written times [s], increasing, with every multiple of ``window``
            from 0 to the last.
        front: Front at ``times`` [m]; NaN where no column is deep enough.
        window: Length of the intervals [s].

    Returns:
        Start and end of each interval [s] and the mean speed over it [m/s].

    Raises:
        ValueError: If the times end before ``window``, or a boundary is not
            written (a longer mean would be drawn as a mean over ``window``).
    """
    from post.prior_work import farthest_so_far, interval_speeds

    t = np.asarray(times, dtype=float)
    bounds = window * np.arange(int(np.floor((t[-1] + TIME_TOLERANCE) / window)) + 1)
    if bounds.size < 2:
        raise ValueError(f"need written times up to {window:g} s at least (written up to {t[-1]:g} s)")
    hit = np.abs(t[:, None] - bounds[None, :]) < TIME_TOLERANCE
    missing = bounds[~hit.any(axis=0)]
    if missing.size:
        raise ValueError(f"no written time at {', '.join(f'{b:g}' for b in missing)} s: the front speeds are "
                         f"means over each {window:g} s and need the front at every multiple of {window:g} s")
    at = hit.argmax(axis=0)
    return interval_speeds(t[at], farthest_so_far(np.asarray(front, dtype=float)[at]))


def read_runs(paths: list[Path], t_max: float) -> list[Run]:
    """Cases cut to their shared times up to ``t_max``, with their fronts and front speeds."""
    from post.escape import read_fronts
    from post.prior_work import _names

    infos = [load_case(p) for p in paths]
    times = clip_times(infos, t_max)
    infos = [dataclasses.replace(info, times=tuple(info.times[:len(times)])) for info in infos]
    fronts = [read_fronts(p, info) for p, info in zip(paths, infos)]
    names = _names([(f.geometry, f.variant, f.case) for f in fronts])
    runs = []
    for info, f, name in zip(infos, fronts, names):
        t_a, t_b, u = window_speeds(f.times, f.fronts[FRONT_DEPTH])
        runs.append(Run(info=info, name=name, front=f.fronts[FRONT_DEPTH], t_a=t_a, t_b=t_b, speed=u))
    return runs


def describe(runs: list[Run]) -> tuple[str, str]:
    """Title and subtitle of the frames."""
    info = runs[0].info
    if info.grid.axisymmetric:
        geometry = "axisymmetric wedge, x is the distance from the tank axis"
    else:
        geometry = "planar slice"
    title = "The real tank of 1919: the collapse, side view"
    subtitle = (f"{geometry} · open, flat ground · true scale · liquid ρ = {info.rho_liquid:g} kg/m³"
                f" · 2D VOF, {info.grid.spacing_label()}")
    return title, subtitle


@dataclass(frozen=True)
class Settings:
    """What every frame of a clip shares."""

    x_max: float = X_MAX
    speed_max: float = SPEED_MAX
    t_max: float = T_MAX
    title: str = ""
    subtitle: str = ""


def _layout(runs: list[Run], s: Settings) -> tuple[float, float, float]:
    """Plot width, strip height and figure height [in]."""
    from post import plot as pp

    plot_w = pp.FIG_WIDTH - pp.MARGIN_LEFT - pp.MARGIN_RIGHT
    strip_h = plot_w * pp.strip_top(runs[0].info) / s.x_max
    body = len(runs) * (pp.STRIP_TITLE + strip_h) + AXIS_LABEL + SPEED_PANEL
    # 0.01 in steps keep the pixel height even at 200 dpi; at other dpi the mp4s pad the frames
    return plot_w, strip_h, round(pp.HEADER + body + pp.FOOTER, 2)


def _styles(runs: list[Run], colours: dict, widths: dict) -> list[dict]:
    """Colour, width and dashes of each run's lines: by its viscosity, dashed for a repeat of one.

    The first run of each viscosity is solid; later ones (e.g. a rerun or
    another mesh) take the dashes of ``post.metrics``, in order.
    """
    from post.metrics import _MESH_DASHES

    seen: dict[float, int] = {}
    styles = []
    for r in runs:
        mu0 = r.info.mu0_liquid
        repeat = seen.get(mu0, 0)
        seen[mu0] = repeat + 1
        ls = "-" if repeat == 0 else _MESH_DASHES[(repeat - 1) % len(_MESH_DASHES)]
        styles.append({"color": colours[mu0], "lw": widths[mu0], "ls": ls})
    return styles


def draw_frame(runs: list[Run], k: int, s: Settings):
    """Figure of the ``k``-th written time of the runs."""
    import matplotlib as mpl
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    from post import plot as pp
    from post.metrics import ramp_colours
    from post.prior_work import HISTORICAL_MPH, HISTORICAL_SPEED

    t = float(runs[0].info.times[k])
    plot_w, strip_h, fig_h = _layout(runs, s)
    left, width = pp.MARGIN_LEFT / pp.FIG_WIDTH, plot_w / pp.FIG_WIDTH
    norm = Normalize(0.0, s.speed_max)
    levels = sorted({r.info.mu0_liquid for r in runs})
    colours = dict(zip(levels, ramp_colours(len(levels))))
    widths = dict(zip(levels, np.linspace(*LINE_WIDTHS[::-1], len(levels)) if len(levels) > 1 else LINE_WIDTHS[:1]))
    styles = _styles(runs, colours, widths)

    with mpl.rc_context(pp._RC):
        fig = Figure(figsize=(pp.FIG_WIDTH, fig_h), facecolor=pp.SURFACE)
        fig.text(left, 1 - 0.2 / fig_h, s.title, color=pp.INK, fontsize=11, fontweight="bold", va="center")
        fig.text(left, 1 - 0.42 / fig_h, s.subtitle, color=pp.INK_SECONDARY, fontsize=8, va="center")
        fig.text(left + width, 1 - 0.2 / fig_h, f"t = {t:5.2f} s", color=pp.INK, fontsize=11,
                 family="monospace", ha="right", va="center")

        top, strips = pp.HEADER, []
        for r, style in zip(runs, styles):
            top += pp.STRIP_TITLE
            ax = fig.add_axes((left, (fig_h - top - strip_h) / fig_h, width, strip_h / fig_h))
            frame = load_frame(r.info, r.info.times[k], temperature=False)
            pp._draw_strip(ax, pp._blend_liquid(frame.alpha, pp.SPEED_CMAP(norm(frame.speed))), frame, r.info)
            ax.set_xlim(0.0, s.x_max)
            ax.axvline(r.info.x_dam, color=pp.INK_MUTED, lw=0.7, ls=pp.DASH, zorder=3)
            # Unclipped, so the mark is whole at the bottom; only inside the strip, not over the colour bar
            if np.isfinite(r.front[k]) and r.front[k] <= s.x_max:
                ax.plot([r.front[k]], [0.0], marker=6, ms=7, color=pp.INK, clip_on=False, zorder=4)
            # The title is a legend entry: its line is the run's line in the speed panel
            ax.legend(handles=[Line2D([], [], color=style["color"], ls=style["ls"], lw=2.0,
                                      label=f"{r.label} · ▲ front at h ≥ {FRONT_DEPTH:g} m")],
                      loc="lower left", bbox_to_anchor=(0.0, 1.0), borderaxespad=0.0, borderpad=0.15,
                      handlelength=1.6, fontsize=8.5, labelcolor=pp.INK_SECONDARY)
            strips.append(ax)
            top += strip_h
        strips[0].annotate(TANK_LABEL, (runs[0].info.x_dam, pp.strip_top(runs[0].info)), xytext=(3, -3),
                           textcoords="offset points", ha="left", va="top", fontsize=7, color=pp.INK_SECONDARY)
        for ax in strips[:-1]:
            ax.tick_params(labelbottom=False)
        strips[-1].set_xlabel("x [m]")
        for ax in strips:
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            ax.tick_params(length=3, width=0.6)

        # One colour bar for all strips: the scale is the same
        bar_top = pp.HEADER + pp.STRIP_TITLE
        cax = fig.add_axes(((pp.MARGIN_LEFT + plot_w + pp.CBAR_GAP) / pp.FIG_WIDTH,
                            (fig_h - top) / fig_h, pp.CBAR_WIDTH / pp.FIG_WIDTH, (top - bar_top) / fig_h))
        cbar = fig.colorbar(ScalarMappable(norm, pp.SPEED_CMAP), cax=cax)
        cbar.set_ticks(np.linspace(0.0, s.speed_max, 5))
        cbar.ax.yaxis.set_major_formatter("{x:.3g}")
        cbar.set_label("|U| [m/s]", color=pp.INK_SECONDARY, fontsize=8)
        cbar.ax.tick_params(labelsize=7, length=2, width=0.6)
        cbar.outline.set_visible(False)

        top += AXIS_LABEL
        ax = fig.add_axes((left, (fig_h - top - SPEED_PANEL) / fig_h, width, SPEED_PANEL / fig_h))
        ax.axhline(HISTORICAL_SPEED, color=pp.INK, lw=1.0, zorder=1)
        ax.annotate(f"{HISTORICAL_MPH:g} mph = {HISTORICAL_SPEED:.1f} m/s, the historical accounts",
                    (0.99 * s.t_max, HISTORICAL_SPEED), xytext=(0, 2), textcoords="offset points",
                    ha="right", va="bottom", color=pp.INK, fontsize=8)
        # Thinnest first, so the darker lines lie on the lighter ones (a stable sort: runs of one viscosity in order)
        for r, style in sorted(zip(runs, styles), key=lambda rs: rs[0].info.mu0_liquid):
            keep = r.t_a < s.t_max - TIME_TOLERANCE
            x, y = np.r_[r.t_a[keep], r.t_b[keep][-1]], np.r_[r.speed[keep], r.speed[keep][-1]]
            # The whole series faint, the intervals that have ended by t solid
            ax.step(x, y, where="post", **style, alpha=0.25, zorder=2)
            done = r.t_b[keep] <= t + TIME_TOLERANCE
            if done.any():
                ax.step(np.r_[r.t_a[keep][done], r.t_b[keep][done][-1]],
                        np.r_[r.speed[keep][done], r.speed[keep][done][-1]],
                        where="post", **style, zorder=3, label=r.label)
        ax.axvline(t, color=pp.INK_MUTED, lw=0.8, zorder=4)
        ax.set(xlim=(0.0, s.t_max), ylim=(0.0, s.speed_max), xlabel="time [s]", ylabel="front speed [m/s]")
        ax.set_title(f"Speed of the farthest front so far at h ≥ {FRONT_DEPTH:g} m, the mean over each "
                     f"{SPEED_WINDOW:g} s as in the README; lines as the runs above", loc="left",
                     color=pp.INK_SECONDARY, fontsize=8.5, pad=3)
        ax.grid(True, color=pp.GRIDLINE, lw=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=3, width=0.6)
    return fig


# Per-process render settings, set once by the pool initializer
_worker: dict = {}


def _init_worker(runs: list[Run], s: Settings, frames_dir: Path, dpi: float) -> None:
    _worker.update(runs=runs, settings=s, frames_dir=frames_dir, dpi=dpi)


def _render(k: int) -> None:
    w = _worker
    fig = draw_frame(w["runs"], k, w["settings"])
    fig.savefig(w["frames_dir"] / (FRAME_PATTERN % k), dpi=w["dpi"], facecolor=fig.get_facecolor())


def _positive(text: str) -> float:
    value = float(text)
    if not (np.isfinite(value) and value > 0.0):
        raise argparse.ArgumentTypeError(f"must be positive and finite (got {text})")
    return value


def _non_negative(text: str) -> float:
    value = float(text)
    if not (np.isfinite(value) and value >= 0.0):
        raise argparse.ArgumentTypeError(f"must be non-negative and finite (got {text})")
    return value


def _positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a positive integer (got {text})") from None
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be a positive integer (got {text})")
    return value


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.collapse", description=__doc__.split("\n")[0])
    p.add_argument("cases", type=Path, nargs="+", help="case directories, drawn top to bottom")
    p.add_argument("--out", type=Path, help="output directory (default: FIRST_CASE/postProcessing/collapse)")
    p.add_argument("--name", default="collapse", help="base name of the mp4s and the GIF (default: collapse)")
    p.add_argument("--t-max", type=_positive, default=T_MAX, help=f"end of the clip [s] (default: {T_MAX:g})")
    p.add_argument("--x-max", type=_positive, default=X_MAX,
                   help=f"right end of the strips [m] (default: {X_MAX:g})")
    p.add_argument("--speed-max", type=_positive, default=SPEED_MAX,
                   help=f"top of the colour scale and of the speed axis [m/s] (default: {SPEED_MAX:g})")
    p.add_argument("--speed", type=_positive, action="append",
                   help="playback speed relative to simulated time, one mp4 each; repeat for more "
                        "(default: 1); the GIF uses the first")
    p.add_argument("--dpi", type=_positive, default=200, help="frame resolution (default: 200 -> 1920 px)")
    p.add_argument("--gif-fps", type=_positive, default=12.5, help="GIF frame rate (default: 12.5)")
    p.add_argument("--gif-width", type=_positive_int, default=960, help="GIF width [px] (default: 960)")
    p.add_argument("--hold", type=_non_negative, default=1.5, help="hold the last frame [s] (default: 1.5)")
    p.add_argument("--jobs", type=_positive_int, default=min(8, os.cpu_count() or 1),
                   help="parallel render processes")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    from post.plot import SURFACE

    args = parse_args(argv)
    speeds = args.speed or [1.0]
    ffmpeg = shutil.which("ffmpeg")
    if ffmpeg is None:
        print("Error: ffmpeg not found on PATH", file=sys.stderr)
        return 1
    try:
        runs = read_runs(args.cases, args.t_max)
    except (OSError, KeyError, ValueError, NotImplementedError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1

    times = np.array([float(n) for n in runs[0].info.times])
    steps = np.diff(times)
    interval = float(np.median(steps))
    if not np.allclose(steps, interval, rtol=1e-3):
        print("Warning: the write interval is not uniform; playback speed will vary", file=sys.stderr)
    title, subtitle = describe(runs)
    settings = Settings(x_max=args.x_max, speed_max=args.speed_max, t_max=args.t_max, title=title,
                        subtitle=subtitle)

    out = args.out or args.cases[0] / "postProcessing" / "collapse"
    frames_dir = out / "frames"
    frames_dir.mkdir(parents=True, exist_ok=True)
    for old in frames_dir.glob("frame_*.png"):
        old.unlink()
    print(f"Rendering {times.size} frames ({times[0]:g}-{times[-1]:g} s, {len(runs)} runs) "
          f"with {args.jobs} processes -> {frames_dir}", flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=_init_worker,
                             initargs=(runs, settings, frames_dir, args.dpi)) as pool:
        for done, _ in enumerate(pool.map(_render, range(times.size), chunksize=4), start=1):
            if done % 50 == 0 or done == times.size:
                print(f"  {done}/{times.size}", flush=True)

    outputs = []
    for speed in speeds:
        fps = speed / interval
        mp4 = out / f"{args.name}-{speed:g}x.mp4"
        print(f"Encoding {mp4} ({fps:g} fps, {speed:g}x real time)", flush=True)
        encode_mp4(ffmpeg, frames_dir, fps, args.hold, mp4, pad_colour=SURFACE)
        outputs.append(mp4)
    fps = speeds[0] / interval
    gif_fps = min(args.gif_fps, fps)
    gif = out / f"{args.name}.gif"
    print(f"Encoding {gif} ({gif_fps:g} fps, {args.gif_width} px wide, {speeds[0]:g}x real time)", flush=True)
    encode_gif(ffmpeg, frames_dir, fps, gif_fps, args.gif_width, args.hold, gif, keep_ends=True)
    outputs.append(gif)

    for path in outputs:
        print(f"  {path}: {path.stat().st_size / 1024**2:.1f} MB")
    if gif.stat().st_size > GIF_SIZE_BUDGET:
        print(f"Warning: the GIF exceeds {GIF_SIZE_BUDGET / 1024**2:.0f} MB; consider a lower "
              "--gif-fps, --gif-width or --t-max", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
