"""The real tank seen from above: discs of the wedges and strips of the slices, by viscosity.

Usage (from the project root; ``make anim-spread`` wraps this):

    uv run python -m post.spread --round CASE [CASE ...] --straight CASE [CASE ...] --out DIR [...]

Clip B of #13, for the talk, so its labels are Japanese. The runs are 2D: a
wedge gives the depth h(r, t), drawn as a disc about the axis of the tank, and
a slice h(x, t), drawn as a strip on both sides of the middle of the column,
the same at every position across. All panels share one scale (metres per
pixel) and one scale of depth, in steps, so distances and depths compare across
them. Next to each panel stands the farthest the front has reached so far at a
depth of ``FRONT_DEPTH``: a front goes back once the layer behind it thins
below that depth, which is not a motion of the liquid.

The clock runs at two speeds (``SCHEDULE``), named in every frame: the first
minute slower, the rest faster. Every frame shows a written time; nothing is
interpolated between them. Only alpha.water of those times is read. The mp4 and
the GIF come from the same frames; with the same versions of Python,
matplotlib and ffmpeg they come out byte for byte the same.
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from post.animate import FRAME_PATTERN, GIF_SIZE_BUDGET, encode_gif, encode_mp4
from post.frames import CaseInfo, load_case
from post.metrics import FRONT_DEPTH_THIN as FRONT_DEPTH
from post.metrics import READ_THREADS, check_finished
from post.talk_figures import INK, INK_MUTED, rc, use_deck_font

SCHEDULE = ((60.0, 0.5), (600.0, 5.0))  # (up to this time [s], step between frames [s])
FPS = 10.0  # frames per second: 5x real time in the first minute, then 50x
TIME_TOLERANCE = 1e-6  # [s]
OUTLET_MARGIN = 1.0  # [m] a front this close to the end of the domain has reached it

# Classes of depth [m]: a film below FRONT_DEPTH, then towards the full tank. One hue, light to dark (validated)
DEPTHS = (0.01, 0.1, 0.25, 0.5, 2.0, 15.0)
COLOURS = ("#DBA550", "#BC7A26", "#935317", "#63330F", "#2B1405")
GROUND = "#F6F4EE"
RING = "#A79C88"
RING_ON_LIQUID = "#FFF6E3"
RINGS = (50.0, 100.0, 150.0)  # [m]

# Layout [px] of a frame of WIDTH x HEIGHT; one scale for every panel
WIDTH, HEIGHT = 1920, 920
ROUND_HALF = 150.0  # [m] a disc panel shows this far from the axis
STRAIGHT_HALF = 400.0  # [m] a strip shows this far on both sides: the whole domain of the slice
SCALE = 500.0 / (2 * ROUND_HALF)  # [px/m]
LABEL_COLUMN = 236  # width of the column of row titles on the left
HEADER = 78
DISC_GAP = 34
STRIP_HEIGHT = 78
STRIP_GAP = 16
STRIPS_TOP = HEADER + 500 + 30


@dataclass(frozen=True)
class Run:
    """Depths of a run at the times of the frames.

    Attributes:
        case: Case directory as given.
        mu0: Viscosity of the liquid [Pa s].
        round: Whether the run is a wedge (``x`` is the radius).
        x_faces: Cell faces along x [m].
        x0: End of the column at t = 0 [m]: the tank wall.
        depth: Depth h [m], shape (times, columns).
        reach: Farthest front so far at ``FRONT_DEPTH`` [m], one per time.
    """

    case: str
    mu0: float
    round: bool
    x_faces: np.ndarray
    x0: float
    depth: np.ndarray
    reach: np.ndarray

    @property
    def length(self) -> float:
        """End of the domain [m]."""
        return float(self.x_faces[-1])


def frame_times(schedule: tuple[tuple[float, float], ...] = SCHEDULE) -> np.ndarray:
    """Times of the frames [s]: from 0 to the end of each stretch in its step.

    Raises:
        ValueError: If a stretch is not a whole number of its steps.
    """
    times, start = [0.0], 0.0
    for end, step in schedule:
        n = (end - start) / step
        if n < 1 or abs(n - round(n)) > 1e-9:
            raise ValueError(f"{start:g}-{end:g} s is not a whole number of steps of {step:g} s")
        times += [start + step * k for k in range(1, round(n) + 1)]
        start = end
    return np.array(times)


def playback_speed(t: float, schedule: tuple[tuple[float, float], ...] = SCHEDULE, fps: float = FPS) -> float:
    """Times real time at which the clip runs on from time ``t`` (the last stretch at its end)."""
    for end, step in schedule:
        if t < end - TIME_TOLERANCE:
            return step * fps
    return schedule[-1][1] * fps


def time_names(info: CaseInfo, times: np.ndarray) -> list[str]:
    """Written time directory of each of ``times``.

    Raises:
        ValueError: If one has not been written.
    """
    written = np.array([float(n) for n in info.times])
    at = np.abs(written[None, :] - times[:, None])
    nearest = at.argmin(axis=1)
    missing = times[at[np.arange(times.size), nearest] > TIME_TOLERANCE]
    if missing.size:
        raise ValueError(f"{info.path} has not written t = {missing[0]:g} s ({missing.size} times missing)")
    return [info.times[k] for k in nearest]


def read_run(path: Path, times: np.ndarray, is_round: bool) -> Run:
    """Depths of a case at ``times``.

    Raises:
        ValueError: If the mesh is not the one ``is_round`` names, or a time
            is missing.
    """
    from post.foamio import field_path, read_internal_field
    from post.frames import LIQUID
    from post.prior_work import farthest_so_far

    info = load_case(path)
    grid = info.grid
    if grid.axisymmetric != is_round:
        raise ValueError(f"{path} is a {'wedge' if grid.axisymmetric else 'slice'}, given as "
                         f"{'--round' if is_round else '--straight'}")

    def depth(name: str) -> np.ndarray:
        alpha = grid.to_2d(read_internal_field(field_path(path / name, LIQUID), grid.n_cells))
        return grid.column_sum(np.clip(alpha, 0.0, 1.0))

    with ThreadPoolExecutor(max_workers=READ_THREADS) as pool:
        h = np.array(list(pool.map(depth, time_names(info, times))))
    front = np.array([grid.x[row >= FRONT_DEPTH].max() if (row >= FRONT_DEPTH).any() else np.nan for row in h])
    return Run(case=str(path), mu0=info.mu0_liquid, round=is_round, x_faces=np.asarray(grid.x_faces, dtype=float),
               x0=info.x_dam, depth=h, reach=farthest_so_far(front))


def classes(depth: np.ndarray) -> np.ndarray:
    """Class of each depth: 0 below ``DEPTHS[0]`` (dry), then 1 to ``len(COLOURS)``; the last is open above."""
    return np.minimum(np.digitize(depth, DEPTHS), len(COLOURS))


def palette() -> np.ndarray:
    """RGB of each class, the ground first, as bytes."""
    from matplotlib.colors import to_rgb

    return np.array([[round(255 * c) for c in to_rgb(hexa)] for hexa in (GROUND, *COLOURS)], dtype=np.uint8)


def classes_at(run: Run, k: int, distance: np.ndarray | float) -> np.ndarray:
    """Class of the depth ``distance`` [m] from the axis (or the middle) at the ``k``-th time; dry beyond the domain."""
    column = np.searchsorted(run.x_faces, distance, side="right") - 1
    inside = (column >= 0) & (column < run.depth.shape[1])
    return np.where(inside, classes(run.depth[k])[np.clip(column, 0, run.depth.shape[1] - 1)], 0)


def paint(run: Run, k: int, distance: np.ndarray) -> np.ndarray:
    """Colours at ``distance`` [m] from the axis (or the middle) at the ``k``-th time."""
    return palette()[classes_at(run, k, distance)]


def disc_distance(half: float = ROUND_HALF, scale: float = SCALE) -> np.ndarray:
    """Distance [m] of each pixel of a disc panel from the axis."""
    n = round(2 * half * scale)
    c = (np.arange(n) + 0.5) / scale - half
    return np.hypot(c[None, :], c[:, None])


def strip_distance(half: float = STRAIGHT_HALF, scale: float = SCALE) -> np.ndarray:
    """Distance [m] of each pixel column of a strip from the middle of the column, as one row."""
    n = round(2 * half * scale)
    return np.abs((np.arange(n) + 0.5) * (2 * half / n) - half)[None, :]


def clock(t: float) -> str:
    """Time as minutes and seconds; tenths while the frames are closer than a second."""
    minutes, seconds = divmod(t, 60.0)
    if t < SCHEDULE[0][0]:
        return f"{seconds:4.1f} 秒"
    return f"{minutes:.0f} 分 {seconds:02.0f} 秒"


def reach_label(run: Run, k: int) -> str:
    """Farthest front so far, or that it has reached the end of the domain."""
    reach = run.reach[k]
    if not np.isfinite(reach):
        return ""
    if reach >= run.length - OUTLET_MARGIN:
        return f"{run.length:.0f} m〜"
    return f"{reach:.0f} m"


def draw_frame(rounds: list[Run], straights: list[Run], times: np.ndarray, k: int, dpi: float = 100.0):
    """Figure of the ``k``-th frame, ``WIDTH`` x ``HEIGHT`` px at 100 dpi."""
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.patches import Circle, Rectangle

    pt = 72.0 / 100.0  # points per px of the layout
    with mpl.rc_context(rc()):
        fig = Figure(figsize=(WIDTH / 100, HEIGHT / 100), dpi=dpi, facecolor="#FFFFFF")

        def text(x: float, y: float, s: str, size: float, **kw):
            kw = {"va": "center", "ha": "left", "color": INK, **kw}
            return fig.text(x / WIDTH, 1 - y / HEIGHT, s, fontsize=size * pt, **kw)

        def panel(x: float, y: float, w: float, h: float, extent):
            ax = fig.add_axes((x / WIDTH, 1 - (y + h) / HEIGHT, w / WIDTH, h / HEIGHT))
            ax.set_axis_off()
            ax.set(xlim=extent[:2], ylim=extent[2:])
            return ax

        text(6, 38, clock(times[k]), 52, fontweight="bold")
        text(318, 42, f"{playback_speed(times[k]):.0f}倍速", 30, color=INK_MUTED)
        # Key of the depths, thin to deep
        x = 780
        text(x - 14, 40, "深さ [m]", 30, ha="right")
        names = [f"{a:g}〜{b:g}" for a, b in zip(DEPTHS[:-1], DEPTHS[1:-1])] + [f"{DEPTHS[-2]:g}〜"]
        for colour, name in zip(COLOURS, names):
            fig.add_artist(Rectangle((x / WIDTH, 1 - 56 / HEIGHT), 38 / WIDTH, 32 / HEIGHT, facecolor=colour, lw=0))
            text(x + 48, 40, name, 30)
            x += 48 + 14.5 * len(name) + 40

        # Discs
        side = 2 * ROUND_HALF * SCALE
        distance = disc_distance()
        text(6, HEADER + side / 2, "円く\n広がる", 40, fontweight="bold", linespacing=1.3)
        for i, run in enumerate(rounds):
            ax = panel(LABEL_COLUMN + i * (side + DISC_GAP), HEADER, side, side,
                       (-ROUND_HALF, ROUND_HALF, -ROUND_HALF, ROUND_HALF))
            ax.imshow(paint(run, k, distance), extent=(-ROUND_HALF, ROUND_HALF, -ROUND_HALF, ROUND_HALF),
                      interpolation="nearest", origin="lower")
            at_ring = {r: classes_at(run, k, r) for r in RINGS}
            for r in RINGS:
                ax.add_patch(Circle((0, 0), r, fill=False, lw=1.6, ls=(0, (4, 3)),
                                    ec=RING_ON_LIQUID if at_ring[r] else RING))
                if i == 0 and r < ROUND_HALF:
                    ax.text(0, r - 3, f"{r:g} m", ha="center", va="top", fontsize=25 * pt,
                            color=RING_ON_LIQUID if at_ring[r] else INK_MUTED)
            ax.add_patch(Circle((0, 0), run.x0, fill=False, lw=2.4, ec=RING_ON_LIQUID))
            ax.text(-ROUND_HALF + 4, ROUND_HALF - 5, f"{run.mu0:g} Pa·s", ha="left", va="top", fontsize=36 * pt,
                    fontweight="bold")
            ax.text(ROUND_HALF - 4, -ROUND_HALF + 5, reach_label(run, k), ha="right", va="bottom", fontsize=36 * pt,
                    fontweight="bold")

        # Strips, to the same scale
        width = 2 * STRAIGHT_HALF * SCALE
        left = LABEL_COLUMN + 142
        distance = strip_distance()
        text(6, STRIPS_TOP + (len(straights) * (STRIP_HEIGHT + STRIP_GAP) - STRIP_GAP) / 2, "まっすぐ\n広がる", 40,
             fontweight="bold", linespacing=1.3)
        top = STRIPS_TOP
        for i, run in enumerate(straights):
            half = STRIP_HEIGHT / SCALE / 2
            ax = panel(left, top, width, STRIP_HEIGHT, (-STRAIGHT_HALF, STRAIGHT_HALF, -half, half))
            ax.imshow(paint(run, k, distance), extent=(-STRAIGHT_HALF, STRAIGHT_HALF, -half, half), aspect="auto",
                      interpolation="nearest", origin="lower")
            for x in (-run.x0, run.x0):
                ax.axvline(x, color=RING_ON_LIQUID, lw=2.4)
            for x in (-300, -200, -100, 100, 200, 300):
                ax.axvline(x, color=RING_ON_LIQUID if classes_at(run, k, abs(x)) else RING, lw=1.6, ls=(0, (4, 3)))
            text(left - 14, top + STRIP_HEIGHT / 2, f"{run.mu0:g} Pa·s", 32, ha="right", fontweight="bold")
            text(left + width + 14, top + STRIP_HEIGHT / 2, reach_label(run, k), 36, fontweight="bold")
            top += STRIP_HEIGHT + STRIP_GAP
        for x in range(-300, 301, 100):
            text(left + (x + STRAIGHT_HALF) * SCALE, top + 6, "中心" if x == 0 else f"{abs(x)} m", 25, ha="center",
                 color=INK_MUTED)
    return fig


# Per-process render settings, set once by the pool initializer
_worker: dict = {}


def _init_worker(rounds: list[Run], straights: list[Run], times: np.ndarray, frames_dir: Path) -> None:
    use_deck_font()
    _worker.update(rounds=rounds, straights=straights, times=times, frames_dir=frames_dir)


def _render(k: int) -> None:
    w = _worker
    fig = draw_frame(w["rounds"], w["straights"], w["times"], k)
    fig.savefig(w["frames_dir"] / (FRAME_PATTERN % k), dpi=100)


def _positive_int(value: str) -> int:
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1 (got {value})")
    return n


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.spread", description=__doc__.split("\n")[0])
    p.add_argument("--round", dest="rounds", type=Path, nargs="+", required=True, metavar="CASE",
                   help="wedges, left to right (at most 3)")
    p.add_argument("--straight", dest="straights", type=Path, nargs="+", required=True, metavar="CASE",
                   help="slices, top to bottom (at most 3)")
    p.add_argument("--out", type=Path, required=True, help="output directory (frames/, NAME.mp4, NAME.gif)")
    p.add_argument("--name", default="spread", help="base name of the mp4 and the GIF (default: spread)")
    p.add_argument("--still", type=float, action="append", metavar="T",
                   help="only write NAME-Ts.png of the frame at this time [s]; repeat for more")
    p.add_argument("--gif-width", type=_positive_int, default=1080, help="GIF width [px] (default: 1080)")
    p.add_argument("--hold", type=float, default=3.0, help="hold the last frame [s] (default: 3)")
    p.add_argument("--jobs", type=_positive_int, default=min(8, os.cpu_count() or 1), help="parallel render processes")
    args = p.parse_args(argv)
    if len(args.rounds) > 3 or len(args.straights) > 3:
        p.error("at most 3 wedges and 3 slices fit in a frame")
    if args.hold < 0:
        p.error("--hold must not be negative")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    times = frame_times()
    if args.still:
        missing = [t for t in args.still if np.abs(times - t).min() > TIME_TOLERANCE]
        if missing:
            print(f"Error: no frame at {missing[0]:g} s", file=sys.stderr)
            return 1
        times = np.array(sorted(set(args.still)))
    ffmpeg = shutil.which("ffmpeg")
    if ffmpeg is None and not args.still:
        print("Error: ffmpeg not found on PATH", file=sys.stderr)
        return 1
    try:
        use_deck_font()
        # The clip needs whole runs; a still may come from one that is still going
        if not args.still and (errors := check_finished([*args.rounds, *args.straights])):
            raise ValueError("; ".join(errors))
        rounds = [read_run(c, times, True) for c in args.rounds]
        straights = [read_run(c, times, False) for c in args.straights]
    except (OSError, KeyError, ValueError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1
    args.out.mkdir(parents=True, exist_ok=True)
    if args.still:
        for k, t in enumerate(times):
            out = args.out / f"{args.name}-{t:g}s.png"
            draw_frame(rounds, straights, times, k).savefig(out, dpi=100)
            print(f"wrote {out}")
        return 0

    frames_dir = args.out / "frames"
    frames_dir.mkdir(exist_ok=True)
    for old in frames_dir.glob("frame_*.png"):
        old.unlink()
    print(f"Rendering {times.size} frames ({times[0]:g}-{times[-1]:g} s, {len(rounds)} wedges, {len(straights)} "
          f"slices) with {args.jobs} processes -> {frames_dir}", flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=_init_worker,
                             initargs=(rounds, straights, times, frames_dir)) as pool:
        list(pool.map(_render, range(times.size), chunksize=4))
    mp4, gif = args.out / f"{args.name}.mp4", args.out / f"{args.name}.gif"
    encode_mp4(ffmpeg, frames_dir, FPS, args.hold, mp4)
    encode_gif(ffmpeg, frames_dir, FPS, FPS, args.gif_width, args.hold, gif, keep_ends=True)
    for path in (mp4, gif):
        print(f"  {path}: {path.stat().st_size / 1024**2:.1f} MB")
    if gif.stat().st_size > GIF_SIZE_BUDGET:
        print(f"Warning: the GIF exceeds {GIF_SIZE_BUDGET / 1024**2:.0f} MB; consider a lower --gif-width",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
