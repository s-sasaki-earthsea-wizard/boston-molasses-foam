"""Heat-map animation of the cooling column over 12 h (#12): PNG frames, mp4 and GIF.

Usage (from the project root; ``make cooling-anim`` wraps this):

    uv run python -m cooling.animate --out DIR [--thickness 0.1] [...]
    uv run python -m cooling.animate --out DIR --at 18:40 00:40   # these frames only

Each frame shows 15 January 1919 and 15 July side by side, as maps of time
against height that fill in from the left as the clock runs: the viscosity
relative to the start, the temperature of the molasses and the top of the
ground, and below them the heat that enters the molasses. The last frame is
the static figure of the whole 12 h.

The scales are the same for both days and fixed over all frames. The
temperature takes the sequential ramp of ``post.plot``; the viscosity ratio a
diverging red-blue scale, logarithmic and symmetric around x1 (gray); the heat
the first three hues of the dataviz reference palette (validated on the
surface #fcfcfb for all pairs; orange and aqua are below 3:1 contrast, so the
legend names them in ink).
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import sys
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from matplotlib.figure import Figure

from cooling import sun
from cooling.fields import SOURCES, CaseFields, run_fields
from cooling.scenario import DURATION, Case
from cooling.weather import COLLAPSE_HOUR, DAYS
from post import plot as pp
from post.animate import FRAME_PATTERN, GIF_SIZE_BUDGET, encode_gif, encode_mp4

VISCOSITY_CMAP = LinearSegmentedColormap.from_list(
    "viscosity-ratio", ["#8f1f20", "#ec4647", "#f5a9a9", "#efefef", "#9dc8f7", "#257de0", "#0e3d7e"]
)
VISCOSITY_RANGE = (0.1, 10.0)
VISCOSITY_TICKS = (1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8)
TEMPERATURE_RANGE = (-6.0, 60.0)  # [degC]; layers of 5-6 cm get coldest, -5.2 degC in January
TEMPERATURE_TICKS = (0, 20, 40, 60)
HEAT_RANGE = (-620.0, 950.0)  # [W/m2]; the flux from the ground starts below it
HEAT_TICKS = (-500, 0, 500)
HEAT_COLOURS = dict(zip(SOURCES, ("#00b894", "#257de0", "#f47230"), strict=True))
GROUND_SHOWN = 0.1  # [m] of the ground in the temperature maps

# Layout [in], from the top left; 16:9 for the slides
WIDTH, HEIGHT = 9.6, 5.4
LEFT, PANEL_WIDTH, PITCH = 0.75, 3.7, 3.98  # of the two columns
ROWS = {"viscosity": (1.2, 1.3), "temperature": (2.82, 0.95), "heat": (4.12, 0.72)}  # top, height
CAPTION = 0.09  # baseline of a caption above its panel
CBAR_X, CBAR_WIDTH = 8.55, 0.1


def clock_label(hours: float) -> str:
    """Clock time ``hours`` after the collapse, e.g. 18:40."""
    minutes = round((COLLAPSE_HOUR + hours) * 60.0)
    return f"{minutes // 60 % 24:02d}:{minutes % 60:02d}"


def hours_at(clock: str) -> float:
    """Hours after the collapse of a clock time HH:MM within the 12 h of a run."""
    try:
        h, m = (int(x) for x in clock.split(":"))
    except ValueError:
        raise ValueError(f"not a clock time HH:MM: {clock!r}") from None
    if not (0 <= h < 24 and 0 <= m < 60):
        raise ValueError(f"not a clock time HH:MM: {clock!r}")
    hours = (h + m / 60.0 - COLLAPSE_HOUR) % 24.0
    if hours > DURATION / 3600.0 + 1e-6 and 24.0 - hours > 1e-6:
        raise ValueError(f"{clock} is not within 12 h of the collapse at {clock_label(0.0)}")
    return hours if 24.0 - hours > 1e-6 else 0.0


def _celsius(kelvin: float) -> str:
    """Whole degrees, with a true minus sign and no minus zero."""
    value = round(kelvin - 273.15)
    return f"{'−' if value < 0 else ''}{abs(value)} °C"


def _ratio_label(value: float) -> str:
    return f"×{value:g}" if value >= 1 else f"×1/{round(1 / value)}"


def _shown(fields: CaseFields) -> slice:
    """Cells of the temperature map: the molasses and the top of the ground."""
    return slice(int(np.searchsorted(fields.faces, -GROUND_SHOWN + 1e-9)) - 1, None)


def check_scales(fields: CaseFields) -> None:
    """Fail if a value of the maps or of the surface heat lies outside the fixed scales."""
    celsius = fields.temperature[:, _shown(fields)] - 273.15
    surface = np.concatenate([fields.heat["sun"], fields.heat["air and sky"]])
    for name, values, (low, high) in (
        ("viscosity ratio", fields.ratio, VISCOSITY_RANGE),
        ("temperature [degC]", celsius, TEMPERATURE_RANGE),
        ("surface heat flux [W/m2]", surface, HEAT_RANGE),
    ):
        if values.min() < low or values.max() > high:
            raise ValueError(f"{fields.case.day}, {fields.case.thickness:g} m: {name} of {values.min():.3g} to "
                             f"{values.max():.3g} leaves the scale {low:g} to {high:g}")


def _axes(fig: Figure, x: float, y: float, w: float, h: float) -> Axes:
    ax = fig.add_axes((x / WIDTH, 1.0 - (y + h) / HEIGHT, w / WIDTH, h / HEIGHT))
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


def _text(fig: Figure, x: float, y: float, text: str, **kwargs) -> None:
    fig.text(x / WIDTH, 1.0 - y / HEIGHT, text, **kwargs)


def _colour_bar(fig: Figure, row: str, cmap, norm, label: str, ticks: Sequence[float], fmt) -> None:
    top, height = ROWS[row]
    cax = _axes(fig, CBAR_X, top, CBAR_WIDTH, height)
    bar = fig.colorbar(ScalarMappable(norm, cmap), cax=cax, ticks=list(ticks))
    bar.outline.set_visible(False)
    cax.minorticks_off()
    cax.set_yticklabels([fmt(t) for t in ticks])
    cax.tick_params(length=2, labelsize=7.5)
    bar.set_label(label, fontsize=8)


def _map(ax: Axes, hours: np.ndarray, faces: np.ndarray, values: np.ndarray, cmap, norm) -> None:
    """Map of ``values`` (times, cells) over the intervals that end at each output but the first."""
    if hours.size > 1:
        ax.pcolormesh(hours, faces * 100.0, values[1:].T, cmap=cmap, norm=norm)


def _draw_day(fig: Figure, fields: CaseFields, k: int, column: int) -> None:
    day = DAYS[fields.case.day]
    left = LEFT + column * PITCH
    hours = fields.hours[: k + 1]
    thickness = fields.case.thickness * 100.0
    sunset = sun.sunset(day.day, day.site) - COLLAPSE_HOUR

    _text(fig, left, 0.72, day.name, fontsize=11, color=pp.INK, va="center")
    _text(fig, left + PANEL_WIDTH, 0.72, f"air {_celsius(fields.air[k])}", fontsize=9, color=pp.INK_SECONDARY,
          ha="right", va="center")

    captions = {
        "viscosity": f"Viscosity relative to the start   whole layer ×{fields.ratio_flow[k]:.1f}",
        "temperature": f"Temperature   surface {_celsius(fields.surface[k])}, bottom {_celsius(fields.contact[k])}",
    }
    if column == 0:
        captions["heat"] = "Heat into the molasses"
    axes = {}
    for row, (top, height) in ROWS.items():
        axes[row] = _axes(fig, left, top, PANEL_WIDTH, height)
        if row in captions:
            _text(fig, left, top - CAPTION, captions[row], fontsize=9, color=pp.INK_SECONDARY)

    ax = axes["viscosity"]
    _map(ax, hours, fields.molasses_faces, fields.ratio[: k + 1], VISCOSITY_CMAP, LogNorm(*VISCOSITY_RANGE))
    ax.set_ylim(0.0, thickness)
    ax.set_yticks([0.0, thickness / 2, thickness], [f"{v:g}" for v in (0.0, thickness / 2, thickness)])

    ax = axes["temperature"]
    shown = _shown(fields)
    _map(ax, hours, fields.faces[shown], fields.temperature[: k + 1, shown] - 273.15, pp.TEMPERATURE_CMAP,
         Normalize(*TEMPERATURE_RANGE))
    ax.axhline(0.0, color=pp.INK, lw=1.0)
    ax.set_ylim(-GROUND_SHOWN * 100.0, thickness)
    ticks = {0.0: "street", thickness: f"{thickness:g}"}
    if GROUND_SHOWN / (GROUND_SHOWN + fields.case.thickness) >= 0.15:  # else the labels run into each other
        ticks[-GROUND_SHOWN * 100.0] = f"−{GROUND_SHOWN * 100:g}"
    ax.set_yticks(list(ticks), list(ticks.values()))

    ax = axes["heat"]
    ax.grid(True, color=pp.GRIDLINE, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.axhline(0.0, color=pp.AXIS, lw=0.9)
    for name, colour in HEAT_COLOURS.items():
        ax.plot(hours, fields.heat[name][: k + 1], color=colour, lw=2.0, solid_capstyle="round", label=name)
    ax.set_ylim(*HEAT_RANGE)
    ax.set_yticks(HEAT_TICKS, [f"{v}".replace("-", "−") for v in HEAT_TICKS])
    if column == 1:
        ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=8, handlelength=1.2,
                  columnspacing=1.4, borderaxespad=0.0, borderpad=0.2)

    clock_hours = np.arange(14, 25, 2)
    for row, ax in axes.items():
        ax.set_xlim(0.0, DURATION / 3600.0)
        ax.set_xticks(clock_hours - COLLAPSE_HOUR,
                      [f"{h % 24:02d}:00" for h in clock_hours] if row == "heat" else [])
        ax.tick_params(axis="x", length=2)
        ax.axvline(hours[-1], color=pp.INK, lw=1.0, clip_on=False)
        if hours[-1] >= sunset:
            ax.axvline(sunset, color=pp.INK_MUTED, lw=0.9, ls=(0, (1, 2)))
        if column == 1:
            ax.set_yticklabels([])
        else:
            top, height = ROWS[row]
            _text(fig, 0.17, top + height / 2, "W/m²" if row == "heat" else "Height [cm]", rotation=90,
                  ha="center", va="center", fontsize=8, color=pp.INK_SECONDARY)
    if hours[-1] >= sunset:
        axes["heat"].annotate("sunset", (sunset, 1.0), xycoords=("data", "axes fraction"), xytext=(3, -2),
                              textcoords="offset points", ha="left", va="top", fontsize=7.5, color=pp.INK_MUTED)


def draw_frame(days: Sequence[CaseFields], k: int, revision: str = "") -> Figure:
    """Frame at output ``k`` of the runs of two days with the same layer, left to right."""
    thickness = {f.case.thickness for f in days}
    if len(thickness) != 1 or len(days) != 2:
        raise ValueError("a frame shows two days with the same layer")
    mpl.rcParams.update(pp._RC)
    fig = Figure(figsize=(WIDTH, HEIGHT), facecolor=pp.SURFACE)
    _text(fig, 0.15, 0.3, f"Molasses {thickness.pop() * 100:g} cm deep on the street", fontsize=13, weight="bold",
          color=pp.INK, va="center")
    _text(fig, WIDTH - 0.15, 0.3, f"{clock_label(days[0].hours[k])} EST", fontsize=16, weight="bold", color=pp.INK,
          ha="right", va="center")
    for column, fields in enumerate(days):
        _draw_day(fig, fields, k, column)
    _colour_bar(fig, "viscosity", VISCOSITY_CMAP, LogNorm(*VISCOSITY_RANGE), "thinner        thicker",
                VISCOSITY_TICKS, _ratio_label)
    _colour_bar(fig, "temperature", pp.TEMPERATURE_CMAP, Normalize(*TEMPERATURE_RANGE), "°C", TEMPERATURE_TICKS,
                lambda t: f"{t:g}")
    wind = days[0].case.wind
    _text(fig, 0.15, HEIGHT - 0.08,
          f"1D cooling column, cooling/ at {revision or 'working tree'}: layer at rest on granite, clear sky, "
          f"wind {wind:g} m/s. Viscosity: Andrade law, fitted at 0–10 °C and extrapolated beyond.",
          fontsize=6.5, color=pp.INK_MUTED, va="bottom")
    return fig


# Per-process render settings, set once by the pool initializer
_settings: dict = {}


def _init_worker(days: list[CaseFields], frames_dir: Path, dpi: float, revision: str) -> None:
    _settings.update(days=days, frames_dir=frames_dir, dpi=dpi, revision=revision)


def _render(k: int) -> None:
    s = _settings
    draw_frame(s["days"], k, s["revision"]).savefig(s["frames_dir"] / (FRAME_PATTERN % k), dpi=s["dpi"])


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m cooling.animate", description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True, help="output directory (frames in OUT/frames)")
    p.add_argument("--name", default="cooling-heatmap", help="base name of the files (default: cooling-heatmap)")
    p.add_argument("--thickness", type=float, default=0.1, help="layer thickness [m] (default: 0.1)")
    p.add_argument("--every", type=float, default=1.0, help="simulated time between frames [min] (default: 1)")
    p.add_argument("--fps", type=float, default=25.0, help="frames per second of the mp4 (default: 25)")
    p.add_argument("--gif-fps", type=float, default=12.5, help="GIF frame rate (default: 12.5)")
    p.add_argument("--gif-speed", type=float, default=1.0, help="GIF speed relative to the mp4 (default: 1)")
    p.add_argument("--gif-width", type=int, default=960, help="GIF width [px] (default: 960)")
    p.add_argument("--hold", type=float, default=3.0, help="hold the last frame [s] (default: 3)")
    p.add_argument("--dpi", type=float, default=200.0, help="frame resolution (default: 200 -> 1920 px)")
    p.add_argument("--revision", default="", help="label of the code revision, for the footer")
    p.add_argument("--at", nargs="+", metavar="HH:MM", help="write only the frames at these clock times, no video")
    p.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1), help="parallel render processes")
    return p.parse_args(argv)


def check_options(args: argparse.Namespace) -> None:
    """Fail on numbers that would only raise while the frames are drawn or encoded."""
    for name in ("thickness", "every", "fps", "gif_fps", "gif_speed", "gif_width", "dpi", "jobs"):
        value = getattr(args, name)
        if not (math.isfinite(value) and value > 0):
            raise ValueError(f"--{name.replace('_', '-')} must be positive (got {value:g})")
    if not (math.isfinite(args.hold) and args.hold >= 0):
        raise ValueError(f"--hold must not be negative (got {args.hold:g})")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    ffmpeg = shutil.which("ffmpeg")
    if ffmpeg is None and not args.at:
        print("Error: ffmpeg not found on PATH", file=sys.stderr)
        return 1
    try:
        check_options(args)
        hours = [hours_at(c) for c in args.at or ()]
        days = [run_fields(Case(day, args.thickness), args.every * 60.0) for day in DAYS]
        for fields in days:
            check_scales(fields)
    except ValueError as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1

    args.out.mkdir(parents=True, exist_ok=True)
    if args.at:
        for clock, h in zip(args.at, hours, strict=True):
            k = int(np.argmin(np.abs(days[0].hours - h)))
            if abs(days[0].hours[k] - h) > 1e-6:
                print(f"Error: no output at {clock} (--every {args.every:g} min)", file=sys.stderr)
                return 1
            out = args.out / f"{args.name}-{clock_label(h).replace(':', '')}.png"
            draw_frame(days, k, args.revision).savefig(out, dpi=args.dpi)
            print(f"  {out}")
        return 0

    frames_dir = args.out / "frames"
    frames_dir.mkdir(parents=True, exist_ok=True)
    for old in frames_dir.glob("frame_*.png"):
        old.unlink()
    count = days[0].hours.size
    print(f"Rendering {count} frames with {args.jobs} processes -> {frames_dir}", flush=True)
    with ProcessPoolExecutor(args.jobs, initializer=_init_worker,
                             initargs=(days, frames_dir, args.dpi, args.revision)) as pool:
        for done, _ in enumerate(pool.map(_render, range(count), chunksize=4), start=1):
            if done % 100 == 0 or done == count:
                print(f"  {done}/{count}", flush=True)

    mp4, gif = args.out / f"{args.name}.mp4", args.out / f"{args.name}.gif"
    print(f"Encoding {mp4} ({args.fps:g} fps) and {gif} ({args.gif_fps:g} fps)", flush=True)
    encode_mp4(ffmpeg, frames_dir, args.fps, args.hold, mp4)
    encode_gif(ffmpeg, frames_dir, args.fps * args.gif_speed, args.gif_fps, args.gif_width, args.hold, gif)
    for path in (mp4, gif):
        print(f"  {path}: {path.stat().st_size / 1024**2:.1f} MB")
    if gif.stat().st_size > GIF_SIZE_BUDGET:
        print(f"Warning: the GIF exceeds {GIF_SIZE_BUDGET / 1024**2:.0f} MB; consider a lower --gif-fps or "
              "--gif-width, or a higher --gif-speed", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
