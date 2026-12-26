"""Japanese figures of the talk (lt-slides/), drawn for a screen in VRChat.

The figures of the README are English and small; these show the same numbers
with few series, large labels in the font of the deck, and the reading of the
figure written into it. ``make talk-figures`` writes them all.

- ``speed``: front speed of the real tank at a depth of 0.1 m against the
  35 mph of the accounts and the estimates of Sharp et al. (2016). Left, the
  first seconds of three runs; right, the peak of every run on the same axis.
  The speeds are those of ``post.prior_work`` (the README).
- ``leg``: estimated drag on one leg moved through the molasses, against its
  speed (``leg_drag``), with the line it would follow if it were proportional
  to the speed.

Command line (host: uv)::

    python -m post.talk_figures speed CASE [CASE ...] --out FILE
    python -m post.talk_figures leg --out FILE

Colours: brown for the round spreading (wedge), darker for a higher viscosity,
blue for the straight one (slice); checked for colour-vision deficiency. The
text is drawn as paths, so the SVGs need no font where they are shown.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FONT_DIR = ROOT / "lt-slides" / ".cache" / "fonts"
FONT_FILES = ("ZenMaruGothic-Medium.ttf", "ZenMaruGothic-Bold.ttf")
FONT_FAMILY = "Zen Maru Gothic"

# Colours of the deck (lt-slides/slides-jp/styles/custom-style.css)
SURFACE = "#FFFFFF"  # the white mount of the figures
INK = "#2E2A24"
INK_MUTED = "#6A5A48"
GRID = "#E6DECF"
BAND = "#EED6A6"
ROUND_THIN = "#C07B28"
ROUND_THIN_TEXT = "#8F5712"  # the same hue, dark enough for text
ROUND = "#84430E"
STRAIGHT = "#2367B8"

SPEED_DEPTH = 0.1  # [m] the front of the figure, that of the README's distances
SPEED_T_MAX = 8.0  # [s]
SPEED_READ = 12.0  # [s] written times read for the figure; every run peaks in the first 3 s (docs/prior/summary.json)
SPEED_Y_MAX = 25.0  # [m/s]
SPEED_THIN = 3.7  # [Pa s] the thinnest molasses, drawn next to the central one
SPEED_CENTRAL = 55.0  # [Pa s]

# The leg of the estimate: a cylinder in molasses of the runs' density
LEG_DIAMETER = 0.12  # [m]
LEG_DEPTH = 0.4  # [m] assumed; 0.23-0.44 m on the axis after 10 min at 20-200 Pa s (README)
RHO = 1430.0  # [kg/m^3]
GRAVITY = 9.80665  # [m/s^2] standard gravity, to give the force in kgf
LEG_VISCOSITIES = (55.0, 3.7)  # [Pa s]
LEG_SPEEDS = (0.5, 1.0, 2.0)  # [m/s] the marked speeds


def leg_drag(speed: np.ndarray | float, mu: float, diameter: float = LEG_DIAMETER, depth: float = LEG_DEPTH,
             rho: float = RHO) -> np.ndarray:
    """Drag [N] on a vertical cylinder moved sideways through a layer.

    F = 1/2 rho C_D D h U^2 with C_D = 1 + 10 Re^(-2/3), the approximation for
    a long cylinder, and Re = rho U D / mu. The free surface and the ground
    are left out, and the molasses is Newtonian.

    Args:
        speed: Speed of the leg [m/s], >= 0.
        mu: Viscosity [Pa s].
        diameter: Diameter of the leg [m].
        depth: Depth of the layer [m].
        rho: Density [kg/m^3].

    Raises:
        ValueError: If a speed is negative or a property is not positive.
    """
    u = np.asarray(speed, dtype=float)
    if np.any(u < 0) or not np.isfinite(u).all():
        raise ValueError("the speed must be finite and not negative")
    if min(mu, diameter, depth, rho) <= 0:
        raise ValueError("viscosity, diameter, depth and density must be positive")
    # C_D U^2 = U^2 + 10 (mu / (rho D))^(2/3) U^(4/3): no division by U = 0
    viscous = 10.0 * (mu / (rho * diameter)) ** (2.0 / 3.0) * u ** (4.0 / 3.0)
    return 0.5 * rho * diameter * depth * (u**2 + viscous)


def use_deck_font(font_dir: Path = FONT_DIR) -> None:
    """Register the font of the deck with matplotlib.

    Raises:
        FileNotFoundError: If the TTFs are not in the cache of ``make -C lt-slides fonts``.
    """
    from matplotlib import font_manager

    for name in FONT_FILES:
        path = font_dir / name
        if not path.is_file():
            raise FileNotFoundError(f"{path} not found: run 'make -C lt-slides fonts' first")
        font_manager.fontManager.addfont(str(path))


def rc() -> dict:
    """rcParams of the figures while they are drawn."""
    return {
        "font.family": FONT_FAMILY, "font.weight": 500, "axes.labelweight": 500, "axes.titleweight": 500, "font.size": 16,
        "axes.edgecolor": INK_MUTED, "axes.linewidth": 1.0, "axes.labelcolor": INK, "axes.facecolor": SURFACE,
        "xtick.color": INK_MUTED, "ytick.color": INK_MUTED, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "text.color": INK, "axes.unicode_minus": False,
    }


def save(fig, out: Path) -> None:
    """Write the figure as SVG with its text as paths; without a date and with fixed ids, a rerun gives the same bytes."""
    import matplotlib as mpl

    out.parent.mkdir(parents=True, exist_ok=True)
    # Read when the figure is written, not when it is drawn
    with mpl.rc_context({"svg.fonttype": "path", "svg.hashsalt": "boston-molasses-talk"}):
        fig.savefig(out, format="svg", metadata={"Date": None})


def _clean(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, axis="y", color=GRID, lw=1.0)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


def read_start(path: Path, t_max: float = SPEED_READ):
    """``post.prior_work.read_run`` cut to the written times up to ``t_max`` (only those are read)."""
    import dataclasses

    from post.escape import read_fronts
    from post.frames import load_case
    from post.prior_work import Run

    info = load_case(path)
    info = dataclasses.replace(info, times=tuple(n for n in info.times if float(n) <= t_max))
    dx = float(np.median(np.diff(np.unique(info.grid.x))))
    return Run(fronts=read_fronts(path, info), dx=dx, ritter_speed=info.front_speed,
               axisymmetric=info.grid.axisymmetric)


def speed_figure(runs: list):
    """Front speed against time for three runs, and the peak of every run.

    Args:
        runs: ``post.prior_work.Run`` of each case: wedges of distinct
            viscosities, ``SPEED_THIN`` and ``SPEED_CENTRAL`` among them, and
            one slice.

    Raises:
        ValueError: If a run the figure needs is missing or given twice.
    """
    import matplotlib as mpl
    from matplotlib.figure import Figure

    from post.prior_work import HISTORICAL_MPH, HISTORICAL_SPEED, SHARP_SPEEDS, farthest_so_far, interval_speeds, peak_speed

    wedges = sorted((r for r in runs if r.axisymmetric), key=lambda r: r.fronts.mu0)
    slices = [r for r in runs if not r.axisymmetric]
    levels = [r.fronts.mu0 for r in wedges]
    if len(set(levels)) != len(levels) or not {SPEED_THIN, SPEED_CENTRAL} <= set(levels) or len(slices) != 1:
        raise ValueError(f"need one slice and wedges of distinct viscosities with {SPEED_THIN:g} and "
                         f"{SPEED_CENTRAL:g} Pa s (got {len(slices)} slices and wedges of {levels})")
    lo, hi = min(v for _, v in SHARP_SPEEDS), max(v for _, v in SHARP_SPEEDS)

    def speeds(r):
        return interval_speeds(r.fronts.times, farthest_so_far(r.fronts.fronts[SPEED_DEPTH]))

    with mpl.rc_context(rc()):
        fig = Figure(figsize=(11.2, 4.7), facecolor=SURFACE)
        left, right = fig.subplots(1, 2, sharey=True, width_ratios=(1.18, 1.0),
                                   gridspec_kw={"left": 0.068, "right": 0.995, "top": 0.88, "bottom": 0.15,
                                                "wspace": 0.03})
        for ax in (left, right):
            ax.axhspan(lo, hi, color=BAND, lw=0, zorder=0)
            ax.axhline(HISTORICAL_SPEED, color=INK, lw=2.6, zorder=1)
            _clean(ax)

        by_level = dict(zip(levels, wedges))
        lines = [(slices[0], STRAIGHT, (0, (5, 2)), 3.0),
                 (by_level[SPEED_THIN], ROUND_THIN, "-", 3.4),
                 (by_level[SPEED_CENTRAL], ROUND, "-", 3.4)]
        for r, colour, dashes, width in lines:
            t_a, t_b, u = speeds(r)
            keep = t_a < SPEED_T_MAX
            left.step(np.r_[t_a[keep], t_b[keep][-1]], np.r_[u[keep], u[keep][-1]], where="post",
                      color=colour, ls=dashes, lw=width, zorder=3)
        left.set(xlim=(0, SPEED_T_MAX), ylim=(0, SPEED_Y_MAX), xlabel="壁が消えてからの時間 [秒]",
                 ylabel="先端の速さ [m/s]")
        left.set_yticks([0, 5, 10, 15, 20, 25])
        left.set_title("先端の速さの移り変わり", loc="left", fontsize=17, fontweight="bold", pad=8)
        label = {"fontsize": 15.5, "fontweight": "bold", "va": "center"}
        left.text(3.75, 22.6, f"まっすぐ {slices[0].fronts.mu0:g} Pa·s", color=STRAIGHT, **label)
        left.text(4.6, 9.6, f"円く\n{SPEED_THIN:g} Pa·s", color=ROUND_THIN_TEXT, linespacing=1.25, **label)
        left.text(3.0, 9.6, f"円く\n{SPEED_CENTRAL:g} Pa·s", color=ROUND, ha="left", linespacing=1.25, **label)

        # Peaks on the same axis: a category per run, the slice set apart
        x = np.arange(len(wedges), dtype=float)
        x_slice = len(wedges) + 0.55
        right.axvline(len(wedges) - 0.22, color=GRID, lw=1.5, zorder=0)
        for xi, r, colour, marker in [*((xi, r, ROUND, "o") for xi, r in zip(x, wedges)),
                                      (x_slice, slices[0], STRAIGHT, "D")]:
            peak = peak_speed(*speeds(r))["speed"]
            right.vlines(xi, 0, peak, color=colour, lw=2.0, alpha=0.35, zorder=2)
            # Filled where the peak reaches the 35 mph, hollow and labelled below where it does not
            reached = peak >= HISTORICAL_SPEED
            right.plot([xi], [peak], marker=marker, ms=12, mfc=colour if reached else SURFACE, mec=colour, mew=2.6,
                       zorder=4)
            right.text(xi, peak + (1.1 if reached else -1.1), f"{peak:.1f}", ha="center",
                       va="bottom" if reached else "top", fontsize=16.5, fontweight="bold", zorder=5,
                       bbox=None if reached else {"facecolor": SURFACE, "edgecolor": "none", "pad": 1.0})
        right.set_xlim(-0.75, x_slice + 0.95)
        right.set_xticks([*x, x_slice], [f"{m:g}" for m in levels] + [f"{slices[0].fronts.mu0:g}"])
        right.set_xlabel("糖蜜の粘度 [Pa·s]（右ほど流れにくい）", x=0.42)
        right.set_title("一番速いときの速さ", loc="left", fontsize=17, fontweight="bold", pad=8)
        right.text(0.42 * len(wedges), 2.0, "円く広がる", ha="center", color=ROUND, fontsize=15.5, fontweight="bold",
                   bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 2.5}, zorder=5)
        right.text(x_slice, 2.0, "まっすぐ", ha="center", color=STRAIGHT, fontsize=15.5, fontweight="bold",
                   bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 2.5}, zorder=5)
        # The two references, named once each at the left end, where no peak hides them
        line = {"color": INK, "lw": 1.4, "zorder": 6}
        right.plot([-0.55, -0.55], [HISTORICAL_SPEED, 11.6], **line)
        right.text(-0.62, 11.2, f"黒い線: 時速{HISTORICAL_MPH:g}マイル = {HISTORICAL_SPEED:.1f} m/s\n"
                   "● 届いた　○ 届かない", va="top", fontsize=15, linespacing=1.45, zorder=5,
                   bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 2.0})
        right.plot([-0.55, -0.55], [0.5 * (lo + hi) + 0.4, 20.6], **line)
        right.text(-0.62, 24.4, f"黄色い帯: Sharp らの見積もり\n{lo:.1f}〜{hi:.1f} m/s", va="top", fontsize=15,
                   linespacing=1.3)
    return fig


def leg_figure():
    """Drag on a leg against its speed, for the central and the thinnest molasses."""
    import matplotlib as mpl
    from matplotlib.figure import Figure

    with mpl.rc_context(rc()):
        fig = Figure(figsize=(6.4, 4.7), facecolor=SURFACE)
        ax = fig.subplots(gridspec_kw={"left": 0.125, "right": 0.985, "top": 0.97, "bottom": 0.145})
        u = np.linspace(0.0, LEG_SPEEDS[-1], 201)
        marks = np.array(LEG_SPEEDS)
        # Proportional to the speed, from the first marked speed of the central molasses
        slope = leg_drag(marks[0], LEG_VISCOSITIES[0]) / GRAVITY / marks[0]
        ax.plot(u, slope * u, color=INK_MUTED, lw=2.0, ls=(0, (4, 3)), zorder=2)
        for mu, colour in zip(LEG_VISCOSITIES, (ROUND, ROUND_THIN)):
            ax.plot(u, leg_drag(u, mu) / GRAVITY, color=colour, lw=3.6, zorder=3)
            values = leg_drag(marks, mu) / GRAVITY
            ax.plot(marks, values, ls="none", marker="o", ms=10, color=colour, mec=SURFACE, mew=1.5, zorder=4,
                    clip_on=False)
            for x, v in zip(marks, values):
                above = mu == LEG_VISCOSITIES[0] or x == marks[-1]
                if not above and x == marks[0]:
                    continue  # it would lie on the axis
                ax.annotate(f"{v:.1f}", (x, v), xytext=(-7, 7) if above else (3, -9), textcoords="offset points",
                            ha="right" if above else "center", va="bottom" if above else "top",
                            fontsize=17, fontweight="bold", annotation_clip=False)
        _clean(ax)
        ax.set(xlim=(0, 2.72), ylim=(0, 62), ylabel="抵抗の力 [kg重]")
        ax.set_xlabel("脚を動かす速さ [m/s]", x=1.0 / 2.72)
        ax.set_xticks([0, 0.5, 1.0, 1.5, 2.0], ["0", "0.5", "1", "1.5", "2"])
        # Each line is named at its right end
        label = {"fontsize": 16.5, "fontweight": "bold", "va": "center"}
        end = LEG_SPEEDS[-1] + 0.09
        ax.text(end, leg_drag(marks[-1], LEG_VISCOSITIES[0]) / GRAVITY, f"{LEG_VISCOSITIES[0]:g} Pa·s", color=ROUND,
                **label)
        ax.text(end, leg_drag(marks[-1], LEG_VISCOSITIES[1]) / GRAVITY, f"{LEG_VISCOSITIES[1]:g} Pa·s",
                color=ROUND_THIN_TEXT, **label)
        ax.text(end - 0.03, slope * marks[-1] + 1.0, "速さに比例\nするなら", color=INK_MUTED, fontsize=14.5, va="center",
                linespacing=1.25)
    return fig


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.talk_figures", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="figure", required=True)
    speed = sub.add_parser("speed", help="front speed against the 35 mph and Sharp et al.")
    speed.add_argument("cases", type=Path, nargs="+", help="finished tank runs: the wedges and one slice")
    leg = sub.add_parser("leg", help="drag on a leg against its speed")
    for q in (speed, leg):
        q.add_argument("--out", type=Path, required=True, help="figure to write (SVG)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        use_deck_font()
        if args.figure == "speed":
            from post.metrics import check_finished

            if errors := check_finished(args.cases):
                raise ValueError("; ".join(errors))
            fig = speed_figure([read_start(c) for c in args.cases])
        else:
            fig = leg_figure()
    except (OSError, KeyError, ValueError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1
    save(fig, args.out)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
