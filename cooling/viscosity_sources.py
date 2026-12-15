"""Viscosity of molasses against temperature: the sources and the variants of the runs.

One figure, two panels sharing a log viscosity axis:

- left, the sources against temperature: the measurements of Sharp, Kennedy
  & Rubinstein (2016) read off their slides, the Broadfoot & Steindl (1980)
  correlation, Shah's (2017) measurements at 30 degC, and the Andrade law of
  the solver through ``central``;
- right, the seven viscosities the VOF runs start from, all at 10 degC, with
  the basis of each.

The numbers of the sources are those of the wiki pages "Molasses properties"
and "Prior work on the flood"; the variants are those of ``cooling.properties``
(the values of scripts/set_step.sh). The figure is written byte for byte the
same on every run of the same code (fixed ``svg.hashsalt``, no date).

Usage:
    python -m cooling.viscosity_sources --out docs/media/viscosity-sources.svg [--revision REV]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from cooling.figures import _figure, _pp, _spread
from cooling.properties import (
    MOLASSES_B,
    MOLASSES_MU0,
    MOLASSES_MU0_THIN,
    MOLASSES_T0,
    andrade_viscosity,
    broadfoot_steindl_viscosity,
)

KELVIN = 273.15
RUN_C = MOLASSES_T0 - KELVIN  # [degC] start temperature of the runs, T0 of mu0
JULY_C = 31.4  # [degC] start of the July day of the cooling column: air at 12:40 plus 5 degC

# Sharp, Kennedy & Rubinstein (2016), slides: three rheometer runs at 1.5 1/s,
# read off the plot ([degC], [Pa s]); wiki "Prior work on the flood", Rheology
SHARP_SHEAR = 1.5  # [1/s]
SHARP_RUNS = {
    "Exp 1": ((-10.0, 55.0), (0.0, 10.0)),
    "Exp 2": ((-5.0, 39.0), (0.0, 15.0), (5.0, 6.9), (10.0, 3.7)),
    "Exp 3": ((-15.0, 139.0), (-12.5, 65.0), (-10.0, 40.0), (-7.5, 22.0), (-5.0, 17.0), (-2.5, 4.6), (0.0, 4.6)),
}
SHARP_ESTIMATE = (6.0, 30.0)  # [Pa s] their estimate for the molasses at the collapse; no temperature given
ESTIMATE_X = 1.06  # [axes fraction] the estimate is drawn beside the temperature axis, right of it

# Broadfoot & Steindl (1980) at the inputs of low, central and high
BS_DRY_SUBSTANCE = (76.0, 78.0, 80.0)  # [%]
BS_PURITY = 40.0  # [%]
BS_SHEAR = 10.0  # [1/s]

# Shah (2017), Tables 3-4 and 3-6: the four samples near 81 Brix at 30 degC,
# power law (n, K [Pa s^n])
SHAH_C = 30.0  # [degC]
SHAH_SAMPLES = ((0.83, 9.82), (0.77, 17.90), (0.80, 12.97), (0.78, 29.56))

VARIANT_BASIS = {
    "high": "B&S, DS 80 %",
    "central": "B&S, DS 78 %",
    "low": "B&S, DS 76 %",
    "jul-bs78": "B&S, DS 78 %, at 31.4 °C",
    "jul-andrade": "central moved to 31.4 °C",
    "jan-sharp-est": "low end of Sharp's estimate",
    "jan-sharp-exp2": "Sharp's Exp 2 at 10 °C",
}

SOURCE_COLOUR = "#f47230"  # Sharp et al.: orange slot of the palette of cooling.figures
SHAH_COLOUR = "#00b894"  # Shah: aqua slot
T_RANGE = (-16.0, 34.0)  # [degC]
MU_RANGE = (2.0, 1000.0)  # [Pa s]
MU_TICKS = (2, 5, 10, 20, 50, 100, 200, 500, 1000)
SALT = "boston-molasses-viscosity-sources"


def variants() -> dict[str, float]:
    """The seven viscosities of the runs at 10 degC [Pa s], thinnest first."""
    merged = {**MOLASSES_MU0, **MOLASSES_MU0_THIN}
    return dict(sorted(merged.items(), key=lambda item: item[1]))


def shah_viscosities(shear_rate: float = BS_SHEAR) -> np.ndarray:
    """Shah's samples near 81 Brix at ``shear_rate`` [Pa s]: K * shear_rate^(n - 1)."""
    return np.array([k * shear_rate ** (n - 1.0) for n, k in SHAH_SAMPLES])


def july_points() -> dict[str, float]:
    """The sources of the two July variants at 31.4 degC [Pa s], unrounded."""
    return {
        "jul-bs78": float(broadfoot_steindl_viscosity(78.0, BS_PURITY, JULY_C, BS_SHEAR)),
        "jul-andrade": float(andrade_viscosity(JULY_C + KELVIN, MOLASSES_MU0["central"], MOLASSES_B, MOLASSES_T0)),
    }


def _log_axis(ax) -> None:
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

    ax.set_yscale("log")
    ax.set_ylim(*MU_RANGE)
    ax.yaxis.set_major_locator(FixedLocator(MU_TICKS))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(NullLocator())


def _sources_panel(ax, pp) -> None:
    from matplotlib.lines import Line2D

    t = np.linspace(*T_RANGE, 201)
    for ds in BS_DRY_SUBSTANCE:
        mu = broadfoot_steindl_viscosity(ds, BS_PURITY, t, BS_SHEAR)
        ax.plot(t, mu, color=pp.INK_MUTED, linewidth=1.2, zorder=2)
        x = 22.0
        y = float(broadfoot_steindl_viscosity(ds, BS_PURITY, x, BS_SHEAR))
        ax.annotate(f"DS {ds:g} %", (x, y), xytext=(2, 3), textcoords="offset points", fontsize=7,
                    color=pp.INK_SECONDARY, ha="left", va="bottom", rotation=-14, rotation_mode="anchor")
    t_andrade = np.linspace(0.0, T_RANGE[1], 101)
    ax.plot(t_andrade, andrade_viscosity(t_andrade + KELVIN, MOLASSES_MU0["central"], MOLASSES_B, MOLASSES_T0),
            color=pp.REFERENCE, linestyle=pp.DASH, linewidth=1.2, zorder=2)

    markers = {"Exp 1": "o", "Exp 2": "s", "Exp 3": "^"}
    # (point labelled, offset [pt], ha, va): each label sits where no other line passes
    labels = {"Exp 1": (0, (6, 0), "left", "center"), "Exp 2": (0, (6, 0), "left", "center"),
              "Exp 3": (3, (-5, -2), "right", "top")}
    for name, points in SHARP_RUNS.items():
        tc, mu = np.array(points).T
        ax.plot(tc, mu, color=SOURCE_COLOUR, linewidth=0.9, marker=markers[name], markersize=4.5, zorder=4)
        k, offset, ha, va = labels[name]
        ax.annotate(name, (tc[k], mu[k]), xytext=offset, textcoords="offset points", fontsize=7,
                    color=pp.INK_SECONDARY, ha=ha, va=va)
    # No temperature is given for the estimate, so it stands beside the axis, not at a temperature
    beside = ax.get_yaxis_transform()  # x in axes fraction, y in data
    ax.plot([ESTIMATE_X, ESTIMATE_X], SHARP_ESTIMATE, color=SOURCE_COLOUR, alpha=0.3, linewidth=9,
            solid_capstyle="butt", transform=beside, clip_on=False, zorder=1)
    ax.annotate("estimate at the collapse,\nno temperature given", (ESTIMATE_X, SHARP_ESTIMATE[1]),
                xycoords=beside, xytext=(0, 4), textcoords="offset points", ha="center", va="bottom",
                fontsize=6.5, color=pp.INK_SECONDARY, annotation_clip=False)

    shah = shah_viscosities()
    ax.plot(np.full(shah.size, SHAH_C), shah, linestyle="none", marker="D", markersize=4.5, color=SHAH_COLOUR,
            zorder=4)

    mu_runs = np.array(list(variants().values()))
    ax.plot(np.full(mu_runs.size, RUN_C), mu_runs, linestyle="none", marker="o", markersize=5, color=pp.SERIES,
            markeredgecolor=pp.SURFACE, markeredgewidth=0.6, zorder=5)
    july = july_points()
    ax.plot([JULY_C, JULY_C], list(july.values()), linestyle="none", marker="o", markersize=5,
            markerfacecolor=pp.SURFACE, markeredgecolor=pp.SERIES, markeredgewidth=1.0, zorder=5)

    # Each label on the side of its line where no curve crosses it
    for x, text, dx, ha in ((RUN_C, "10 °C: start of the runs", 3, "left"),
                            (JULY_C, "31.4 °C: start of the July day", -3, "right")):
        ax.axvline(x, color=pp.AXIS, linewidth=0.8, zorder=0)
        ax.annotate(text, (x, MU_RANGE[1]), xytext=(dx, -4), textcoords="offset points", rotation=90, ha=ha,
                    va="top", fontsize=7, color=pp.INK_SECONDARY)

    _log_axis(ax)
    ax.set_xlim(*T_RANGE)
    ax.set_xticks(np.arange(-15, 35, 5))
    ax.set_xlabel("temperature [°C]")
    ax.set_ylabel("viscosity [Pa s] (log)")
    handles = [
        Line2D([], [], color=SOURCE_COLOUR, marker="o", markersize=4.5, linewidth=0.9,
               label=f"Sharp et al. (2016), rheometer at {SHARP_SHEAR:g} 1/s (read off)"),
        Line2D([], [], color=SOURCE_COLOUR, alpha=0.3, linewidth=6,
               label="Sharp et al. (2016), estimate at the collapse (beside the axis)"),
        Line2D([], [], color=pp.INK_MUTED, linewidth=1.2,
               label=f"Broadfoot & Steindl (1980), P {BS_PURITY:g} %, {BS_SHEAR:g} 1/s (extrapolated)"),
        Line2D([], [], color=SHAH_COLOUR, marker="D", markersize=4.5, linestyle="none",
               label=f"Shah (2017), 4 samples near 81 Brix at {SHAH_C:g} °C, at {BS_SHEAR:g} 1/s"),
        Line2D([], [], color=pp.REFERENCE, linestyle=pp.DASH, linewidth=1.2,
               label=f"Andrade law of the solver through central, B = {MOLASSES_B / 1e3:g} × 10³ K"),
        Line2D([], [], color=pp.SERIES, marker="o", markersize=5, linestyle="none",
               markeredgecolor=pp.SURFACE, label="runs at 10 °C (filled); July sources at 31.4 °C (open)"),
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=7,
              borderaxespad=0.0, handlelength=2.2, columnspacing=1.2)


def _runs_panel(ax, pp) -> None:
    mu = variants()
    values = np.array(list(mu.values()))
    lo, hi = np.log10(MU_RANGE)
    pos = 10 ** _spread(np.log10(values), 0.075 * (hi - lo), lo, hi)
    ax.plot(np.zeros(values.size), values, linestyle="none", marker="o", markersize=5, color=pp.SERIES,
            markeredgecolor=pp.SURFACE, markeredgewidth=0.6, zorder=5)
    for (name, value), y in zip(mu.items(), pos, strict=True):
        ax.annotate("", (0.0, value), xytext=(0.22, y),
                    arrowprops={"arrowstyle": "-", "color": pp.AXIS, "linewidth": 0.6, "shrinkA": 0, "shrinkB": 3})
        ax.text(0.25, y, f"{name}  {value:g}", fontsize=7.5, color=pp.INK, ha="left", va="bottom")
        ax.text(0.25, y, VARIANT_BASIS[name], fontsize=6.5, color=pp.INK_MUTED, ha="left", va="top")
    _log_axis(ax)
    ax.set_xlim(-0.1, 1.6)
    ax.set_xticks([])
    ax.grid(False, axis="x")
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="y", labelleft=False)
    ax.set_title("the runs, μ0 at 10 °C [Pa s]", fontsize=8, color=pp.INK_SECONDARY, loc="left")


def figure(out: Path, revision: str = "") -> Path:
    """Write the figure to ``out`` (SVG) and return the path."""
    _, pp = _pp()
    fig, axes = _figure(SALT, (pp.FIG_WIDTH, 6.0), 1, 2, sharey=True, gridspec_kw={"width_ratios": (3.4, 1.0)})
    _sources_panel(axes[0, 0], pp)
    _runs_panel(axes[0, 1], pp)
    fig.suptitle("Viscosity of molasses: the sources and the seven variants of the runs", x=0.01, ha="left",
                 color=pp.INK, fontsize=10)
    source = (
        "Sources: Sharp, Kennedy & Rubinstein (2016), slides of APS DFD L27.8, read off by us; Broadfoot & Steindl "
        "(1980) as printed by Rackemann (2005, eq. 2.10), fitted for factory conditions well above 20 °C; "
        "Shah (2017), Tables 3-4 and 3-6, moved to 10 1/s as K 10^(n-1). Variants: scripts/set_step.sh. "
        f"cooling/viscosity_sources.py at {revision or 'working tree'}."
    )
    fig.text(0.01, 0.01, source, color=pp.INK_MUTED, fontsize=6.5, va="bottom", wrap=True)
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"Date": None})
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True, help="SVG to write")
    parser.add_argument("--revision", default="", help="revision written into the figure")
    args = parser.parse_args(argv)
    print(f"wrote {figure(args.out, args.revision)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
