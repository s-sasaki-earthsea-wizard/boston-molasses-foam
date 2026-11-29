"""Figure of the rest-layer comparison (post/rest_layer.py): profiles near the bottom and two ratios over time."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from cooling.analytic import surface_step
from post.foamio import field_path, read_internal_field, time_dirs
from post.rest_layer import RestCase, compare

PROFILE_TIMES = ((60.0, 25e-3), (600.0, 50e-3))  # (time [s], height shown [m])
# One blue, light (coarse first cell) to dark (fine); validated as an ordinal ramp
# on the surface #fcfcfb (dataviz validate_palette.js --ordinal)
RAMP = ("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
MARKERS = ("o", "s", "^", "D")
MARKED_TIMES = (60.0, 120.0, 600.0)  # [s] markers on the lines over time
KELVIN = 273.15


def _label(case: RestCase) -> str:
    return f"first cell {case.widths[0] * 1e3:g} mm"


def _check_same_conditions(cases: list[RestCase]) -> None:
    """One figure compares cells only: the erfc curve and the footer are those of every case.

    Raises:
        ValueError: If the cases differ in initial or bottom temperature,
            diffusivity of the liquid, or recorded ground.
    """
    ref = cases[0]
    for case in cases[1:]:
        for name, a, b in (("initial temperature [K]", ref.initial, case.initial),
                           ("bottom temperature [K]", ref.bottom, case.bottom),
                           ("diffusivity of the liquid [m2/s]", ref.liquid.diffusivity, case.liquid.diffusivity)):
            if not math.isclose(a, b, rel_tol=1e-12):
                raise ValueError(f"{case.path} and {ref.path} differ in the {name}: {b:g} and {a:g}; "
                                 "one figure takes cases that differ in their cells only")
        if (case.ground, case.ground_t) != (ref.ground, ref.ground_t):
            raise ValueError(f"{case.path} and {ref.path} differ in the recorded ground: "
                             f"{case.ground} at {case.ground_t} K and {ref.ground} at {ref.ground_t} K")


def _footer_ground(case: RestCase) -> str:
    """Where the bottom temperature comes from, as recorded in the case."""
    if case.ground is None or case.ground_t is None:
        return "ground not recorded"
    return f"contact with {case.ground} at {case.ground_t - KELVIN:g} °C"


def plot_profiles(cases: list[RestCase], out: Path) -> None:
    """Write the figure: T against height at PROFILE_TIMES, heat and stiff layer against the exact values."""
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.figure import Figure

    from post import plot as pp

    mpl.rcParams.update(pp._RC)
    mpl.rcParams["svg.hashsalt"] = "rest-layer"
    if not cases:
        raise ValueError("no case to plot")
    if len(cases) > len(RAMP):
        raise ValueError(f"at most {len(RAMP)} cases in one figure")
    _check_same_conditions(cases)
    # Coarse to fine: the lightest step goes to the largest first cell
    by_size = sorted(range(len(cases)), key=lambda i: -cases[i].widths[0])
    style = {i: (RAMP[len(RAMP) - len(cases) + k], MARKERS[k]) for k, i in enumerate(by_size)}

    fig = Figure(figsize=(9.6, 7.0), facecolor=pp.SURFACE)
    axes = fig.subplots(2, 2)
    for ax in axes.ravel():
        ax.grid(True, color=pp.GRIDLINE, linewidth=0.6)
        ax.set_axisbelow(True)

    for ax, (t, top) in zip(axes[0], PROFILE_TIMES, strict=True):
        ref = cases[0]
        y = np.linspace(0.0, top, 400)
        exact = surface_step(y, t, ref.initial, ref.bottom, ref.liquid.diffusivity)
        ax.plot(exact - KELVIN, y * 1e3, color=pp.REFERENCE, lw=1.2, ls=pp.DASH, zorder=3)
        for i in by_size:
            case = cases[i]
            name = next((n for n in time_dirs(case.path) if float(n) == t), None)
            if name is None:
                raise FileNotFoundError(f"{case.path}: time {t:g} s not written; the figure needs it")
            temp = read_internal_field(field_path(case.path / name, "T"), case.order.size)[case.order]
            # One value per cell, drawn over the height of the cell
            n = int(np.searchsorted(case.y_faces, top)) + 1
            colour, _ = style[i]
            ax.plot(np.repeat(temp[:n] - KELVIN, 2), np.repeat(case.y_faces[: n + 1], 2)[1:-1] * 1e3,
                    color=colour, lw=1.6, solid_joinstyle="miter", zorder=4)
            if case.widths[0] >= 0.5 * top:
                ax.annotate(f"{case.widths[0] * 1e3:g} mm: one cell", (temp[0] - KELVIN, 0.5 * top * 1e3),
                            xytext=(-6, 0), textcoords="offset points", ha="right", va="center",
                            fontsize=7.5, color=pp.INK_SECONDARY)
        ax.set_ylim(0.0, top * 1e3)
        ax.set_xlim(ref.bottom - KELVIN - 0.2, ref.initial - KELVIN + 0.2)
        ax.set_xlabel("Temperature [°C]")
        ax.set_ylabel("Height above the bottom [mm]")
        ax.set_title(f"{t:g} s after the contact: temperature of the cells", loc="left", fontsize=9,
                     color=pp.INK)

    series = [compare(c, tuple(float(n) for n in time_dirs(c.path) if float(n) > 0.0)) for c in cases]
    heat_ax, stiff_ax = axes[1]
    for i in by_size:
        rows = series[i].rows
        t = np.array([r.time for r in rows])
        colour, marker = style[i]
        marked = [k for k, r in enumerate(rows) if r.time in MARKED_TIMES]
        kw = {"color": colour, "lw": 1.6, "marker": marker, "ms": 4.0, "markevery": marked,
              "mec": pp.SURFACE, "mew": 0.8}
        heat_ax.plot(t, [r.heat / r.heat_exact for r in rows], **kw)
        stiff_ax.plot(t, [r.stiff_layer / r.stiff_layer_exact for r in rows], **kw)
    for ax in (heat_ax, stiff_ax):
        ax.axhline(1.0, color=pp.REFERENCE, lw=1.2, ls=pp.DASH, zorder=3)
        ax.set_xscale("log")
        ax.set_xlim(10.0, 600.0)
        ax.set_xticks([10, 30, 60, 120, 300, 600], ["10", "30", "60", "120", "300", "600"])
        ax.set_xlabel("Time since the contact [s]")
    heat_ax.set_ylim(0.0, 1.05)
    heat_ax.set_ylabel("Heat lost through the bottom / exact")
    heat_ax.set_title("Heat taken from the layer", loc="left", fontsize=9, color=pp.INK)
    stiff_ax.set_yscale("log")
    stiff_ax.set_ylim(0.9, 30.0)
    stiff_ax.set_yticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"])
    stiff_ax.set_ylabel("Stiff layer of the momentum equation / exact")
    stiff_ax.set_title("Stiff layer at the bottom seen by the momentum equation", loc="left", fontsize=9,
                       color=pp.INK)

    from matplotlib.lines import Line2D

    handles = [Line2D([], [], color=style[i][0], marker=style[i][1], lw=1.6, ms=4.5, mec=pp.SURFACE,
                      label=_label(cases[i])) for i in by_size]
    handles.append(Line2D([], [], color=pp.REFERENCE, lw=1.2, ls=pp.DASH, label="half-space (erfc), exact"))
    fig.legend(handles=handles, loc="upper left", ncol=len(handles), bbox_to_anchor=(0.01, 0.995),
               handlelength=2.4, columnspacing=1.4)
    revisions = sorted({c.revision for c in cases})
    runs = ", ".join(c.path.name for c in cases)
    bottom = cases[0].bottom - KELVIN
    fig.text(0.01, 0.01,
             f"Molasses layer at rest, {cases[0].initial - KELVIN:g} °C, on a bottom at {bottom:.2f} °C "
             f"({_footer_ground(cases[0])}). OpenFOAM v2312, interThermalFoam; runs {runs} prepared at "
             f"{', '.join(revisions)}; post/rest_layer.py. Lower half of the layer.",
             color=pp.INK_MUTED, fontsize=6.5, va="bottom", wrap=True)
    fig.tight_layout(rect=(0, 0.035, 1, 0.95))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, metadata={"Date": None} if out.suffix == ".svg" else None)
