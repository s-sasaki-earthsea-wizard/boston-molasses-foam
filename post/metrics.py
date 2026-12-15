"""Reference-run metrics of dam-break cases: front, volume, bounds, cooling.

Usage (from the project root; ``make metrics`` wraps this):

    uv run python -m post.metrics CASE_DIR [CASE_DIR ...] [--json FILE] [--plot FILE]
        [--arrival X ...] [--front-at T ...] [--huppert]
        [--profiles FILE --profile-times T ...] [--allow-missing] [--require-finished]
        [--front-depth {0.25,0.1}] [--no-ritter]

Each case needs the cell centres in ``0/C`` (``postProcess -func
writeCellCentres -time 0``), its mesh points and its solver log
``log.interThermalFoam.stepN``. Uniform and graded meshes are supported.

Every case must have written every time of ``--front-at`` and
``--profile-times``; otherwise nothing is computed or written and the exit
status is 1, unless ``--allow-missing`` (the depth panels then name the cases
without a profile). ``--require-finished`` also fails unless every solver log
ends with ``End`` and every case wrote the ``endTime`` of its
``controlDict``; the README figures use it. In the JSON output, undefined
values are null.

The front is the largest cell-centre x where the liquid depth
h(x) = sum(alpha dy) is at least ``FRONT_DEPTH`` = 0.25 m. Thinner liquid
ahead of it is left out on purpose: liquid fractions of a few per cent in the
bottom cells are dragged ahead of the front by the air, because a cell has
one velocity (see the README, "Reference runs").
A second front at ``FRONT_DEPTH_THIN`` = 0.1 m follows the radial current of
the tank wedge, which can thin below 0.25 m everywhere.

The spreading stage is compared with Huppert's (1982) similarity solution of a
viscous current of the initial area (``post.analytic.huppert``) or, for an
axisymmetric wedge, of the initial volume over the full circle
(``huppert_axisymmetric``), with its front taken at the same depth threshold
as the simulated front. x is the radius in a wedge.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import textwrap
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from post.analytic import huppert, huppert_axisymmetric, huppert_front, huppert_radius
from post.foamio import read_entry, read_text, time_dirs
from post.frames import CaseInfo, Frame, load_case, load_frame

FRONT_DEPTH = 0.25  # [m] front: last column with h >= FRONT_DEPTH
FRONT_DEPTH_THIN = 0.1  # [m] second front, for currents thinner than FRONT_DEPTH
SPEED_WINDOW = (3.0, 8.0)  # [s] front speed (x(t1) - x(t0)) / (t1 - t0), see _interpolate
ARRIVAL_X = (50.0, 100.0, 150.0)  # [m] arrival times of the front (default)
HUPPERT_FROM = 5.0  # [s] Huppert curves are drawn from this time on
OUTLET_ALPHA = 1e-3  # the outlet (last) column counts as wetted once it holds more liquid
CORE_ALPHA = 0.99  # cells counted as liquid for the cooling
OUTLET_MARGIN = 1.0  # [m] plotted fronts end this close to the outlet
FOOTER_WIDTH = 120  # [characters] footer lines of the figures
READ_THREADS = 16  # concurrent reads (network shares are latency-bound)
FILM_MARGIN = 20.0  # [m] film check: columns this far from the wall and the front
FILM_SLOPE_HALF = 10.0  # [m] film check: half window of the surface-slope fit
FILM_MIN_SPEED = 1e-4  # [m/s] film check: columns at rest are left out

_ALPHA = re.compile(r"Min\(alpha\.water\) = (\S+)\s+Max\(alpha\.water\) = (\S+)")
_T = re.compile(r"T min/max = (\S+), (\S+)")
_CLOCK = re.compile(r"ExecutionTime = (\S+) s\s+ClockTime = (\S+) s")


@dataclass
class LogStats:
    """Summary of a solver log (bounds over every time step)."""

    path: str
    finished: bool
    time_steps: int
    execution_s: float | None
    clock_s: float | None
    alpha_min: float | None
    alpha_max: float | None
    t_min: float | None
    t_max: float | None


@dataclass
class FilmCheck:
    """Body of the current against a viscous film of the same depth and flux.

    A lubrication flow has the half-parabolic profile
    u(y) = 3/2 ubar (2 y/h - y^2/h^2), so h and the mean velocity ubar fix the
    wall shear rate 3 ubar / h, the wall stress 3 mu0 ubar / h and the surface
    velocity 3/2 ubar; its flux is -g h^3 (dh/dx) / (3 nu). Each ratio (1 for
    such a film) is the median over the body columns: h >= FRONT_DEPTH, at
    least FILM_MARGIN from the wall and the front, and |ubar| > FILM_MIN_SPEED.
    NaN where there are no such columns.

    Shear rate and stress differ where the first cell holds air: its
    alpha-weighted viscosity is lower than mu0, so a weak bottom layer shows as
    a shear rate above 1 and a stress below 1 (an apparent slip). Both are
    first-cell estimates at the cell centre (dy1/2 from the wall).

    Attributes:
        columns: Number of body columns.
        depth: Median depth h [m].
        cells: Median number of cells over the depth.
        reynolds: Median ubar h / nu.
        wall_shear_rate: First-cell shear rate u1 / (dy1/2) against 3 ubar / h.
        wall_stress: First-cell stress mu u1 / (dy1/2), with the mixture
            viscosity mu of the solver (``MixtureViscosity``), against
            3 mu0 ubar / h.
        surface_velocity: Velocity of the top liquid cell (alpha >= 0.5)
            against 3/2 ubar; columns without such a cell (diffuse liquid)
            are left out.
        flux: Flux sum(alpha u dy) against -g h^3 (dh/dx) / (3 nu), with dh/dx
            fitted over +-FILM_SLOPE_HALF; negative where the flux runs up
            the fitted slope.
        bed_alpha: Median alpha of the first cell; 1 where the liquid wets the
            bottom.
        bed_air: Median air thickness sum((1 - alpha) dy) [m] below the top
            liquid cell, i.e. air trapped under or inside the current;
            columns without a liquid cell are left out.
    """

    columns: int
    depth: float
    cells: float
    reynolds: float
    wall_shear_rate: float
    wall_stress: float
    surface_velocity: float
    flux: float
    bed_alpha: float
    bed_air: float


    @classmethod
    def empty(cls) -> FilmCheck:
        """No body columns: every median NaN."""
        nan = float("nan")
        return cls(0, nan, nan, nan, nan, nan, nan, nan, nan, nan)


@dataclass(frozen=True)
class MixtureViscosity:
    """Cell viscosity of the solver, as in updateViscosity.H.

    mu = alpha mu_liquid(T) + (1 - alpha) mu_air with the Andrade
    mu_liquid(T) = mu0 exp(B (1/T - 1/T0)) when it is temperature dependent;
    without the T clipping and the muMax cap of the solver, which the
    reference runs do not reach. alpha is clipped to [0, 1] by load_frame.
    """

    mu0: float
    b: float
    t0: float
    mu_air: float
    temperature_dependent: bool

    @classmethod
    def of_case(cls, info: CaseInfo, transport_properties: str) -> MixtureViscosity:
        tp = transport_properties
        return cls(
            mu0=info.mu0_liquid,
            b=float(read_entry(tp, "B", block="liquidViscosity")),
            t0=float(read_entry(tp, "T0", block="liquidViscosity")),
            mu_air=float(read_entry(tp, "rho", block="air")) * float(read_entry(tp, "nu", block="air")),
            temperature_dependent=info.temperature_dependent,
        )

    def __call__(self, alpha: np.ndarray, temperature: np.ndarray | None) -> np.ndarray:
        """Viscosity [Pa s] of cells with liquid fraction ``alpha`` at ``temperature`` [K]."""
        if self.temperature_dependent:
            mu_liquid = self.mu0 * np.exp(self.b * (1.0 / temperature - 1.0 / self.t0))
        else:
            mu_liquid = np.full(np.shape(alpha), self.mu0)
        return alpha * mu_liquid + (1.0 - alpha) * self.mu_air


@dataclass
class CaseMetrics:
    """Metrics of one case; NaN or None where not defined.

    Huppert's values (``huppert_*``) are NaN for the water steps (1-3). The
    ``*_thin`` fronts are taken at ``FRONT_DEPTH_THIN``, the others at
    ``FRONT_DEPTH``. Volumes are in ``volume_unit``: m² per metre of width of
    a slice, m³ over the full circle of a wedge, whose x is the radius.

    ``outlet_wetting_time`` is the first written time at which the outlet
    (last) column holds alpha > ``OUTLET_ALPHA``. It is not the start of the
    outflow through the boundary: liquid can leave below the threshold, or
    sit in the column before it crosses the boundary. ``volume_dev`` is the
    largest |V - V0| over the written times before it (all of them if the
    outlet column stays dry; None if it is wetted from the first one).
    """

    case: str
    step: int | None
    variant: str | None
    geometry: str | None
    axisymmetric: bool
    volume_unit: str
    rho: float
    mu0: float
    mesh: str
    cells: tuple[int, int]
    dy_wall: float
    times: tuple[float, float]
    reynolds: float
    log: LogStats | None
    front_time: list[float] = field(repr=False)
    front_x: list[float] = field(repr=False)
    front_x_thin: list[float] = field(repr=False)
    front_speed: float
    arrival: dict[str, float | None]
    front_at: dict[str, float]
    huppert_at: dict[str, float]
    front_at_thin: dict[str, float]
    huppert_at_thin: dict[str, float]
    growth_exponent: float
    huppert_exponent: float
    wall_depth_end: float
    huppert_wall_depth_end: float
    film: dict[str, FilmCheck]
    profiles: dict[str, list[float]] = field(repr=False)
    profile_x: list[float] = field(repr=False)
    outlet_wetting_time: float | None
    volume0: float
    volume_dev: float | None
    volume_end: float
    cooling: float | None
    mu_change: float | None
    wall_shear: float


def read_log(case: Path) -> LogStats | None:
    """Parse the newest ``log.interThermalFoam.step*`` of a case."""
    logs = sorted(case.glob("log.interThermalFoam.step*"), key=lambda p: p.stat().st_mtime)
    if not logs:
        return None
    a_min = a_max = t_min = t_max = clock = None
    steps, finished = 0, False
    for line in logs[-1].read_text().splitlines():
        if line.startswith("Time = "):
            steps += 1
        elif m := _ALPHA.search(line):
            lo, hi = float(m[1]), float(m[2])
            a_min = lo if a_min is None else min(a_min, lo)
            a_max = hi if a_max is None else max(a_max, hi)
        elif m := _T.search(line):
            lo, hi = float(m[1]), float(m[2])
            t_min = lo if t_min is None else min(t_min, lo)
            t_max = hi if t_max is None else max(t_max, hi)
        elif m := _CLOCK.search(line):
            clock = (float(m[1]), float(m[2]))
        elif line.strip() == "End":
            finished = True
    return LogStats(
        path=str(logs[-1]),
        finished=finished,
        time_steps=steps,
        execution_s=clock[0] if clock else None,
        clock_s=clock[1] if clock else None,
        alpha_min=a_min,
        alpha_max=a_max,
        t_min=t_min,
        t_max=t_max,
    )


def viscous_front(info: CaseInfo, t: np.ndarray | float, volume: float, depth: float) -> np.ndarray:
    """Huppert's front at a depth threshold [m], planar or axisymmetric as the grid.

    Args:
        info: Case information (geometry, g and the liquid).
        t: Time [s].
        volume: Initial volume, as integrated by the grid (area of a slice).
        depth: Depth threshold [m].
    """
    nu = info.mu0_liquid / info.rho_liquid
    if info.grid.axisymmetric:
        return huppert_radius(t, volume, info.g, nu, depth)
    return info.x_wall + huppert_front(t, volume, info.g, nu, depth)


def viscous_depth(info: CaseInfo, x: np.ndarray, t: float, volume: float) -> np.ndarray:
    """Huppert's depth profile [m], planar or axisymmetric as the grid."""
    nu = info.mu0_liquid / info.rho_liquid
    if info.grid.axisymmetric:
        return huppert_axisymmetric(x, t, volume, info.g, nu).depth
    return huppert(x, t, volume, info.g, nu, info.x_wall).depth


def front_position(frame: Frame, x: np.ndarray, depth: float = FRONT_DEPTH) -> float:
    """Front x [m]: last cell centre with h >= ``depth`` (NaN if none)."""
    wet = frame.depth() >= depth
    return float(x[wet].max()) if wet.any() else float("nan")


def _index(times: np.ndarray, t: float) -> int | None:
    hit = np.flatnonzero(np.isclose(times, t))
    return int(hit[0]) if hit.size else None


def _at(times: np.ndarray, values: np.ndarray, t: float) -> float:
    i = _index(times, t)
    return float(values[i]) if i is not None else float("nan")


def _interpolate(times: np.ndarray, values: np.ndarray, t: float) -> float:
    """``values`` at time ``t``, linear between the written times.

    NaN if ``t`` lies outside the written times or a neighbouring value is
    NaN, so that a speed is never extrapolated.
    """
    lo, hi = times[0], times[-1]
    if (t < lo and not np.isclose(t, lo)) or (t > hi and not np.isclose(t, hi)):
        return float("nan")
    return float(np.interp(t, times, values))


def _median(values: np.ndarray) -> float:
    """Median of the finite values; NaN if there are none."""
    finite = values[np.isfinite(values)]
    return float(np.median(finite)) if finite.size else float("nan")


def film_check(frame: Frame, info: CaseInfo, viscosity: MixtureViscosity) -> FilmCheck:
    """Compare the body of the current with a viscous film (see FilmCheck).

    Args:
        frame: Fields of one time step (with the temperature if the
            viscosity depends on it).
        info: Case information.
        viscosity: Mixture viscosity of the case, for the wall stress.
    """
    grid = info.grid
    nu = info.mu0_liquid / info.rho_liquid
    h = frame.depth()
    q = grid.column_sum(frame.alpha * frame.ux)
    wet = np.flatnonzero(h >= FRONT_DEPTH)
    if wet.size == 0:
        return FilmCheck.empty()
    x_front = grid.x[wet.max()]
    with np.errstate(invalid="ignore", divide="ignore"):
        moving = np.abs(np.where(h > 0, q / h, 0.0)) > FILM_MIN_SPEED
    body = ((grid.x >= info.x_wall + FILM_MARGIN) & (grid.x <= x_front - FILM_MARGIN)
            & (h >= FRONT_DEPTH) & moving)
    cols = np.flatnonzero(body)
    if cols.size == 0:
        return FilmCheck.empty()
    hb = h[cols]
    ubar = q[cols] / hb
    liquid = frame.alpha[:, cols] >= 0.5
    # Diffuse columns without a liquid cell have no surface: argmax would
    # give the top of the domain
    has_liquid = liquid.any(axis=0)
    top = grid.ny - 1 - np.argmax(liquid[::-1], axis=0)
    u_surface = np.where(has_liquid, frame.ux[top, cols], np.nan)
    below_top = np.arange(grid.ny)[:, None] < top[None, :]
    air = np.where(has_liquid,
                   ((1.0 - frame.alpha[:, cols]) * below_top * grid.dy_cells[:, None]).sum(axis=0), np.nan)
    slope = np.array([np.polyfit(grid.x[w], h[w], 1)[0] for w in
                      (np.abs(grid.x - grid.x[i]) <= FILM_SLOPE_HALF for i in cols)])
    rate = frame.ux[0, cols] / (grid.dy_cells[0] / 2.0)
    film_rate = 3.0 * ubar / hb
    temperature = frame.temperature[0, cols] if frame.temperature is not None else None
    mu_first = viscosity(frame.alpha[0, cols], temperature)
    with np.errstate(invalid="ignore", divide="ignore"):
        return FilmCheck(
            columns=int(cols.size),
            depth=float(np.median(hb)),
            cells=float(np.median(np.searchsorted(grid.y_faces, hb))),
            reynolds=float(np.median(np.abs(ubar) * hb / nu)),
            wall_shear_rate=float(np.median(rate / film_rate)),
            wall_stress=float(np.median(mu_first * rate / (info.mu0_liquid * film_rate))),
            surface_velocity=_median(u_surface / (1.5 * ubar)),
            flux=float(np.median(q[cols] / (-info.g * hb**3 * slope / (3.0 * nu)))),
            bed_alpha=float(np.median(frame.alpha[0, cols])),
            bed_air=_median(air),
        )


def growth_exponent(times: np.ndarray, front: np.ndarray, x_wall: float, x_end: float) -> float:
    """Slope of ln(x_f - x_wall) against ln t over the second half of the run.

    NaN if the front comes within ``OUTLET_MARGIN`` of the outlet by the end,
    since the outflow then sets the front. Huppert's nose x_N grows with 1/5;
    his front at a depth threshold grows more slowly as the current thins.
    """
    if not np.isfinite(front).all() or (front >= x_end - OUTLET_MARGIN).any():
        return float("nan")
    late = times >= times[-1] / 2.0
    if late.sum() < 2 or times[late][0] <= 0:
        return float("nan")
    return float(np.polyfit(np.log(times[late]), np.log(front[late] - x_wall), 1)[0])


def evaluate(
    path: Path,
    arrival_x: tuple[float, ...] = ARRIVAL_X,
    front_at: tuple[float, ...] = (),
    profile_times: tuple[float, ...] = (),
    info: CaseInfo | None = None,
) -> CaseMetrics:
    """Compute the metrics of one case from its written time steps.

    Args:
        path: Case directory.
        arrival_x: Positions [m] whose front arrival times are reported.
        front_at: Times [s] at which the front and Huppert's front (at the same
            depth threshold) are reported.
        profile_times: Times [s] whose depth profiles are kept.
        info: The case's ``load_case(path)``, if already read.
    """
    if info is None:
        info = load_case(path)
    grid = info.grid
    tp = read_text(path / "constant" / "transportProperties")
    try:
        variant = read_entry(tp, "viscosityVariant")
    except KeyError:
        variant = None
    viscosity = MixtureViscosity.of_case(info, tp)

    names = list(info.times)
    need_t = info.solve_energy or info.temperature_dependent
    with ThreadPoolExecutor(max_workers=READ_THREADS) as pool:
        frames = list(pool.map(lambda n: load_frame(info, n, temperature=need_t), names))
    times = np.array([f.time for f in frames])

    front = np.array([front_position(f, grid.x) for f in frames])
    front_thin = np.array([front_position(f, grid.x, FRONT_DEPTH_THIN) for f in frames])
    # Unclipped alpha: the volume the solver holds, bounding errors included
    volume = np.array([grid.integrate(f.alpha_raw) for f in frames])
    outlet = np.array([f.alpha[:, -1].max() > OUTLET_ALPHA for f in frames])
    outlet_wetting_time = float(times[outlet][0]) if outlet.any() else None
    before = (times < outlet_wetting_time if outlet_wetting_time is not None
              else np.ones_like(times, dtype=bool))

    arrival = {}
    for x_a in arrival_x:
        reached = front >= x_a
        arrival[f"{x_a:g}"] = float(times[reached][0]) if reached.any() else None

    def wall_shear(f: Frame) -> float:
        """Largest first-cell wall shear stress where h >= FRONT_DEPTH."""
        temperature = f.temperature[0] if f.temperature is not None else None
        tau = viscosity(f.alpha[0], temperature) * np.abs(f.ux[0]) / (dy_wall / 2.0)
        wet = f.depth() >= FRONT_DEPTH
        return float(tau[wet].max()) if wet.any() else 0.0

    dy_wall = float(grid.dy_cells[0])
    t0, t1 = SPEED_WINDOW
    speed = (_interpolate(times, front, t1) - _interpolate(times, front, t0)) / (t1 - t0)

    cooling = mu_change = None
    if info.solve_energy:
        drops = [info.t_liquid - float(f.temperature[f.alpha > CORE_ALPHA].min())
                 for f in frames if (f.alpha > CORE_ALPHA).any()]
        cooling = max(drops) if drops else 0.0
        if info.temperature_dependent:
            t_i = info.t_liquid
            mu_change = float(np.exp(viscosity.b * (1.0 / (t_i - cooling) - 1.0 / t_i)) - 1.0)

    nu0 = info.mu0_liquid / info.rho_liquid
    volume0 = float(volume[0])
    x_end = grid.extent[1]
    wall_depth = frames[-1].depth()[0]
    t_last = float(times[-1])
    # Huppert's current is the reference of the viscous liquids (Steps 4-5)
    # only, as in the plots
    viscous = info.step is not None and info.step >= 4
    nan = float("nan")
    huppert_wall = (float(viscous_depth(info, np.array([info.x_wall]), t_last, volume0)[0])
                    if viscous and t_last > 0 else nan)

    def huppert_fronts(depth: float) -> dict[str, float]:
        return {f"{t:g}": float(viscous_front(info, t, volume0, depth)) if viscous else nan for t in front_at}

    # The analytic front has no outlet
    huppert_exponent = (growth_exponent(times, viscous_front(info, times, volume0, FRONT_DEPTH),
                                        info.x_wall, float("inf")) if viscous else nan)
    profiles = {f"{t:g}": frames[i].depth().tolist()
                for t in profile_times if (i := _index(times, t)) is not None}
    return CaseMetrics(
        case=str(path),
        step=info.step,
        variant=variant,
        geometry=info.geometry,
        axisymmetric=grid.axisymmetric,
        volume_unit=grid.volume_unit,
        rho=info.rho_liquid,
        mu0=info.mu0_liquid,
        mesh=grid.spacing_label(),
        cells=(grid.nx, grid.ny),
        dy_wall=dy_wall,
        times=(float(times[0]), float(times[-1])),
        reynolds=float(np.sqrt(info.g * info.h0) * info.h0 / nu0),
        log=read_log(path),
        front_time=times.tolist(),
        front_x=front.tolist(),
        front_x_thin=front_thin.tolist(),
        front_speed=speed,
        arrival=arrival,
        front_at={f"{t:g}": _at(times, front, t) for t in front_at},
        huppert_at=huppert_fronts(FRONT_DEPTH),
        front_at_thin={f"{t:g}": _at(times, front_thin, t) for t in front_at},
        huppert_at_thin=huppert_fronts(FRONT_DEPTH_THIN),
        growth_exponent=growth_exponent(times, front, info.x_wall, x_end),
        huppert_exponent=huppert_exponent,
        wall_depth_end=float(wall_depth),
        huppert_wall_depth_end=huppert_wall,
        film={f"{t:g}": film_check(frames[i], info, viscosity)
              for t in front_at if (i := _index(times, t)) is not None},
        profiles=profiles,
        profile_x=grid.x.tolist(),
        outlet_wetting_time=outlet_wetting_time,
        volume0=volume0,
        volume_dev=float(np.abs(volume[before] - volume[0]).max()) if before.any() else None,
        volume_end=float(volume[-1]),
        cooling=cooling,
        mu_change=mu_change,
        wall_shear=max(wall_shear(f) for f in frames),
    )


def case_label(m: CaseMetrics, with_mesh: bool) -> str:
    """Short label, e.g. "Step 4 central (55 Pa s)" or "Tank wedge central (55 Pa s)"."""
    if m.geometry is not None:
        label = f"Tank {m.geometry} {m.variant or ''} ({m.mu0:g} Pa s)".replace("  ", " ")
    elif m.step is None:
        label = Path(m.case).name
    elif m.step >= 4:
        label = f"Step {m.step} {m.variant or ''} ({m.mu0:g} Pa s)".replace("  ", " ")
    else:
        label = f"Step {m.step} (water)"
    return f"{label}, {m.mesh}" if with_mesh else label


def _film(c: FilmCheck | None) -> str:
    if c is None or c.columns == 0:
        return "–"
    return (f"{c.reynolds:.2g}; {c.flux:.2f}; {c.wall_shear_rate:.2f}; {c.wall_stress:.2f}; "
            f"{c.surface_velocity:.2f}")


def _bed(c: FilmCheck | None) -> str:
    if c is None or c.columns == 0:
        return "–"
    return f"{c.bed_alpha:.2f}, {100.0 * c.bed_air:.1f}"


def _alpha_bounds(log: LogStats) -> str:
    """Alpha bounds of a log, the upper one against 1: "[-3.9e-05, 1 + 4.3e-05]"."""
    over = log.alpha_max - 1.0
    return f"[{_fmt(log.alpha_min, '.1e')}, 1 {'-' if over < 0 else '+'} {abs(over):.1e}]"


def _fmt(value: float | None, spec: str) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "–"
    return format(value, spec)


def table(results: list[CaseMetrics]) -> str:
    """Markdown table, one column per case.

    The spreading-stage rows (front against Huppert, growth exponent, depth at
    the wall) appear when the front was asked for at given times.
    """
    with_mesh = len({m.mesh for m in results}) > 1
    unit = ", ".join(dict.fromkeys(m.volume_unit for m in results))
    rows: list[tuple[str, list[str]]] = [
        ("mesh (cells)", [f"{m.mesh} ({m.cells[0]} × {m.cells[1]})" for m in results]),
        ("written times [s]", [f"{m.times[0]:g}–{m.times[1]:g}" for m in results]),
        ("Re = √(gH) H / ν₀", [_fmt(m.reynolds, ".2g") for m in results]),
        ("finished / time steps", [f"{'yes' if m.log and m.log.finished else 'no'} / "
                                   f"{m.log.time_steps if m.log else '–'}" for m in results]),
        ("execution / clock time [s]", [f"{_fmt(m.log.execution_s, 'g')} / {_fmt(m.log.clock_s, 'g')}"
                                        if m.log else "–" for m in results]),
        ("alpha bounds (log)", [_alpha_bounds(m.log) if m.log and m.log.alpha_max is not None else "–"
                                for m in results]),
        ("T bounds (log) [K]", [f"[{_fmt(m.log.t_min, '.2f')}, {_fmt(m.log.t_max, '.2f')}]"
                                if m.log and m.log.t_min is not None else "–" for m in results]),
        (f"front speed {SPEED_WINDOW[0]:g}–{SPEED_WINDOW[1]:g} s [m/s]",
         [_fmt(m.front_speed, ".1f") for m in results]),
    ]
    for key in results[0].arrival:
        rows.append((f"front at x = {key} m [s]", [_fmt(m.arrival.get(key), "g") for m in results]))
    for depth, at, huppert_at in ((FRONT_DEPTH, "front_at", "huppert_at"),
                                  (FRONT_DEPTH_THIN, "front_at_thin", "huppert_at_thin")):
        for key in results[0].front_at:
            rows.append((f"front at t = {key} s, Huppert, both at h = {depth:g} m [m]",
                         [f"{_fmt(getattr(m, at).get(key), '.1f')}, {_fmt(getattr(m, huppert_at).get(key), '.1f')}"
                          for m in results]))
    if results[0].front_at:
        # Exponent of Huppert's nose in each geometry: x_N ~ t^(1/5), r_N ~ t^(1/8)
        noses = ", ".join(dict.fromkeys("wedge r_N: 0.125" if m.axisymmetric else "x_N: 0.2" for m in results))
        rows += [
            (f"growth exponent d ln x / d ln t, 2nd half; Huppert at h = {FRONT_DEPTH:g} m ({noses})",
             [f"{_fmt(m.growth_exponent, '.3f')}; {_fmt(m.huppert_exponent, '.3f')}" for m in results]),
            ("depth at the wall (wedge: on the axis) at the end, Huppert [m]",
             [f"{_fmt(m.wall_depth_end, '.2f')}, {_fmt(m.huppert_wall_depth_end, '.2f')}" for m in results]),
        ]
        for key in results[0].front_at:
            rows.append((f"film at t = {key} s: Re; q/q_lub; γ̇₁/(3ū/h); τ₁/(3μ₀ū/h); u_s/(3ū/2) "
                         "(ratios 1 for a viscous film)",
                         [_film(m.film.get(key)) for m in results]))
        for key in results[0].front_at:
            rows.append((f"bed at t = {key} s: first-cell α, air below the surface [cm] (1, 0 when wetted)",
                         [_bed(m.film.get(key)) for m in results]))
    rows += [
        (f"outlet column first holds alpha > {OUTLET_ALPHA:g} (written times) [s]",
         [_fmt(m.outlet_wetting_time, "g") for m in results]),
        (f"largest deviation of V from V₀ before that [{unit}]", [_fmt(m.volume_dev, ".1e") for m in results]),
        (f"V₀, V(end) [{unit}]", [f"{m.volume0:.3f}, {m.volume_end:.1f}" for m in results]),
        ("max cooling, alpha > 0.99 [K]", [_fmt(m.cooling, ".1e") for m in results]),
        ("μ change for that cooling [%]",
         [_fmt(None if m.mu_change is None else m.mu_change * 100, ".2f") for m in results]),
        ("max wall shear, first cell [Pa]", [_fmt(m.wall_shear, ".2g") for m in results]),
    ]
    head = "| | " + " | ".join(case_label(m, with_mesh) for m in results) + " |"
    sep = "|---|" + "---|" * len(results)
    return "\n".join([head, sep] + [f"| {name} | " + " | ".join(vals) + " |" for name, vals in rows])


# Ordinal one-hue ramp for the molasses viscosities (validated light->dark)
_RAMP = {1: ["#2370cd"], 2: ["#6aabf1", "#0e3d7e"], 3: ["#6aabf1", "#2370cd", "#0e3d7e"]}
_WATER_STYLE = {"lw": 1.4, "ls": (0, (1.5, 2))}
# One dash pattern per mesh after the first case's (cycled past three; the
# legend names the mesh)
_MESH_DASHES = [(0, (4, 2)), (0, (7, 2, 1.5, 2)), (0, (10, 3))]
_HUPPERT_LS = (0, (1, 1.5))


def ramp_colours(n: int) -> list[str]:
    """Colours of ``n`` ordered viscosities, light (thinnest) to dark."""
    import matplotlib as mpl

    return _RAMP.get(n) or [
        mpl.colors.to_hex(c) for c in mpl.colors.LinearSegmentedColormap.from_list(
            "ramp", ["#6aabf1", "#0e3d7e"])(np.linspace(0, 1, n))
    ]


def _styles(results: list[CaseMetrics]) -> list[dict]:
    """Line style per case.

    The colour tells the liquid: the viscous liquids on the ramp, water muted
    (and thinner). The pattern tells the mesh and the geometry of the tank: the
    first case's are solid (water dotted), each other one dashed in its own
    pattern.
    """
    from post import plot as pp

    mu_levels = sorted({m.mu0 for m in results if m.step is not None and m.step >= 4})
    colours = ramp_colours(len(mu_levels))
    meshes = list(dict.fromkeys((m.mesh, m.geometry) for m in results))
    styles = []
    for m in results:
        style: dict = {"lw": 2.0}
        if m.mu0 in mu_levels and m.step is not None and m.step >= 4:
            style["color"] = colours[mu_levels.index(m.mu0)]
        else:
            style.update(color=pp.INK_MUTED, **_WATER_STYLE)
        if k := meshes.index((m.mesh, m.geometry)):
            style.update(ls=_MESH_DASHES[(k - 1) % len(_MESH_DASHES)], lw=min(style["lw"], 1.6))
        styles.append(style)
    return styles


def _figure(salt: str, size: tuple[float, float], rows: int = 1):
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.figure import Figure

    from post import plot as pp

    mpl.rcParams.update(pp._RC)
    mpl.rcParams["svg.hashsalt"] = salt
    fig = Figure(figsize=size, facecolor=pp.SURFACE)
    axes = fig.subplots(rows, 1, sharex=True, squeeze=False)[:, 0]
    return fig, axes


def _save(fig, results: list[CaseMetrics], out: Path) -> None:
    from post import plot as pp

    runs = ", ".join(Path(m.case).name for m in results)
    # Wrapped when the runs do not fit on one line of the 8 in wide figures;
    # each extra line raises the axes by about one line of text (9 pt)
    lines = textwrap.wrap(f"OpenFOAM v2312, interThermalFoam; runs: {runs}", FOOTER_WIDTH,
                          break_on_hyphens=False)
    fig.text(0.01, 0.01, "\n".join(lines), color=pp.INK_MUTED, fontsize=6.5, va="bottom")
    bottom = 0.03 + (len(lines) - 1) * 9.0 / (72.0 * fig.get_figheight())
    fig.tight_layout(rect=(0, bottom, 1, 1))
    out.parent.mkdir(parents=True, exist_ok=True)
    metadata = {"Date": None} if out.suffix == ".svg" else None
    fig.savefig(out, dpi=150, metadata=metadata)


def _huppert_handle(lw: float, what: str = "viscous current"):
    from matplotlib.lines import Line2D

    from post import plot as pp

    return Line2D([], [], color=pp.INK_SECONDARY, lw=lw, ls=_HUPPERT_LS,
                  label=f"Huppert (1982) {what}, same colour (dotted)")


def check_columns(infos: list[CaseInfo]) -> str | None:
    """Why the cases cannot share one Ritter front in a plot (None if they can).

    Ritter's front depends on the end x_dam and the height H of the initial
    column and on g. It is planar, so wedges are left out.
    """
    planar = [inf for inf in infos if not inf.grid.axisymmetric]
    first = planar[0] if planar else None
    for inf in planar[1:]:
        if not np.allclose([inf.x_dam, inf.h0, inf.g], [first.x_dam, first.h0, first.g]):
            return (f"{inf.path} starts from another column than {first.path} "
                    f"(x_dam = {inf.x_dam:g} against {first.x_dam:g} m, H = {inf.h0:g} against {first.h0:g} m, "
                    f"g = {inf.g:g} against {first.g:g} m/s²); the front plot has one Ritter front")
    return None


def plot_fronts(
    results: list[CaseMetrics],
    infos: list[CaseInfo],
    out: Path,
    with_huppert: bool = False,
    with_ritter: bool = True,
    depth: float = FRONT_DEPTH,
) -> None:
    """Front position over time against Ritter's front, saved as SVG or PNG.

    Ritter's front is that of the planar cases; it is left out if there are
    none. Each front stops at the outlet of its own domain; every outlet is drawn.

    Args:
        results: Metrics of the cases.
        infos: Case information, in the same order.
        out: Output file (.svg or .png).
        with_huppert: Also draw Huppert's viscous front of each viscous case,
            taken at the same depth threshold,
            from ``HUPPERT_FROM`` on (none for runs that end by then).
        with_ritter: Draw Ritter's front.
        depth: Depth threshold of the fronts, ``FRONT_DEPTH`` or
            ``FRONT_DEPTH_THIN``.

    Raises:
        ValueError: If ``depth`` is neither threshold (the metrics hold the
            fronts at those two only), or if the planar cases start from
            different columns (``check_columns``) and Ritter's front is drawn.
    """
    from post import plot as pp

    if depth not in (FRONT_DEPTH, FRONT_DEPTH_THIN):
        raise ValueError(f"the fronts are known at depth {FRONT_DEPTH:g} or {FRONT_DEPTH_THIN:g} m "
                         f"(got {depth:g} m)")
    if with_ritter and (problem := check_columns(infos)):
        raise ValueError(problem)

    with_mesh = len({m.mesh for m in results}) > 1
    styles = _styles(results)
    fig, (ax,) = _figure("boston-molasses-fronts", (8.0, 4.4))
    t_end = max(m.times[1] for m in results)
    t_ref = np.linspace(0.0, t_end, 201)
    # Denser early on, where Huppert's front rises fastest
    t_h = np.geomspace(HUPPERT_FROM, t_end, 201) if t_end > HUPPERT_FROM else np.empty(0)
    outlets = sorted({inf.grid.extent[1] for inf in infos})
    planar = [inf for inf in infos if not inf.grid.axisymmetric]
    if with_ritter and planar:
        ax.plot(t_ref, planar[0].x_dam + planar[0].front_speed * t_ref, color=pp.REFERENCE, lw=1.0, ls=pp.DASH,
                label=f"Ritter front {planar[0].x_dam:g} m + 2√(gH) t (frictionless)")
    drawn: set[tuple] = set()
    for m, inf, style in zip(results, infos, styles):
        # As in the metrics: the front at every written time, t = 0 included,
        # is a cell centre (Ritter's front starts at the dam face x_dam)
        t = np.array(m.front_time)
        x = np.array(m.front_x_thin if depth == FRONT_DEPTH_THIN else m.front_x)
        # Stop at the outlet: the last columns drain over the open boundary,
        # so the front definition no longer tracks a front there
        hit = np.nonzero(x >= inf.grid.extent[1] - OUTLET_MARGIN)[0]
        stop = hit[0] + 1 if hit.size else x.size
        ax.plot(t[:stop], x[:stop], label=case_label(m, with_mesh), **style)
        # One curve per viscous current: liquid, geometry and volume
        current = (m.mu0, m.axisymmetric, round(m.volume0, 1))
        if with_huppert and t_h.size and m.step is not None and m.step >= 4 and current not in drawn:
            drawn.add(current)
            ax.plot(t_h, viscous_front(inf, t_h, m.volume0, depth),
                    color=style["color"], lw=1.2, ls=_HUPPERT_LS)
    for x_end in outlets:
        ax.axhline(x_end, color=pp.AXIS, lw=0.8)
        # Above the line: no front of this domain gets there
        ax.annotate(f"outlet (x = {x_end:g} m); lines stop at the first front within {OUTLET_MARGIN:g} m",
                    (t_end * 0.99, x_end), xytext=(0, 2),
                    textcoords="offset points", ha="right", va="bottom", color=pp.INK_SECONDARY, fontsize=8)
    ax.set(xlim=(0, t_end), ylim=(0, outlets[-1] * 1.05), xlabel="time [s]",
           ylabel=f"front position, depth ≥ {depth:g} m [m]")
    ax.grid(True, color=pp.GRIDLINE, lw=0.6)
    handles, _ = ax.get_legend_handles_labels()
    if drawn:
        handles.append(_huppert_handle(1.2, f"viscous current, depth ≥ {depth:g} m"))
    if any(m.axisymmetric for m in results):
        # Above the axes: the radial fronts stay low, where the legend sat
        ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.02), fontsize=7.5,
                  ncols=2, frameon=False)
    else:
        ax.legend(handles=handles, loc="lower right", fontsize=7.5)
    _save(fig, results, out)


def plot_profiles(
    results: list[CaseMetrics],
    infos: list[CaseInfo],
    out: Path,
    with_huppert: bool = False,
    times: tuple[float, ...] | None = None,
) -> None:
    """Depth profiles h(x) at the kept times, one panel per time.

    The depth axis is shared by the panels and covers the drawn Huppert
    profiles too; the x axis spans the longest domain. A case without a
    profile at a panel's time is named in that panel.

    Args:
        results: Metrics of the cases.
        infos: Case information, in the same order.
        out: Output file (.svg or .png).
        with_huppert: Also draw Huppert's profile of each viscous case.
        times: Times [s] of the panels; those no case kept are left out.
            Default: every kept time.

    Raises:
        ValueError: If no case kept a profile at any of the times.
    """
    from post import plot as pp

    kept = {k for m in results for k in m.profiles}
    if times is None:
        keys = sorted(kept, key=float)
    else:
        keys = [k for k in dict.fromkeys(f"{t:g}" for t in times) if k in kept]
    if not keys:
        raise ValueError("no depth profiles kept: give --profile-times that were written")
    with_mesh = len({m.mesh for m in results}) > 1
    styles = _styles(results)
    fig, axes = _figure("boston-molasses-profiles", (8.0, 1.0 + 1.6 * len(keys)), rows=len(keys))
    x_wall = min(inf.x_wall for inf in infos)
    x_end = max(inf.grid.extent[1] for inf in infos)
    h_max = max(max(m.profiles[k]) for m in results for k in keys if k in m.profiles)
    any_huppert = False
    for ax, key in zip(axes, keys):
        t = float(key)
        drawn: set[tuple] = set()
        absent = []
        for m, inf, style in zip(results, infos, styles):
            if key not in m.profiles:
                absent.append(case_label(m, with_mesh))
                continue
            ax.plot(m.profile_x, m.profiles[key], label=case_label(m, with_mesh), **style)
            current = (m.mu0, m.axisymmetric, round(m.volume0, 1))
            if with_huppert and t > 0 and m.step is not None and m.step >= 4 and current not in drawn:
                drawn.add(current)
                x = np.linspace(inf.x_wall, x_end, 2001)
                depth = viscous_depth(inf, x, t, m.volume0)
                ax.plot(x, depth, color=style["color"], lw=1.2, ls=_HUPPERT_LS)
                h_max = max(h_max, float(np.nanmax(depth)))
                any_huppert = True
        ax.text(0.99, 0.92, f"t = {key} s", transform=ax.transAxes, ha="right", va="top",
                color=pp.INK_SECONDARY, fontsize=8)
        if absent:
            ax.text(0.99, 0.78, "no output: " + ", ".join(absent), transform=ax.transAxes,
                    ha="right", va="top", color=pp.INK_SECONDARY, fontsize=7.5)
        ax.grid(True, color=pp.GRIDLINE, lw=0.6)
    for ax in axes:
        ax.set(xlim=(x_wall, x_end), ylim=(0, 1.1 * h_max), ylabel="depth h [m]")
    axes[-1].set_xlabel("x [m] (wedge: radius)" if any(m.axisymmetric for m in results) else "x [m]")
    handles = list(axes[0].get_legend_handles_labels()[0])
    labels = {h.get_label() for h in handles}
    for ax in axes[1:]:  # cases missing from the first panel
        handles += [h for h in ax.get_legend_handles_labels()[0] if h.get_label() not in labels]
        labels |= {h.get_label() for h in handles}
    if any_huppert:
        handles.append(_huppert_handle(1.2))
    # Above the first panel: inside, it covered the deep early profiles
    axes[0].legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.02), fontsize=7.5,
                   ncols=2, frameon=False)
    _save(fig, results, out)


def check_finished(cases: list[Path]) -> list[str]:
    """Problems of the runs that did not finish, one line each.

    A run counts as finished when its newest solver log ends with "End" and
    the case holds the output at the ``endTime`` of its ``system/controlDict``.
    """
    problems = []
    for case in cases:
        log = read_log(case)
        if log is None:
            problems.append(f"{case}: no solver log (log.interThermalFoam.step*)")
            continue
        if not log.finished:
            problems.append(f"{case}: {Path(log.path).name} does not end with End")
        end = float(read_entry(read_text(case / "system" / "controlDict"), "endTime"))
        last = float(time_dirs(case)[-1])
        if not np.isclose(last, end):
            problems.append(f"{case}: last written time {last:g} s, endTime {end:g} s")
    return problems


def check_inputs(
    cases: list[Path], times: tuple[float, ...], require_finished: bool
) -> tuple[list[str], list[str]]:
    """Check the cases before anything is computed.

    Args:
        cases: Case directories.
        times: Times [s] every case must have written.
        require_finished: Also check that every run finished (``check_finished``).

    Returns:
        One line per case with missing times, and the problems of the
        unfinished runs (empty unless ``require_finished``).
    """
    missing = []
    for case in cases:
        written = np.array([float(n) for n in time_dirs(case)])
        absent = [t for t in times if _index(written, t) is None]
        if absent:
            missing.append(f"{case}: no output at t = {', '.join(f'{t:g}' for t in absent)} s")
    return missing, check_finished(cases) if require_finished else []


def _json_safe(value):
    """``value`` with every non-finite float replaced by None (null in JSON)."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    return value


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.metrics", description=__doc__.split("\n")[0])
    p.add_argument("cases", type=Path, nargs="+", help="case directories with results")
    p.add_argument("--json", type=Path, help="also write the metrics (with the front series) as JSON; undefined values are null")
    p.add_argument("--plot", type=Path, help="plot the front positions to this file (.svg or .png)")
    p.add_argument("--arrival", type=float, nargs="+", default=list(ARRIVAL_X), metavar="X",
                   help=f"positions [m] of the arrival times (default {' '.join(f'{x:g}' for x in ARRIVAL_X)})")
    p.add_argument("--front-at", type=float, nargs="+", default=[], metavar="T",
                   help="times [s] of the front against Huppert's at the same depth (adds the spreading rows)")
    p.add_argument("--huppert", action="store_true",
                   help="draw Huppert's viscous solution in the plots of viscous cases")
    p.add_argument("--front-depth", type=float, choices=(FRONT_DEPTH, FRONT_DEPTH_THIN), default=FRONT_DEPTH,
                   help=f"depth threshold [m] of the fronts in --plot (default {FRONT_DEPTH:g})")
    p.add_argument("--no-ritter", action="store_true",
                   help="leave Ritter's front out of --plot; needed for planar cases that start from different columns")
    p.add_argument("--profiles", type=Path, help="plot depth profiles at --profile-times to this file")
    p.add_argument("--profile-times", type=float, nargs="+", default=[], metavar="T",
                   help="times [s] of the depth profiles")
    p.add_argument("--allow-missing", action="store_true",
                   help="go on when a case did not write a --front-at or --profile-times time "
                        "(default: fail before any output)")
    p.add_argument("--require-finished", action="store_true",
                   help="fail before any output unless every run finished: its solver log ends with End "
                        "and it wrote the endTime of its controlDict")
    args = p.parse_args(argv)
    if args.profiles and not args.profile_times:
        p.error("--profiles needs --profile-times")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    missing, unfinished = check_inputs(
        args.cases, tuple(dict.fromkeys([*args.front_at, *args.profile_times])), args.require_finished)
    errors = unfinished + ([] if args.allow_missing else missing)
    if errors:
        for line in errors:
            print(f"Error: {line}", file=sys.stderr)
        if missing and not args.allow_missing:
            print("Give --allow-missing to go on without those times.", file=sys.stderr)
        return 1
    for line in missing:
        print(f"Warning: {line}; left out", file=sys.stderr)

    # Read once: the plots need the cases' geometry as well
    infos = [load_case(c) for c in args.cases]
    if args.plot and not args.no_ritter and (problem := check_columns(infos)):
        print(f"Error: {problem}", file=sys.stderr)
        return 1
    results = [evaluate(c, tuple(args.arrival), tuple(args.front_at), tuple(args.profile_times), inf)
               for c, inf in zip(args.cases, infos)]
    print(f"Front: last column with depth >= {FRONT_DEPTH:g} m unless another depth is given\n")
    print(table(results))
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        # Undefined values (NaN) as null: NaN is not valid JSON
        args.json.write_text(json.dumps(_json_safe([asdict(m) for m in results]), indent=1, allow_nan=False))
        print(f"\nwrote {args.json}")
    if args.plot:
        plot_fronts(results, infos, args.plot, args.huppert, not args.no_ritter, args.front_depth)
        print(f"wrote {args.plot}")
    if args.profiles:
        plot_profiles(results, infos, args.profiles, args.huppert, tuple(args.profile_times))
        print(f"wrote {args.profiles}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
