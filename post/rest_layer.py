"""Flat molasses layer at rest on a bottom at a fixed temperature: VOF against the column and erfc.

Usage (from the project root; ``make rest-check`` wraps this):
    uv run python -m post.rest_layer CASE_DIR [CASE_DIR ...] [--times T ...] [--json FILE] [--plot FILE]

Each case is made by ``scripts/prepare_rest_case.sh`` and run by ``make
run-rest``: one column of cells, a layer at the initial liquid temperature
on a bottom held at the contact temperature with the ground. It needs the
cell centres in ``0/C`` and its mesh points.

The references, on the lower half of the layer only (the upper half also
exchanges heat with the air):

- the 1D column of ``cooling/`` on the same cells, with the time step of
  ``maxDeltaT`` and the same fixed bottom: the same spatial discretisation,
  so the two should agree far closer than either does with erfc;
- the erfc solution of a half-space after a step of its surface
  temperature, which the layer follows while the conduction length is small
  against its depth.

Besides temperatures, the heat flux through the bottom, the heat lost by the
lower half, the bounds of alpha and the largest speed, each row gives the
stiff layer the momentum equation sees at the bottom:
delta = sum over faces of d (1 - mu_i / mu_f), with mu_i the viscosity at
the initial temperature, mu_f the face viscosity (at the bottom face from
the fixed temperature, between cells interpolated linearly) and d the
distance between the cell centres (at the bottom, from the face to the first
centre). For a film of depth h it lowers the flux by about 3 delta / h; the
exact value integrates (1 - mu_i / mu) over the erfc profile.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.special import erf

from cooling.analytic import surface_step, surface_step_flux
from cooling.column import Adiabatic, Column, FixedTemperature, Layer
from cooling.properties import Material, andrade_viscosity
from post.foamio import field_path, read_entry, read_internal_field, read_points, read_text, time_dirs

DEFAULT_TIMES = (10.0, 60.0, 120.0, 600.0)  # [s]
_BOTTOM = re.compile(r"\bbottom\s*\{([^{}]*)\}")


@dataclass(frozen=True)
class RestCase:
    """Inputs of a rest-layer case.

    Attributes:
        path: Case directory.
        y_faces: Heights of the cell faces, bottom to top [m].
        order: Cell indices sorted by height.
        depth: Depth of the layer (a cell face) [m].
        liquid: Thermal properties of the liquid.
        initial: Initial temperature of the layer [K].
        bottom: Temperature of the bottom [K].
        mu0: Viscosity at the initial temperature [Pa s].
        b: Activation temperature of the Andrade law [K].
        max_dt: maxDeltaT of the run, the time step of the column [s].
        revision: Repository revision the case was prepared at.
    """

    path: Path
    y_faces: np.ndarray
    order: np.ndarray
    depth: float
    liquid: Material
    initial: float
    bottom: float
    mu0: float
    b: float
    max_dt: float
    revision: str

    @property
    def widths(self) -> np.ndarray:
        return np.diff(self.y_faces)

    @property
    def centres(self) -> np.ndarray:
        return 0.5 * (self.y_faces[:-1] + self.y_faces[1:])

    @property
    def liquid_cells(self) -> int:
        """Number of cells below the surface of the layer."""
        return int(np.searchsorted(self.centres, self.depth))


@dataclass(frozen=True)
class Row:
    """Comparison at one output time; temperatures in K, lengths in m, fluxes in W/m2, heat in J/m2."""

    time: float
    max_dt_column: float  # largest |T_VOF - T_column| in the lower half
    max_dt_erfc: float  # largest |T_VOF - T_erfc| in the lower half
    max_dt_erfc_column: float  # the same for the column
    first_cell: float  # T_VOF in the first cell
    first_cell_erfc: float  # erfc at its centre
    flux: float  # out of the liquid through the bottom, VOF
    flux_column: float
    flux_exact: float
    heat: float  # lost by the lower half, VOF
    heat_column: float
    heat_exact: float  # 2 e (T_i - T_b) sqrt(t / pi)
    stiff_layer: float  # delta of the VOF temperatures
    stiff_layer_exact: float
    alpha_min: float  # all cells
    alpha_max: float
    speed_max: float  # largest |U| [m/s]


@dataclass(frozen=True)
class Result:
    case: str
    revision: str
    first_cell: float
    cells: int
    depth: float
    bottom: float
    initial: float
    rows: list[Row]


def _bottom_value(text: str) -> float:
    match = _BOTTOM.search(text)
    if not match or not re.search(r"\btype\s+fixedValue\s*;", match.group(1)):
        raise ValueError("the bottom of 0.orig/T is not a fixedValue (prepare the case with GROUND=granite)")
    value = re.search(r"\bvalue\s+uniform\s+([^;\s]+)\s*;", match.group(1))
    if not value:
        raise ValueError("the bottom of 0.orig/T has no uniform value")
    return float(value.group(1))


def read_case(path: Path) -> RestCase:
    """Read the inputs of a rest-layer case made by scripts/prepare_rest_case.sh."""
    tp = read_text(path / "constant" / "transportProperties")
    sfd = read_text(path / "system" / "setFieldsDict")
    centres = read_internal_field(field_path(path / "0", "C"))
    y_points = np.unique(np.round(read_points(path)[:, 1], 12))
    if y_points.size != centres.shape[0] + 1:
        raise ValueError(f"{path}: {centres.shape[0]} cells on {y_points.size - 1} rows; not one column of cells")
    liquid = Material(
        "liquid",
        conductivity=float(read_entry(tp, "kappa", "water")),
        density=float(read_entry(tp, "rho", "water")),
        heat_capacity=float(read_entry(tp, "Cp", "water")),
    )
    initial = float(read_entry(sfd, "liquidT"))
    if not math.isclose(float(read_entry(tp, "T0", "liquidViscosity")), initial, rel_tol=1e-12):
        raise ValueError(f"{path}: T0 of the viscosity differs from the initial liquid temperature")
    rev = path / "REVISION"
    return RestCase(
        path=path,
        y_faces=y_points,
        order=np.argsort(centres[:, 1]),
        depth=float(read_entry(sfd, "layerDepth")),
        liquid=liquid,
        initial=initial,
        bottom=_bottom_value(read_text(path / "0.orig" / "T")),
        mu0=float(read_entry(tp, "mu0", "liquidViscosity")),
        b=float(read_entry(tp, "B", "liquidViscosity")),
        max_dt=float(read_entry(read_text(path / "system" / "controlDict"), "maxDeltaT")),
        revision=rev.read_text().strip() if rev.is_file() else "unknown",
    )


def stiff_layer(temperature: np.ndarray, centres: np.ndarray, faces: np.ndarray, bottom: float, case: RestCase) -> float:
    """Stiff layer of the momentum equation for cell temperatures over a bottom at ``bottom`` [m].

    Sum of d (1 - mu_i / mu_f) over the bottom face and the faces between the
    given cells, as the cell-centred laplacian(muEff, U) sees them.
    """
    mu = andrade_viscosity(temperature, case.mu0, case.b, case.initial)
    w = (centres[1:] - faces[1:-1]) / (centres[1:] - centres[:-1])  # weight of the lower cell
    mu_face = np.concatenate(([andrade_viscosity(bottom, case.mu0, case.b, case.initial)],
                              w * mu[:-1] + (1.0 - w) * mu[1:]))
    distance = np.concatenate(([centres[0] - faces[0]], np.diff(centres)))
    return float(np.sum(distance * (1.0 - case.mu0 / mu_face)))


def exact_stiff_layer(t: float, case: RestCase, points: int = 200_001) -> float:
    """Integral of (1 - mu_i / mu) over the erfc profile at time ``t`` [m]."""
    span = 12.0 * math.sqrt(case.liquid.diffusivity * t)
    y = np.linspace(0.0, span, points)
    temp = case.bottom + (case.initial - case.bottom) * erf(y / (2.0 * math.sqrt(case.liquid.diffusivity * t)))
    return float(np.trapezoid(1.0 - case.mu0 / andrade_viscosity(temp, case.mu0, case.b, case.initial), y))


def compare(case: RestCase, times: tuple[float, ...] = DEFAULT_TIMES) -> Result:
    """Compare the written times ``times`` of ``case`` with the column and erfc.

    Raises:
        FileNotFoundError: If a time was not written.
    """
    written = {float(name): name for name in time_dirs(case.path) if float(name) > 0.0}
    missing = [t for t in times if t not in written]
    if missing:
        raise FileNotFoundError(f"{case.path}: times not written: {', '.join(f'{t:g}' for t in missing)}")

    n_liquid = case.liquid_cells
    widths, centres = case.widths, case.centres
    if not math.isclose(float(widths[:n_liquid].sum()), case.depth, rel_tol=1e-9):
        raise ValueError(f"{case.path}: the surface of the layer ({case.depth} m) is not on a face")
    lower = centres < 0.5 * case.depth
    column = Column([Layer(case.liquid, case.depth, case.initial)], Adiabatic(), FixedTemperature(case.bottom),
                    cell_widths=[widths[:n_liquid]])
    col = column.run(max(times), dt=case.max_dt, output_times=times)

    rho_cp, k = case.liquid.volumetric_heat_capacity, case.liquid.conductivity
    effusivity = case.liquid.effusivity
    rows = []
    for t in times:
        name = written[t]
        temp = read_internal_field(field_path(case.path / name, "T"))[case.order]
        alpha = read_internal_field(field_path(case.path / name, "alpha.water"))
        speed = np.linalg.norm(read_internal_field(field_path(case.path / name, "U")), axis=1)
        i = int(np.argmin(np.abs(col.times - t)))
        t_col = col.temperature[i]
        exact = surface_step(centres[:n_liquid], t, case.initial, case.bottom, case.liquid.diffusivity)
        vof = temp[:n_liquid]
        rows.append(Row(
            time=t,
            max_dt_column=float(np.max(np.abs(vof - t_col)[lower[:n_liquid]])),
            max_dt_erfc=float(np.max(np.abs(vof - exact)[lower[:n_liquid]])),
            max_dt_erfc_column=float(np.max(np.abs(t_col - exact)[lower[:n_liquid]])),
            first_cell=float(vof[0]),
            first_cell_erfc=float(exact[0]),
            flux=float(2.0 * k * (vof[0] - case.bottom) / widths[0]),
            flux_column=float(col.bottom_flux[i]),
            flux_exact=surface_step_flux(t, case.initial, case.bottom, k, case.liquid.diffusivity),
            heat=float(np.sum((rho_cp * widths * (case.initial - temp))[lower])),
            heat_column=float(np.sum((rho_cp * widths[:n_liquid] * (case.initial - t_col))[lower[:n_liquid]])),
            heat_exact=2.0 * effusivity * (case.initial - case.bottom) * math.sqrt(t / math.pi),
            stiff_layer=stiff_layer(vof[lower[:n_liquid]], centres[lower], case.y_faces[: lower.sum() + 1],
                                    case.bottom, case),
            stiff_layer_exact=exact_stiff_layer(t, case),
            alpha_min=float(alpha.min()),
            alpha_max=float(alpha.max()),
            speed_max=float(speed.max()),
        ))
    return Result(
        case=case.path.name,
        revision=case.revision,
        first_cell=float(widths[0]),
        cells=int(widths.size),
        depth=case.depth,
        bottom=case.bottom,
        initial=case.initial,
        rows=rows,
    )


def table(results: list[Result]) -> str:
    """Plain-text table of the comparisons."""
    lines = [
        (
            "first cell, t: |T_VOF - T_col| | |T_VOF - erfc| (column) | first cell T_VOF / erfc | "
            "flux VOF / exact | heat VOF / exact | stiff layer VOF / exact | alpha | |U|max"
        ),
    ]
    for r in results:
        for row in r.rows:
            lines.append(
                f"{r.first_cell * 1e3:5.2g} mm, {row.time:4.0f} s: {row.max_dt_column:.1e} K | "
                f"{row.max_dt_erfc:.4f} ({row.max_dt_erfc_column:.4f}) K | "
                f"{row.first_cell - 273.15:.3f} / {row.first_cell_erfc - 273.15:.3f} degC | "
                f"{row.flux / row.flux_exact:.4f} | {row.heat / row.heat_exact:.4f} | "
                f"{row.stiff_layer * 1e3:.2f} / {row.stiff_layer_exact * 1e3:.2f} mm | "
                f"[{row.alpha_min:.1e}, 1 + {row.alpha_max - 1:.1e}] | {row.speed_max:.1e} m/s"
            )
    return "\n".join(lines)


def _json_safe(value):
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    return value


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="python -m post.rest_layer", description=__doc__.split("\n")[0])
    p.add_argument("cases", type=Path, nargs="+", help="rest-layer case directories with results")
    p.add_argument("--times", type=float, nargs="+", default=list(DEFAULT_TIMES), metavar="T",
                   help=f"output times to compare [s] (default {' '.join(f'{t:g}' for t in DEFAULT_TIMES)})")
    p.add_argument("--json", type=Path, help="write the comparison (unrounded) as JSON")
    p.add_argument("--plot", type=Path, help="plot the temperature near the bottom to this file (.svg or .png)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    times = tuple(sorted(set(args.times)))
    try:
        results = [compare(read_case(c), times) for c in args.cases]
    except (FileNotFoundError, ValueError, KeyError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1
    print(table(results))
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "description": "Flat molasses layer at rest on a bottom at the contact temperature "
                           "(post/rest_layer.py): VOF against the 1D column on the same cells and erfc; "
                           "lower half of the layer",
            "units": "K, m, W/m2, J/m2, s",
            "results": [asdict(r) for r in results],
        }
        args.json.write_text(json.dumps(_json_safe(payload), indent=1) + "\n")
    if args.plot:
        from post.rest_layer_plot import plot_profiles

        try:
            plot_profiles([read_case(c) for c in args.cases], args.plot)
        except FileNotFoundError as err:
            print(f"Error: {err}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
