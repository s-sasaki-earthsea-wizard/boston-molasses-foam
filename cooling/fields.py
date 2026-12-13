"""Full fields of one cooling-column run, for the heat maps (#12).

``cooling.scenario.run_case`` reduces a run to time series and a few
profiles; here every cell of the molasses and the ground is kept at every
output, with the heat that enters the molasses from each side.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from cooling.scenario import (
    DURATION,
    HOUR,
    TIME_STEP,
    Case,
    build_column,
    flow_weighted,
    viscosity_ratio,
)
from cooling.weather import DAYS

SOURCES = ("sun", "air and sky", "ground")


@dataclass(frozen=True)
class CaseFields:
    """Fields of a run at ``hours`` after the collapse.

    Attributes:
        case: The run.
        hours: Output times [h], starting at 0.
        faces: Heights of the cell faces, 0 at the street [m]; negative in the ground.
        temperature: Temperature of every cell, shape (times, cells) [K].
        first_molasses: Index of the lowest cell of the molasses.
        ratio: Viscosity of the molasses cells relative to the start, shape (times, molasses cells).
        ratio_flow: Flow-weighted viscosity of the layer relative to the start.
        surface: Temperature of the free surface [K].
        contact: Temperature at the bottom of the molasses [K].
        air: Air temperature [K].
        heat: Heat flux into the molasses from each of ``SOURCES`` [W/m2]. The
            flux from the ground is NaN at t = 0, where the contact of two
            bodies at different temperatures makes it unbounded.
    """

    case: Case
    hours: np.ndarray
    faces: np.ndarray
    temperature: np.ndarray
    first_molasses: int
    ratio: np.ndarray
    ratio_flow: np.ndarray
    surface: np.ndarray
    contact: np.ndarray
    air: np.ndarray
    heat: dict[str, np.ndarray]

    @property
    def molasses_faces(self) -> np.ndarray:
        """Heights of the cell faces of the molasses [m]."""
        return self.faces[self.first_molasses:]


def run_fields(case: Case, every: float = 60.0) -> CaseFields:
    """Run ``case`` for 12 h and keep all cells every ``every`` seconds.

    Args:
        case: A run that exchanges heat with the air and the ground (path "both").
        every: Output interval [s].
    """
    if case.path != "both":
        raise ValueError(f"the fields need the exchange with both the air and the ground (got path {case.path!r})")
    if not every > 0.0:
        raise ValueError(f"the output interval must be positive (got {every})")
    day = DAYS[case.day]
    column = build_column(case)
    result = column.run(DURATION, TIME_STEP, np.arange(every, DURATION, every))

    layer = len(column.layers) - 1
    depth, cells = result.depth_in_layer(layer)
    first = int(cells[0])
    ratio = viscosity_ratio(result.temperature[:, cells], day.molasses_initial)

    terms = [column.surface.terms(t, ts) for t, ts in zip(result.times, result.surface_temperature, strict=True)]
    below, above = result.temperature[:, first - 1], result.temperature[:, first]
    from_ground = column.face_conductance[first - 1] * (below - above)
    from_ground[0] = np.nan
    return CaseFields(
        case=case,
        hours=result.times / HOUR,
        faces=np.concatenate([[0.0], np.cumsum(result.widths)]) - result.interfaces[-1],
        temperature=result.temperature,
        first_molasses=first,
        ratio=ratio,
        ratio_flow=flow_weighted(ratio, case.thickness - depth, result.widths[cells], case.thickness),
        surface=result.surface_temperature,
        contact=result.interface_temperature[:, -1],
        air=np.array([day.air(t) for t in result.times]),
        heat={
            "sun": np.array([r.shortwave for r in terms]),
            "air and sky": -np.array([r.convection + r.longwave for r in terms]),
            "ground": from_ground,
        },
    )
