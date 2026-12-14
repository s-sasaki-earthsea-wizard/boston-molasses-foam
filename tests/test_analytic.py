"""Tests of the analytic reference solutions."""

from __future__ import annotations

import numpy as np
import pytest

from post.analytic import (
    HUPPERT_ETA_N,
    HUPPERT_XI_N,
    huppert,
    huppert_axisymmetric,
    huppert_front,
    huppert_radius,
)

AREA, G, NU = 144.0, 9.81, 55.0 / 1430.0  # Step 4-5 column, central molasses
VOLUME = np.pi * 13.716**2 * 14.8844  # [m^3] real tank


@pytest.mark.parametrize("t", [0.0, -1.0])
def test_huppert_needs_positive_time(t: float) -> None:
    with pytest.raises(ValueError, match="t > 0"):
        huppert(np.array([0.0, 10.0]), t, AREA, G, NU)


@pytest.mark.parametrize("t", [30.0, 120.0, 600.0])
def test_huppert_profile_holds_the_area(t: float) -> None:
    x_n = huppert_front(t, AREA, G, NU)
    x = np.linspace(0.0, float(x_n), 200001)
    depth = huppert(x, t, AREA, G, NU).depth
    assert np.trapezoid(depth, x) == pytest.approx(AREA, rel=1e-4)
    assert huppert(x, t, AREA, G, NU).x_front == pytest.approx(x_n)
    assert HUPPERT_ETA_N == pytest.approx(1.41124477, rel=1e-8)


@pytest.mark.parametrize("t", [30.0, 120.0, 600.0])
def test_huppert_front_at_a_depth(t: float) -> None:
    x_d = float(huppert_front(t, AREA, G, NU, depth=0.25))
    assert x_d < float(huppert_front(t, AREA, G, NU))
    assert huppert(np.array([x_d]), t, AREA, G, NU).depth[0] == pytest.approx(0.25, rel=1e-9)


@pytest.mark.parametrize("t", [0.0, -1.0])
def test_axisymmetric_needs_positive_time(t: float) -> None:
    with pytest.raises(ValueError, match="t > 0"):
        huppert_axisymmetric(np.array([0.0, 10.0]), t, VOLUME, G, NU)


def test_axisymmetric_is_undefined_at_negative_radii() -> None:
    t = 120.0
    r_n = float(huppert_radius(t, VOLUME, G, NU))
    depth = huppert_axisymmetric(np.array([-1.0, 0.0]), t, VOLUME, G, NU).depth
    assert np.isnan(depth[0])
    assert depth[1] == pytest.approx(4.0 * VOLUME / (3.0 * np.pi * r_n**2))


@pytest.mark.parametrize("t", [30.0, 120.0, 600.0])
def test_axisymmetric_profile_holds_the_volume(t: float) -> None:
    r_n = float(huppert_radius(t, VOLUME, G, NU))
    r = np.linspace(0.0, r_n, 200001)
    solution = huppert_axisymmetric(r, t, VOLUME, G, NU)
    assert np.trapezoid(2.0 * np.pi * r * solution.depth, r) == pytest.approx(VOLUME, rel=1e-4)
    assert solution.x_front == pytest.approx(r_n)
    assert HUPPERT_XI_N == pytest.approx(0.894, abs=5e-4)  # as published


def test_axisymmetric_profile_solves_the_lubrication_equation() -> None:
    """h_t = (g / (3 nu)) (1/r) (r h^3 h_r)_r away from the front, by central differences."""
    t, dt = 120.0, 0.01
    r_n = float(huppert_radius(t, VOLUME, G, NU))
    r = np.linspace(0.1 * r_n, 0.8 * r_n, 2001)
    h_t = (huppert_axisymmetric(r, t + dt, VOLUME, G, NU).depth
           - huppert_axisymmetric(r, t - dt, VOLUME, G, NU).depth) / (2.0 * dt)
    h = huppert_axisymmetric(r, t, VOLUME, G, NU).depth
    flux = r * h**3 * np.gradient(h, r)
    rhs = G / (3.0 * NU) * np.gradient(flux, r) / r
    inner = slice(5, -5)
    np.testing.assert_allclose(h_t[inner], rhs[inner], atol=1e-3 * np.abs(h_t).max())


@pytest.mark.parametrize("t", [30.0, 120.0, 600.0])
def test_axisymmetric_front_at_a_depth(t: float) -> None:
    r_d = float(huppert_radius(t, VOLUME, G, NU, depth=0.1))
    assert r_d < float(huppert_radius(t, VOLUME, G, NU))
    assert huppert_axisymmetric(np.array([r_d]), t, VOLUME, G, NU).depth[0] == pytest.approx(0.1, rel=1e-9)


def test_axisymmetric_front_at_a_depth_the_current_no_longer_has() -> None:
    assert np.isnan(huppert_radius(600.0, VOLUME, G, NU, depth=5.0))
