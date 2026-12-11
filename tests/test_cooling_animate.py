"""Tests of the fields and the frames of the cooling heat-map animation."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import QuadMesh

from cooling import animate, sun
from cooling.fields import run_fields
from cooling.properties import MOLASSES
from cooling.scenario import THICKNESSES, TIME_STEP, Case, run_case
from cooling.weather import COLLAPSE_HOUR, DAYS


@pytest.fixture(scope="module")
def layers():
    """Both days for every layer of the scenario runs."""
    return {h: [run_fields(Case(day, h)) for day in DAYS] for h in THICKNESSES}


@pytest.fixture(scope="module")
def days(layers):
    return layers[0.1]


def test_fields_agree_with_the_scenario_run(days) -> None:
    for fields in days:
        reference = run_case(fields.case)
        every = np.searchsorted(fields.hours, reference.hours - 1e-9)
        np.testing.assert_allclose(fields.hours[every], reference.hours)
        # The outputs land on the 30 s steps of both runs, so the fields are the same
        for name in ("surface", "contact", "ratio_flow", "air"):
            np.testing.assert_allclose(getattr(fields, name)[every], getattr(reference, name), rtol=1e-9)
        assert fields.ratio.shape == (fields.hours.size, fields.molasses_faces.size - 1)
        assert fields.molasses_faces[0] == pytest.approx(0.0, abs=1e-12)
        assert fields.molasses_faces[-1] == pytest.approx(0.1)


@pytest.mark.parametrize("day", list(DAYS))
def test_heat_into_the_molasses_changes_its_heat_content(day) -> None:
    # With an output at every step, implicit Euler closes the balance step by step
    f = run_fields(Case(day, 0.05), every=TIME_STEP)
    content = f.temperature[:, f.first_molasses:] @ np.diff(f.molasses_faces) * MOLASSES.volumetric_heat_capacity
    heat = sum(f.heat.values())
    np.testing.assert_allclose(np.diff(content) / TIME_STEP, heat[1:], rtol=1e-4, atol=0.05)
    assert np.isnan(f.heat["ground"][0])
    # Signs: the sun heats, the street cools the molasses at first
    assert f.heat["sun"][1] > 0.0 > f.heat["ground"][1]


def test_fields_reject_other_paths_and_intervals() -> None:
    with pytest.raises(ValueError, match="path"):
        run_fields(Case("winter", 0.1, path="surface"))
    with pytest.raises(ValueError, match="interval"):
        run_fields(Case("winter", 0.1), every=0.0)


def test_clock() -> None:
    assert [animate.clock_label(h) for h in (0.0, 6.0, 12.0)] == ["12:40", "18:40", "00:40"]
    assert [animate.hours_at(c) for c in ("12:40", "18:40", "00:40")] == pytest.approx([0.0, 6.0, 12.0])
    for bad in ("00:41", "12:39", "18.40", "25:00", "18:60"):
        with pytest.raises(ValueError):
            animate.hours_at(bad)


def test_one_frame_per_minute(days) -> None:
    assert days[0].hours.size == days[1].hours.size == 721
    assert [animate.clock_label(h) for h in days[0].hours[[0, 1, 720]]] == ["12:40", "12:41", "00:40"]


def test_labels_of_temperatures_and_ratios() -> None:
    assert [animate._celsius(273.15 + t) for t in (-4.7, -0.3, 0.2, 19.0)] == ["−5 °C", "0 °C", "0 °C", "19 °C"]
    assert [animate._ratio_label(v) for v in (0.125, 0.5, 1, 8)] == ["×1/8", "×1/2", "×1", "×8"]


def test_scales_hold_every_layer_of_the_scenario(layers) -> None:
    for runs in layers.values():
        for fields in runs:
            animate.check_scales(fields)
    # The coldest layer lies between them (-5.16 degC)
    animate.check_scales(run_fields(Case("winter", 0.06)))


def test_scales_refuse_what_leaves_them(days) -> None:
    with pytest.raises(ValueError, match="viscosity ratio"):
        animate.check_scales(replace(days[0], ratio=days[0].ratio * 10.0))
    with pytest.raises(ValueError, match="temperature"):
        animate.check_scales(replace(days[0], temperature=days[0].temperature - 20.0))
    for source, shift in (("sun", 1000.0), ("air and sky", -1000.0)):
        with pytest.raises(ValueError, match="surface heat"):
            animate.check_scales(replace(days[0], heat={**days[0].heat, source: days[0].heat[source] + shift}))
    # A cell of the ground alone counts where it is shown, and not below
    top = days[0].first_molasses - 1
    for cell, refused in ((top, True), (0, False)):
        temperature = days[0].temperature.copy()
        temperature[360, cell] = 273.15 + 70.0
        changed = replace(days[0], temperature=temperature)
        if refused:
            with pytest.raises(ValueError, match="temperature"):
                animate.check_scales(changed)
        else:
            animate.check_scales(changed)


def _maps(fig) -> list[QuadMesh]:
    return [c for ax in fig.axes for c in ax.collections if isinstance(c, QuadMesh) and len(c.get_array().shape) == 2
            and ax.get_xlim() == (0.0, 12.0)]


def test_scales_are_the_same_in_every_frame(days) -> None:
    limits = {tuple((m.norm.vmin, m.norm.vmax) for m in _maps(animate.draw_frame(days, k))) for k in (1, 360, 720)}
    assert limits == {(animate.VISCOSITY_RANGE, animate.TEMPERATURE_RANGE) * 2}


def test_a_frame_shows_nothing_after_its_time(days) -> None:
    assert not _maps(animate.draw_frame(days, 0))
    for k in (1, 360, 720):
        fig = animate.draw_frame(days, k)
        now = days[0].hours[k]
        maps = _maps(fig)
        assert len(maps) == 4
        for m in maps:
            x = m.get_coordinates()[..., 0]
            assert (x.min(), x.max()) == (0.0, now)
        curves = [line for ax in fig.axes for line in ax.lines if line.get_label() in animate.HEAT_COLOURS]
        assert len(curves) == 6
        assert all(line.get_xdata()[-1] == now for line in curves)


def test_the_maps_show_the_cells_of_the_run(days) -> None:
    viscosity, temperature = _maps(animate.draw_frame(days, 360))[:2]
    np.testing.assert_array_equal(viscosity.get_array(), days[0].ratio[1:361].T)
    heights = viscosity.get_coordinates()[:, 0, 1]
    np.testing.assert_allclose(heights[[0, -1]], [0.0, 10.0], atol=1e-9)
    heights = temperature.get_coordinates()[:, 0, 1]
    assert heights[0] <= -10.0 + 1e-6 and heights[1] > -10.0
    np.testing.assert_allclose(temperature.get_array()[-1], days[0].temperature[1:361, -1] - 273.15)


def test_the_texts_and_curves_show_the_values_of_the_run(days) -> None:
    k = 360
    fig = animate.draw_frame(days, k)
    texts = [t.get_text() for t in fig.texts]
    assert "18:40 EST" in texts
    for f in days:
        assert f"Viscosity relative to the start   whole layer ×{f.ratio_flow[k]:.1f}" in texts
        surface, contact, air = (round(t[k] - 273.15) for t in (f.surface, f.contact, f.air))
        assert f"Temperature   surface {surface} °C, bottom {contact} °C" in texts
        assert f"air {air} °C" in texts
    panels = [ax for ax in fig.axes if len(ax.lines) >= 4 and ax.get_ylim() == animate.HEAT_RANGE]
    assert len(panels) == 2
    for ax, f in zip(panels, days, strict=True):
        for line in ax.lines:
            if line.get_label() in f.heat:
                np.testing.assert_array_equal(line.get_ydata(), f.heat[line.get_label()][: k + 1])


def test_sunset_appears_at_sunset(days) -> None:
    sunsets = [sun.sunset(f2.day, f2.site) - COLLAPSE_HOUR for f2 in DAYS.values()]
    for column, sunset in enumerate(sunsets):
        for k, shown in ((int(np.floor(sunset * 60)), False), (int(np.ceil(sunset * 60)), True)):
            fig = animate.draw_frame(days, k)
            panels = [ax for ax in fig.axes if ax.get_ylim() == animate.HEAT_RANGE]
            ax = panels[column]
            assert [t.get_text() for t in ax.texts] == (["sunset"] if shown else [])
            at_sunset = [ax2 for ax2 in fig.axes for line in ax2.lines
                         if list(line.get_xdata()) == pytest.approx([sunset, sunset], abs=1e-9)]
            assert len(at_sunset) == (3 if shown else 0)


def test_the_footer_names_the_revision(days) -> None:
    for revision, text in (("abc1234", "cooling/ at abc1234:"), ("", "cooling/ at working tree:")):
        assert any(text in t.get_text() for t in animate.draw_frame(days, 0, revision).texts)


def test_a_frame_needs_two_days_with_the_same_layer(layers) -> None:
    for runs in (layers[0.1][:1], layers[0.1] * 2, [layers[0.1][0], layers[0.2][1]]):
        with pytest.raises(ValueError, match="two days"):
            animate.draw_frame(runs, 0)


def test_frames_are_byte_reproducible(days, tmp_path) -> None:
    for name in ("a", "b"):
        animate.draw_frame(days, 360, "abc1234").savefig(tmp_path / f"{name}.png", dpi=50)
    assert (tmp_path / "a.png").read_bytes() == (tmp_path / "b.png").read_bytes()


@pytest.mark.parametrize("thickness", THICKNESSES)
@pytest.mark.parametrize("k", [0, 235, 400, 720])
def test_texts_do_not_overlap_or_leave_the_frame(layers, thickness, k) -> None:
    fig = animate.draw_frame(layers[thickness], k, "abc1234-dirty")
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    texts = [t for t in fig.texts] + [t for ax in fig.axes for t in ax.texts]
    for ax in fig.axes:
        texts += ax.get_xticklabels() + ax.get_yticklabels()
        texts += ax.get_legend().get_texts() if ax.get_legend() else []
    boxes = [(t.get_text(), t.get_window_extent(renderer)) for t in texts if t.get_text()]
    assert len(boxes) > 30
    frame = fig.bbox
    for i, (a, box) in enumerate(boxes):
        assert frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1, a
        for b, other in boxes[i + 1:]:
            assert not box.overlaps(other), f"{a!r} overlaps {b!r}"


def test_frames_at_clock_times(tmp_path, capsys) -> None:
    assert animate.main(["--out", str(tmp_path), "--at", "18:40", "--dpi", "50", "--every", "10"]) == 0
    assert [p.name for p in tmp_path.iterdir()] == ["cooling-heatmap-1840.png"]
    assert animate.main(["--out", str(tmp_path), "--at", "18:45", "--every", "10"]) == 1
    assert "no output at 18:45" in capsys.readouterr().err
    assert animate.main(["--out", str(tmp_path), "--at", "00:41"]) == 1


@pytest.mark.parametrize("option, value", [
    (name, value)
    for name in ("thickness", "every", "fps", "gif-fps", "gif-speed", "dpi")
    for value in ("0", "-1", "nan", "inf")
] + [("gif-width", "0"), ("jobs", "0"), ("hold", "-1"), ("hold", "nan")])
def test_bad_numbers_fail_before_anything_is_drawn(tmp_path, capsys, option, value) -> None:
    out = tmp_path / "out"
    assert animate.main(["--out", str(out), "--at", "18:40", f"--{option}={value}"]) == 1
    assert f"--{option} must" in capsys.readouterr().err
    assert not out.exists()
