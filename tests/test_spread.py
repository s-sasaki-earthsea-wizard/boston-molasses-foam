"""Tests of post.spread: the clock, the depths of discs and strips, their pixels and the CLI, on synthetic cases."""

from __future__ import annotations

import io
import re
from pathlib import Path

import numpy as np
import pytest
from matplotlib.colors import to_rgb

from post import spread
from post.spread import (COLOURS, GROUND, SCALE, classes, clock, disc_distance, draw_frame, frame_times, paint,
                         playback_speed, reach_label, read_run, strip_distance)
from tests.foamcase import column_alpha, write_case

pytestmark = pytest.mark.filterwarnings("ignore:Glyph")  # drawn without the font of the deck

X_FACES = np.linspace(0.0, 200.0, 201)  # 1 m cells
Y_FACES = np.concatenate([np.linspace(0.0, 1.0, 21), [1.5, 2.0, 3.0]])
X = 0.5 * (X_FACES[:-1] + X_FACES[1:])
TIMES = np.array([0.0, 0.5, 1.0])


def _case(path: Path, wedge: bool, variant: str = "central", finished: bool = True, outlet: bool = False) -> Path:
    """A 3 m column, then 0.3 m deep up to 100 m, then 0.05 m up to 120 m and 0.3 m only up to 40 m."""
    depths = {"0": np.where(X < 10.0, 3.0, 0.0),
              "0.5": np.where(X < (200.0 if outlet else 100.0), 0.3, 0.0),
              "1": np.where(X < 40.0, 0.3, np.where(X < 120.0, 0.05, 0.0))}
    fields = {name: (column_alpha(Y_FACES, h), 0.0 * column_alpha(Y_FACES, h)) for name, h in depths.items()}
    return write_case(path, X_FACES, Y_FACES, fields, variant=variant, wedge=wedge, finished=finished)


def _end_at(case: Path, end: float) -> str:
    """Set the end of the run, so that the times written are the whole of it."""
    control = case / "system" / "controlDict"
    control.write_text(re.sub(r"(?m)^endTime\s+\S+;", f"endTime {end:g};", control.read_text()))
    return str(case)


def _rgb(hexa: str) -> list[int]:
    return [round(255 * c) for c in to_rgb(hexa)]


def test_frame_times_take_both_steps_to_the_end() -> None:
    times = frame_times()
    np.testing.assert_allclose(times[:3], [0.0, 0.5, 1.0])
    np.testing.assert_allclose(times[119:123], [59.5, 60.0, 65.0, 70.0])
    assert (times.size, times[-1]) == (1 + 120 + 108, 600.0)
    with pytest.raises(ValueError, match="60-600 s is not a whole number of steps of 7 s"):
        frame_times(((60.0, 0.5), (600.0, 7.0)))


@pytest.mark.parametrize(("t", "speed", "text"), [(0.0, 5.0, " 0.0 秒"), (59.5, 5.0, "59.5 秒"),
                                                  (60.0, 50.0, "1 分 00 秒"), (125.0, 50.0, "2 分 05 秒"),
                                                  (600.0, 50.0, "10 分 00 秒")])
def test_clock_and_playback_speed(t: float, speed: float, text: str) -> None:
    assert playback_speed(t) == speed
    assert clock(t) == text


def test_playback_speed_is_the_step_to_the_next_frame() -> None:
    times = frame_times()
    np.testing.assert_allclose([playback_speed(t) for t in times[:-1]], np.diff(times) * spread.FPS)


def test_classes_open_at_their_lower_edge_and_above_the_last() -> None:
    np.testing.assert_array_equal(classes(np.array([0.0, 0.0099, 0.01, 0.0999, 0.1, 0.25, 0.5, 2.0, 14.9, 15.0, 99.0])),
                                  [0, 0, 1, 1, 2, 3, 4, 5, 5, 5, 5])


@pytest.mark.parametrize("wedge", [True, False])
def test_read_run_keeps_the_farthest_front(tmp_path: Path, wedge: bool) -> None:
    """At 1 s the depth is above 0.1 m only up to 39.5 m, but the front has been at 99.5 m."""
    run = read_run(_case(tmp_path / "case", wedge), TIMES, wedge)
    assert (run.mu0, run.round, run.x0, run.length) == (55.0, wedge, 10.0, 200.0)
    np.testing.assert_allclose(run.depth[:, [5, 50, 110, 150]], [[3.0, 0.0, 0.0, 0.0], [0.3, 0.3, 0.0, 0.0],
                                                                [0.3, 0.05, 0.05, 0.0]], atol=1e-9)
    np.testing.assert_allclose(run.reach, [9.5, 99.5, 99.5], atol=0.01)  # the centroid of a wedge cell is just outside
    assert [reach_label(run, k) for k in range(3)] == ["10 m", "100 m", "100 m"]


def test_reach_label_says_when_the_front_is_at_the_end_of_the_domain(tmp_path: Path) -> None:
    run = read_run(_case(tmp_path / "case", False, outlet=True), TIMES, False)
    assert [reach_label(run, k) for k in range(3)] == ["10 m", "200 m〜", "200 m〜"]


def test_read_run_refuses_the_other_geometry_and_missing_times(tmp_path: Path) -> None:
    wedge = _case(tmp_path / "wedge", True)
    with pytest.raises(ValueError, match="is a wedge, given as --straight"):
        read_run(wedge, TIMES, False)
    with pytest.raises(ValueError, match=r"has not written t = 0\.7 s \(2 times missing\)"):
        read_run(wedge, np.array([0.0, 0.7, 5.0]), True)


def test_paint_colours_the_depth_at_each_distance(tmp_path: Path) -> None:
    run = read_run(_case(tmp_path / "case", True), TIMES, True)
    at = np.array([[0.0, 39.9, 40.1, 119.9, 120.1, 199.9, 200.1, 500.0]])
    deep, film, ground = _rgb(COLOURS[2]), _rgb(COLOURS[0]), _rgb(GROUND)
    np.testing.assert_array_equal(paint(run, 2, at)[0], [deep, deep, film, film, ground, ground, ground, ground])


def test_discs_and_strips_share_one_scale() -> None:
    """A pixel step is the same distance in both, and both are symmetric about the middle."""
    disc, strip = disc_distance(), strip_distance()
    assert disc.shape == (500, 500)
    assert strip.shape == (1, round(800 * SCALE))
    np.testing.assert_allclose(disc, disc[::-1])
    np.testing.assert_allclose(disc, disc.T)
    np.testing.assert_allclose(strip, strip[:, ::-1])
    np.testing.assert_allclose(strip[0, -1] - strip[0, -2], 1.0 / SCALE, rtol=1e-3)  # a whole number of pixels
    np.testing.assert_allclose(disc[250, -1] ** 2 - disc[250, 250] ** 2, (150.0 - 0.5 / SCALE) ** 2 - (0.5 / SCALE) ** 2)


def _pixels(fig) -> np.ndarray:
    from PIL import Image

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=100)
    return np.asarray(Image.open(buf).convert("RGB")).astype(int)


def test_draw_frame_puts_the_liquid_where_it_is(tmp_path: Path) -> None:
    """Pixels of the frame at 1 s: 0.3 m deep up to 40 m, a film up to 120 m, then the ground."""
    disc = read_run(_case(tmp_path / "disc", True), TIMES, True)
    strip = read_run(_case(tmp_path / "strip", False), TIMES, False)
    image = _pixels(draw_frame([disc], [strip], TIMES, 2))
    assert image.shape == (spread.HEIGHT, spread.WIDTH, 3)
    colour = {30.0: COLOURS[2], 80.0: COLOURS[0], 135.0: GROUND}
    x_disc, y_disc = spread.LABEL_COLUMN + 250, spread.HEADER + 250
    left = spread.LABEL_COLUMN + 142
    for metres, hexa in colour.items():
        d = round(metres * SCALE)
        for x, y in ((x_disc + d, y_disc), (x_disc - d, y_disc), (x_disc, y_disc + d)):
            assert np.abs(image[y, x] - _rgb(hexa)).max() <= 2, (metres, x, y)
        for side in (-1, 1):
            x = left + round(400 * SCALE) + side * d
            assert np.abs(image[spread.STRIPS_TOP + spread.STRIP_HEIGHT // 2, x] - _rgb(hexa)).max() <= 2, (metres, side)


def test_draw_frame_names_the_runs_and_is_reproducible(tmp_path: Path) -> None:
    rounds = [read_run(_case(tmp_path / v, True, variant=v), TIMES, True) for v in ("low", "central")]
    strip = read_run(_case(tmp_path / "strip", False), TIMES, False)
    fig = draw_frame(rounds, [strip], TIMES, 1)
    texts = [t.get_text() for t in fig.texts] + [t.get_text() for ax in fig.axes for t in ax.texts]
    assert [t for t in texts if t.endswith("Pa·s")] == ["55 Pa·s", "20 Pa·s", "55 Pa·s"]
    assert texts.count("100 m") >= 3  # the farthest front of each run
    assert " 0.5 秒" in texts and "5倍速" in texts
    again = _pixels(draw_frame(rounds, [strip], TIMES, 1))
    np.testing.assert_array_equal(_pixels(fig), again)


@pytest.fixture
def short_clip(monkeypatch: pytest.MonkeyPatch) -> list:
    """A clip of the three times of the cases, without the deck's font and without encoding; the calls it makes."""
    calls: list = []

    def mp4(ffmpeg, frames_dir, fps, hold, out, **kwargs):
        calls.append((out.name, fps, hold, kwargs))
        out.write_bytes(b"x")

    def gif(ffmpeg, frames_dir, fps, gif_fps, width, hold, out, **kwargs):
        calls.append((out.name, fps, gif_fps, width, hold, kwargs))
        out.write_bytes(b"x")

    monkeypatch.setattr(spread, "use_deck_font", lambda: None)
    monkeypatch.setattr(spread, "frame_times", lambda: TIMES)
    monkeypatch.setattr(spread.shutil, "which", lambda name: "/usr/bin/ffmpeg")
    monkeypatch.setattr(spread, "encode_mp4", mp4)
    monkeypatch.setattr(spread, "encode_gif", gif)
    return calls


def test_main_renders_every_frame_and_encodes_both(tmp_path: Path, short_clip: list) -> None:
    out = tmp_path / "out"
    (out / "frames").mkdir(parents=True)
    (out / "frames" / "frame_00009.png").write_bytes(b"old")
    assert spread.main(["--round", _end_at(_case(tmp_path / "disc", True), 1.0), "--straight",
                        _end_at(_case(tmp_path / "strip", False), 1.0), "--out", str(out), "--jobs", "2"]) == 0
    assert sorted(p.name for p in (out / "frames").iterdir()) == [f"frame_{k:05d}.png" for k in range(3)]
    assert short_clip == [("spread.mp4", 10.0, 3.0, {}), ("spread.gif", 10.0, 10.0, 1080, 3.0, {"keep_ends": True})]


def test_main_draws_a_still_of_a_running_case_but_no_clip(tmp_path: Path, short_clip: list,
                                                          capsys: pytest.CaptureFixture) -> None:
    out = tmp_path / "out"
    args = ["--round", str(_case(tmp_path / "disc", True)), "--straight",
            str(_case(tmp_path / "strip", False, finished=False)), "--out", str(out)]
    assert spread.main(args) == 1
    assert "does not end with End" in capsys.readouterr().err
    assert not out.exists()
    assert spread.main([*args, "--still", "0.5"]) == 0
    assert [p.name for p in out.iterdir()] == ["spread-0.5s.png"]
    assert spread.main([*args, "--still", "0.7"]) == 1
    assert "no frame at 0.7 s" in capsys.readouterr().err
    assert short_clip == []


@pytest.mark.parametrize("extra", [["--round", "a", "b", "c", "d"], ["--straight", "a", "b", "c", "d"],
                                   ["--hold", "-1"], ["--gif-width", "0"], ["--jobs", "0"]])
def test_parse_args_refuses_what_does_not_fit(extra: list[str]) -> None:
    with pytest.raises(SystemExit):
        spread.parse_args(["--round", "a", "--straight", "b", "--out", "o", *extra])
