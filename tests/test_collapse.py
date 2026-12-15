"""Tests of post.collapse: shared times, front speeds, the frame and the CLI, on series and synthetic cases."""

from __future__ import annotations

import dataclasses
import io
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from post import collapse
from post import plot as pp
from post.animate import FRAME_PATTERN, encode_gif, encode_mp4
from post.collapse import FRONT_DEPTH, Settings, clip_times, draw_frame, read_runs, window_speeds
from post.escape import read_fronts
from post.frames import load_case
from post.metrics import ramp_colours
from post.prior_work import HISTORICAL_SPEED
from tests.foamcase import column_alpha, write_case

X_FACES = np.linspace(0.0, 60.0, 121)  # 0.5 m cells
Y_FACES = np.concatenate([np.linspace(0.0, 2.0, 41), [2.5, 3.0, 4.0]])
X = 0.5 * (X_FACES[:-1] + X_FACES[1:])
# Time -> the layer reaches x < this, 0.3 m deep; written every 0.25 s
REACH = {"0.25": 14.0, "0.5": 18.0, "0.75": 21.0, "1": 26.0, "1.25": 31.0, "1.5": 30.0}


def _case(path: Path, variant: str = "central", wedge: bool = False, reach: dict | None = None) -> Path:
    fields = {"0": column_alpha(Y_FACES, np.where(X < 10.0, 2.0, 0.0))}
    for name, x in (reach or REACH).items():
        fields[name] = column_alpha(Y_FACES, np.where(X < x, 0.3, 0.0))
    # The liquid moves at 4 m/s, so the frames have a speed to colour
    return write_case(path, X_FACES, Y_FACES, {k: (a, 4.0 * a) for k, a in fields.items()}, variant=variant,
                      wedge=wedge)


def test_window_speeds_take_the_farthest_front_from_the_window_times() -> None:
    """The front at 1.25 s (8 m) is between the window times, so the last interval stays at 6 m."""
    t_a, t_b, u = window_speeds(np.arange(0.0, 1.51, 0.25), np.array([0.0, 2.0, 4.0, 3.0, 6.0, 8.0, 5.0]))
    np.testing.assert_allclose(t_a, [0.0, 0.5, 1.0])
    np.testing.assert_allclose(t_b, [0.5, 1.0, 1.5])
    np.testing.assert_allclose(u, [8.0, 4.0, 0.0])


def test_window_speeds_find_the_window_times_in_rounded_times() -> None:
    times = np.cumsum(np.full(50, 0.02))  # 0.02 ... 1.0, with rounding noise
    t_a, t_b, u = window_speeds(np.r_[0.0, times], np.linspace(0.0, 10.0, 51))
    np.testing.assert_allclose(t_a, [0.0, 0.5])
    np.testing.assert_allclose(u, [10.0, 10.0])


def test_window_speeds_need_times_up_to_one_window() -> None:
    with pytest.raises(ValueError, match="up to 0.5 s at least"):
        window_speeds(np.array([0.0, 0.2, 0.4]), np.array([1.0, 2.0, 3.0]))


def test_window_speeds_need_every_boundary_of_the_windows() -> None:
    """Written every 0.2 s, 0 and 1 s are on the boundaries but 0.5 s is not: no 1 s mean drawn as a 0.5 s one."""
    times = np.round(np.arange(0.0, 1.01, 0.2), 10)
    with pytest.raises(ValueError, match=r"no written time at 0\.5 s"):
        window_speeds(times, np.linspace(9.75, 19.75, times.size))
    # The missing boundaries are named, the first one too
    with pytest.raises(ValueError, match=r"no written time at 0, 1\.5 s"):
        window_speeds(np.array([0.25, 0.5, 1.0, 1.75]), np.zeros(4))


def test_clip_times_cut_at_t_max_and_need_the_same_times(tmp_path: Path) -> None:
    info = load_case(_case(tmp_path / "a"))
    assert clip_times([info, info], 1.0) == ("0", "0.25", "0.5", "0.75", "1")
    gap = dataclasses.replace(info, times=tuple(n for n in info.times if n != "0.5"))
    with pytest.raises(ValueError, match="not written the same times up to 1 s"):
        clip_times([info, gap], 1.0)
    # Past the end of the shorter run is fine when the clip stops before it
    short = dataclasses.replace(info, times=info.times[:3])
    assert clip_times([info, short], 0.5) == ("0", "0.25", "0.5")
    with pytest.raises(ValueError, match="fewer than two"):
        clip_times([info], 0.1)
    # A run that has not reached the end of the clip, e.g. one still running
    with pytest.raises(ValueError, match="up to 1.5 s only, not to 2 s"):
        clip_times([info, info], 2.0)


def test_read_runs_cut_the_fronts_to_the_clip_and_name_the_runs(tmp_path: Path) -> None:
    low, central = _case(tmp_path / "low", variant="low"), _case(tmp_path / "central")
    runs = read_runs([central, low], 1.0)
    assert [r.name for r in runs] == ["central", "low"]
    assert runs[0].label == "central, μ₀ = 55 Pa s"
    whole = read_fronts(central)
    assert runs[0].info.times == ("0", "0.25", "0.5", "0.75", "1")
    np.testing.assert_array_equal(runs[0].front, whole.fronts[FRONT_DEPTH][:5])
    # From 9.75 m at 0 s to 17.75 m at 0.5 s and 25.75 m at 1 s
    np.testing.assert_allclose(runs[0].speed, [16.0, 16.0])
    # Two runs of one variant are named by their cases
    twin = read_runs([central, _case(tmp_path / "twin")], 1.0)
    assert [r.name for r in twin] == ["central", "twin"]


def test_draw_frame_holds_the_scales_and_shows_the_speeds_up_to_its_time(tmp_path: Path) -> None:
    runs = read_runs([_case(tmp_path / "central"), _case(tmp_path / "low", variant="low")], 1.5)
    s = Settings(x_max=40.0, speed_max=24.0, t_max=1.5, title="T", subtitle="S")
    fig = draw_frame(runs, 3, s)  # 0.75 s
    strips, cbar, speed = fig.axes[0], fig.axes[2], fig.axes[3]
    assert [ax.get_xlim() for ax in fig.axes[:2]] == [(0.0, 40.0), (0.0, 40.0)]
    assert [ax.get_ylim() for ax in fig.axes[:2]] == [(0.0, 2.0), (0.0, 2.0)]
    # At true scale the strips are as wide as the speed panel: a strip of the wrong height would be narrower
    for ax in fig.axes[:2]:
        assert ax.get_position().width == pytest.approx(speed.get_position().width)
    # The tank wall at x_dam
    wall = [line for line in strips.get_lines() if list(line.get_ydata()) == [0, 1]]
    assert [list(line.get_xdata()) for line in wall] == [[runs[0].info.x_dam, runs[0].info.x_dam]]
    title = [t.get_text() for t in strips.get_legend().get_texts()]
    assert title == ["central, μ₀ = 55 Pa s · ▲ front at h ≥ 0.1 m"]
    assert cbar.get_ylim() == (0.0, 24.0)
    # The liquid at the bottom moves at 4 m/s: its colour is 4/24 of the way up the ramp, in every strip
    for ax in fig.axes[:2]:
        np.testing.assert_allclose(np.asarray(ax.collections[0].get_array())[0, 0], pp.SPEED_CMAP(4.0 / 24.0)[:3])
    # The front mark of the first run at its front at 0.75 s
    marks = [line for line in strips.get_lines() if line.get_marker() == 6]
    np.testing.assert_allclose(marks[0].get_xdata(), [runs[0].front[3]])
    # One interval of 0.5 s has ended by 0.75 s: solid up to 0.5 s, the whole series faint
    solid = [line for line in speed.get_lines() if line.get_label() in {r.label for r in runs}]
    assert [line.get_label() for line in solid] == ["low, μ₀ = 20 Pa s", "central, μ₀ = 55 Pa s"]
    assert [line.get_color() for line in solid] == ramp_colours(2)
    assert [line.get_linestyle() for line in solid] == ["-", "-"]
    np.testing.assert_allclose(solid[1].get_xdata(), [0.0, 0.5])
    np.testing.assert_allclose(solid[1].get_ydata(), [16.0, 16.0])
    faint = [line for line in speed.get_lines() if line.get_alpha() == 0.25]
    np.testing.assert_allclose(faint[1].get_xdata(), [0.0, 0.5, 1.0, 1.5])
    # 9.75, 17.75, 25.75 and 29.75 m at 0, 0.5, 1 and 1.5 s
    np.testing.assert_allclose(faint[1].get_ydata(), [16.0, 16.0, 8.0, 8.0])
    # The darker run lies on the lighter one, with a thinner line
    assert solid[0].get_linewidth() > solid[1].get_linewidth()
    # The 35 mph across the panel and the cursor at 0.75 s
    across = [line for line in speed.get_lines() if list(line.get_xdata()) == [0, 1]]
    upright = [line for line in speed.get_lines() if list(line.get_ydata()) == [0, 1]]
    assert [list(line.get_ydata()) for line in across] == [[HISTORICAL_SPEED, HISTORICAL_SPEED]]
    assert [list(line.get_xdata()) for line in upright] == [[0.75, 0.75]]
    assert fig.texts[2].get_text() == "t =  0.75 s"
    # Even pixel sizes at 200 dpi, as yuv420p needs
    assert all(round(v * 200) % 2 == 0 for v in fig.get_size_inches())


def test_front_mark_is_the_front_at_that_time_also_after_it_went_back(tmp_path: Path) -> None:
    """At 1.5 s the layer has gone back from 31 to 30 m: the mark is at 29.75 m, not 30.75 m."""
    runs = read_runs([_case(tmp_path / "central")], 1.5)
    fig = draw_frame(runs, 6, Settings(t_max=1.5))
    (mark,) = [line for line in fig.axes[0].get_lines() if line.get_marker() == 6]
    np.testing.assert_allclose(mark.get_xdata(), [29.75])


def test_draw_frame_has_no_solid_speed_before_the_first_interval_ends(tmp_path: Path) -> None:
    runs = read_runs([_case(tmp_path / "central")], 1.5)
    fig = draw_frame(runs, 1, Settings(t_max=1.5))  # 0.25 s
    assert not [line for line in fig.axes[2].get_lines() if line.get_label() == runs[0].label]


def test_draw_frame_shows_an_interval_solid_at_its_end(tmp_path: Path) -> None:
    runs = read_runs([_case(tmp_path / "central")], 1.5)
    fig = draw_frame(runs, 2, Settings(t_max=1.5))  # 0.5 s
    (solid,) = [line for line in fig.axes[2].get_lines() if line.get_label() == runs[0].label]
    np.testing.assert_allclose(solid.get_xdata(), [0.0, 0.5])


def test_speed_steps_hold_each_mean_over_its_interval(tmp_path: Path) -> None:
    """Fronts 9.75, 17.75 and 19.75 m at 0, 0.5 and 1 s: 16 m/s over 0-0.5 s, then 4 m/s, not the other way."""
    runs = read_runs([_case(tmp_path / "central", reach={"0.5": 18.0, "1": 20.0})], 1.0)
    fig = draw_frame(runs, 2, Settings(t_max=1.0))  # 1 s: both intervals have ended
    lines = [line for line in fig.axes[2].get_lines() if line.get_alpha() == 0.25 or line.get_label() == runs[0].label]
    assert len(lines) == 2
    for line in lines:
        np.testing.assert_allclose(line.get_path().vertices, [[0.0, 16.0], [0.5, 16.0], [0.5, 4.0], [1.0, 4.0],
                                                              [1.0, 4.0]])


def test_front_mark_only_inside_the_strip(tmp_path: Path) -> None:
    """At 0.5 s the front is at 17.75 m: marked with 18 m of strip, not with 17 m (it would lie on the colour bar)."""
    runs = read_runs([_case(tmp_path / "central")], 1.0)
    for x_max, marks in ((18.0, [[17.75]]), (17.0, [])):
        fig = draw_frame(runs, 2, Settings(x_max=x_max, t_max=1.0))
        drawn = [line for line in fig.axes[0].get_lines() if line.get_marker() == 6]
        assert [list(line.get_xdata()) for line in drawn] == marks
        assert all(not line.get_clip_on() for line in drawn)


def test_runs_of_one_viscosity_are_told_apart_by_dashes(tmp_path: Path) -> None:
    """A rerun next to its run: the same colour, the second dashed, in the speed panel and the strip title."""
    runs = read_runs([_case(tmp_path / "central"), _case(tmp_path / "twin")], 1.0)
    fig = draw_frame(runs, 4, Settings(t_max=1.0))
    solid = [line for line in fig.axes[3].get_lines() if line.get_label() in {r.label for r in runs}]
    faint = [line for line in fig.axes[3].get_lines() if line.get_alpha() == 0.25]
    for lines in (solid, faint):
        assert len({line.get_color() for line in lines}) == 1
        assert [line.get_linestyle() for line in lines] == ["-", "--"]
    swatches = [ax.get_legend().legend_handles[0] for ax in fig.axes[:2]]
    assert [line.get_linestyle() for line in swatches] == ["-", "--"]


def test_frames_are_byte_identical(tmp_path: Path) -> None:
    runs = read_runs([_case(tmp_path / "central")], 1.5)
    out = []
    for _ in range(2):
        buf = io.BytesIO()
        draw_frame(runs, 4, Settings(t_max=1.5)).savefig(buf, format="png", dpi=50)
        out.append(buf.getvalue())
    assert out[0] == out[1]


def test_describe_names_the_geometry(tmp_path: Path) -> None:
    wedge = read_runs([_case(tmp_path / "wedge", wedge=True)], 1.0)
    slice_ = read_runs([_case(tmp_path / "slice")], 1.0)
    assert collapse.describe(wedge)[1].startswith("axisymmetric wedge, x is the distance from the tank axis")
    assert collapse.describe(slice_)[1].startswith("planar slice")


def test_main_renders_every_frame_and_encodes_each_speed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                                                          capsys: pytest.CaptureFixture) -> None:
    calls: list = []

    def mp4(ffmpeg, frames_dir, fps, hold, out, **kwargs):
        calls.append(("mp4", out.name, fps, kwargs))
        out.write_bytes(b"x")

    def gif(ffmpeg, frames_dir, fps, gif_fps, width, hold, out, **kwargs):
        calls.append(("gif", out.name, fps, gif_fps, kwargs))
        out.write_bytes(b"x")

    monkeypatch.setattr(collapse.shutil, "which", lambda name: "/usr/bin/ffmpeg")
    monkeypatch.setattr(collapse, "encode_mp4", mp4)
    monkeypatch.setattr(collapse, "encode_gif", gif)
    out = tmp_path / "out"
    cases = [str(_case(tmp_path / "central")), str(_case(tmp_path / "low", variant="low"))]
    assert collapse.main([*cases, "--out", str(out), "--t-max", "1", "--speed", "1", "--speed", "0.5",
                          "--dpi", "40", "--jobs", "2"]) == 0
    assert sorted(p.name for p in (out / "frames").iterdir()) == [f"frame_{k:05d}.png" for k in range(5)]
    # The mp4s padded to even sizes, the GIF from the first frame to the last
    pad = {"pad_colour": pp.SURFACE}
    assert calls == [("mp4", "collapse-1x.mp4", 4.0, pad), ("mp4", "collapse-0.5x.mp4", 2.0, pad),
                     ("gif", "collapse.gif", 4.0, 4.0, {"keep_ends": True})]
    assert "Rendering 5 frames (0-1 s, 2 runs)" in capsys.readouterr().out


def test_main_refuses_runs_with_other_times(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                                             capsys: pytest.CaptureFixture) -> None:
    monkeypatch.setattr(collapse.shutil, "which", lambda name: "/usr/bin/ffmpeg")
    other = _case(tmp_path / "other", reach={"0.5": 18.0, "1": 26.0})
    assert collapse.main([str(_case(tmp_path / "central")), str(other), "--out", str(tmp_path / "out")]) == 1
    assert "have not written the same times" in capsys.readouterr().err


def test_main_refuses_runs_without_every_window_time_before_drawing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                                                                    capsys: pytest.CaptureFixture) -> None:
    """Both written every 0.2 s: the same times, but not 0.5 s."""
    monkeypatch.setattr(collapse.shutil, "which", lambda name: "/usr/bin/ffmpeg")
    reach = {"0.2": 13.0, "0.4": 16.0, "0.6": 19.0, "0.8": 20.0, "1": 20.0}
    cases = [str(_case(tmp_path / name, reach=reach)) for name in ("central", "twin")]
    assert collapse.main([*cases, "--out", str(tmp_path / "out"), "--t-max", "1"]) == 1
    assert "no written time at 0.5 s" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("option", ["--speed", "--t-max", "--x-max", "--speed-max", "--dpi", "--gif-fps"])
@pytest.mark.parametrize("value", ["0", "-1", "nan", "inf"])
def test_parse_args_refuses_values_that_are_not_positive(option: str, value: str) -> None:
    with pytest.raises(SystemExit):
        collapse.parse_args(["case", option, value])


@pytest.mark.parametrize(("option", "value"), [("--gif-width", "0"), ("--gif-width", "-1"), ("--gif-width", "1.5"),
                                               ("--gif-width", "nan"), ("--jobs", "0"), ("--jobs", "-2"),
                                               ("--jobs", "2.5"), ("--hold", "-1"), ("--hold", "nan"),
                                               ("--hold", "inf")])
def test_parse_args_refuses_sizes_jobs_and_holds_out_of_range(option: str, value: str) -> None:
    with pytest.raises(SystemExit):
        collapse.parse_args(["case", option, value])


def test_parse_args_accept_no_hold() -> None:
    args = collapse.parse_args(["case", "--hold", "0", "--gif-width", "480", "--jobs", "1"])
    assert (args.hold, args.gif_width, args.jobs) == (0.0, 480, 1)


def _numbered_frames(path: Path, n: int, size: tuple[int, int]) -> Path:
    """Frames of one grey level each, 0, 20, 40, ..., to tell them apart in an encoding."""
    from PIL import Image

    path.mkdir()
    for k in range(n):
        Image.new("RGB", size, (20 * k,) * 3).save(path / (FRAME_PATTERN % k))
    return path


@pytest.mark.skipif(shutil.which("ffmpeg") is None, reason="needs ffmpeg")
def test_gif_keeps_the_first_and_the_last_frame_and_the_length(tmp_path: Path) -> None:
    """13 frames at 8 fps (0-1.5 s) to a GIF of 2 fps, the last held 0.75 s: frames 0, 4, 8, 12, 12.

    As the clip, 50 to 12.5 fps: decimated first, the GIF would start at frame 1; held after decimating, it would
    last one GIF frame longer than the 2.375 s of the mp4.
    """
    from PIL import Image

    frames = _numbered_frames(tmp_path / "frames", 13, (32, 16))
    encode_gif(shutil.which("ffmpeg"), frames, 8.0, 2.0, 32, 0.75, tmp_path / "out.gif", keep_ends=True)
    with Image.open(tmp_path / "out.gif") as gif:
        greys = []
        for i in range(gif.n_frames):
            gif.seek(i)
            greys.append(round(np.asarray(gif.convert("L"), dtype=float).mean() / 20.0))
    assert greys == [0, 4, 8, 12, 12]


@pytest.mark.skipif(shutil.which("ffmpeg") is None or shutil.which("ffprobe") is None, reason="needs ffmpeg")
def test_mp4_pads_odd_frames_to_even_sizes(tmp_path: Path) -> None:
    frames = _numbered_frames(tmp_path / "frames", 3, (33, 17))
    encode_mp4(shutil.which("ffmpeg"), frames, 4.0, 0.0, tmp_path / "out.mp4", pad_colour=pp.SURFACE)
    probe = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries", "stream=width,height",
                            "-of", "csv=p=0", str(tmp_path / "out.mp4")], check=True, capture_output=True, text=True)
    assert probe.stdout.strip() == "34,18"
