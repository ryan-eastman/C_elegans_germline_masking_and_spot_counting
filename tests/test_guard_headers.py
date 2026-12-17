"""The header rules of germquant.input_guard: stitched overview scans and multi-position files.

Background: on 2026-11-17 a lab batch stalled for 13.5 hours on a stitched 10x overview, an .nd2
with one plane of 36992 x 39440 pixels whose name matched none of io.exclude_patterns. These tests
pin the fix:

* the rule on headers (dicts only): the two incident headers are overview scans, a z-stack, a
  camera plane and a multi-position file are not, the bound is 20 megapixels, and a thin or odd
  header never matches and never raises;
* the recipes the rule acts on: every shipped 3D recipe, and none that sets io.planar, a
  projection or labels from files;
* process_image refuses an overview between the header read and the pixel read, before any model,
  and otherwise makes exactly the reader calls it always has;
* `germquant run` prints "REFUSED: ..." and returns 2; `run --t` refuses each timepoint;
* `germquant batch` leaves overviews out before the loop, prints and records them, and a batch that
  meets none prints and writes what it did before; a folder of overviews only says so;
* batch.screen_headers opens each .nd2 once and never another format;
* a multi-position .nd2 is read as before, with a warning and a record;
* workflow/Snakefile filters its index list and never its file list, and screens only where the
  index list is asked for, once per process.

No real image, no GPU and no large array: headers are dicts, and a reader that would load pixels
raises.
"""
from __future__ import annotations

import functools
import json
import logging
import os
import pickle
import subprocess
import sys
from pathlib import Path
from types import MappingProxyType, SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import test_end_to_end as e2e

from germquant import batch, cli, input_guard, pipeline, planar, provenance, recipe_keys
from germquant.config import load_config
from germquant.input_guard import InputRefused
from germquant.io import UnsupportedImageError
from germquant.io.formats import image_stem

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "config.yaml"
GENERIC_2D = ROOT / "config" / "profiles" / "generic_2d.yaml"
NAME = "20251105_n2_nohs_HERM_001.nd2"
LABELS_TEMPLATE = "{image_dir}/{image_stem}_masks.tif"


def _header(**sizes) -> dict:
    """A header dict as the readers return it, with these sizes (the rule reads nothing else)."""
    return {"sizes": dict(sizes), "spacing": (1.0, 0.65, 0.65), "spacing_ok": True,
            "channel_names": ["405"], "dtype": "uint16", "is_2d": "Z" not in sizes}


# the three files of the incident, as the nd2 package reports them (an axis of length 1 is left out)
HEADER_A = _header(Y=36992, X=39440)                    # the 10x overview that stalled the batch
HEADER_B = _header(Y=36992, X=36992)                    # the second overview, in another folder
HEADER_C = _header(P=13, Z=89, C=4, Y=2720, X=2720)     # 13 stage positions in one file
NORMAL = _header(Z=76, C=4, Y=2720, X=2720)             # a gonad z-stack of the lab's camera
REASON_A = "overview_scan: one plane of 36992 x 39440 pixels (1459 megapixels), not a z-stack"
REASON_B = "overview_scan: one plane of 36992 x 36992 pixels (1368 megapixels), not a z-stack"
# tests/test_end_to_end.py's six-key header: the thinnest one the suite feeds process_image
E2E_HEADER = {"sizes": {"C": 3, "Z": 20, "Y": 64, "X": 160}, "spacing": e2e.SPACING,
              "spacing_ok": True, "channel_names": e2e.CHANNELS, "dtype": "float32", "is_2d": False}


class _Stop(Exception):
    """Raised by a fake reader: the test has seen the call it is about, and the run ends there."""


@pytest.fixture(autouse=True)
def _clean_environment(monkeypatch):
    """A developer shell that exports one of these must not change an outcome here."""
    for var in ("GERMQUANT_CPU_RETRY_MAX_TILES", "GERMQUANT_DEVICE"):
        monkeypatch.delenv(var, raising=False)


def _study(tmp_path: Path, base: Path = CONFIG, name: str = "study.yaml", extra=()) -> Path:
    """A study profile outside the repository: ``base`` with the classical segmenter (no model)."""
    lines = [f"extends: {base.as_posix()}", "segmentation:", "  nuclei:",
             "    method: classical", *extra]
    study = tmp_path / name
    study.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return study


def _with(key: str, value):
    """config.yaml with one key set (the hash moves, which no test here reads)."""
    cfg = load_config(CONFIG)
    cfg.set(key, value)
    return cfg


# --------------------------------------------------------------------------------------------------
# Rule O on headers
# --------------------------------------------------------------------------------------------------

def test_the_incident_headers_are_overview_scans():
    assert input_guard.OVERVIEW_MIN_PLANE_PX == 20_000_000
    assert input_guard.overview_reason(HEADER_A) == REASON_A
    assert input_guard.overview_reason(HEADER_B) == REASON_B
    # what bioio reports for the same file: every axis written out, Z as 1
    assert input_guard.overview_reason(_header(T=1, C=1, Z=1, Y=36992, X=39440)) == REASON_A
    # numpy integers are whole numbers too
    numpy_sizes = {"sizes": {"Y": np.int64(36992), "X": np.int32(39440)}}
    assert input_guard.overview_reason(numpy_sizes) == REASON_A
    for reason in (REASON_A, REASON_B):
        assert reason.startswith("overview_scan: ") and reason.endswith(", not a z-stack")


@pytest.mark.parametrize("sizes", [
    {"Z": 76, "C": 4, "Y": 2720, "X": 2720},             # a normal stack: 76, 95 and 66 planes
    {"Z": 95, "C": 4, "Y": 2720, "X": 2720},
    {"Z": 66, "C": 4, "Y": 2720, "X": 2720},
    {"P": 13, "Z": 89, "C": 4, "Y": 2720, "X": 2720},    # file C: many positions, each a stack
    {"T": 25, "Z": 20, "C": 3, "Y": 80, "X": 320},       # a time series of stacks
    {"C": 3, "Z": 1, "Y": 60, "X": 200},                 # the fence's single plane
    {"C": 3, "Y": 2720, "X": 2720},                      # one camera plane, 7.4 megapixels
    {"Z": 5, "Y": 36992, "X": 39440},                    # a stitched scan WITH a z axis: the limit
])
def test_stacks_and_camera_planes_are_not_overview_scans(sizes):
    assert input_guard.overview_reason(_header(**sizes)) is None


@pytest.mark.parametrize("y, x, megapixels", [
    (4096, 4096, None),          # 16.8 megapixels: a large camera frame passes
    (4000, 4999, None),          # 19,996,000 pixels: just under the bound
    (4000, 5000, 20),            # 20,000,000 pixels: the bound itself is refused
    (5000, 4000, 20),
    (5440, 5440, 30),            # a 2 x 2 stitch of the lab frame
    (36992, 39440, 1459),
    (36992, 36992, 1368),
])
def test_the_bound_is_20_megapixels_of_one_plane(y, x, megapixels):
    reason = input_guard.overview_reason(_header(Y=y, X=x))
    if megapixels is None:
        assert reason is None
    else:
        plane = f"one plane of {y} x {x} pixels ({megapixels} megapixels)"
        assert reason == f"overview_scan: {plane}, not a z-stack"
    # the same plane with a z axis of more than one plane is a stack, whatever its size
    assert input_guard.overview_reason(_header(Z=2, Y=y, X=x)) is None


THIN = [
    {}, None, [], "sizes", 7,
    {"sizes": {}}, {"sizes": None}, {"sizes": [36992, 39440]}, {"sizes": "YX"},
    {"sizes": {"Y": 36992}},                             # no X
    {"sizes": {"X": 39440}},                             # no Y
    {"sizes": {"Y": None, "X": 39440}},
    {"sizes": {"Y": 36992, "X": None}},
    {"sizes": {"Y": "36992", "X": "39440"}},             # text, even text that reads as a number
    {"sizes": {"Y": "tall", "X": "wide"}},
    {"sizes": {"Y": 36992, "X": -1}},                    # the nd2 package's X for a missing width
    {"sizes": {"Y": 0, "X": 39440}},
    {"sizes": {"Y": 36992.0, "X": 39440.0}},             # a float is not a whole number here
    {"sizes": {"Y": 36992.5, "X": 39440}},
    {"sizes": {"Y": True, "X": 39440}},
    {"sizes": {"Z": "one", "Y": 36992, "X": 39440}},     # a Z that is no number: not one plane
    {"sizes": {"Z": float("nan"), "Y": 36992, "X": 39440}},
    {"sizes": {"Z": float("inf"), "Y": 36992, "X": 39440}},
    E2E_HEADER,
]


@pytest.mark.parametrize("meta", THIN, ids=[f"thin{i}" for i in range(len(THIN))])
def test_a_thin_or_odd_header_never_matches_and_never_raises(meta):
    assert input_guard.overview_reason(meta) is None
    assert input_guard.positions(meta) == 1
    check = input_guard.header_check(load_config(CONFIG), "odd.nd2")
    assert check is not None and check(meta) is None        # the armed check lets it through


def test_positions_is_the_p_of_the_sizes():
    assert input_guard.positions(HEADER_C) == 13
    assert input_guard.overview_reason(HEADER_C) is None
    assert input_guard.positions({"sizes": MappingProxyType({"P": 2, "Y": 8, "X": 8})}) == 2
    assert input_guard.positions({"sizes": {"P": np.int64(13)}}) == 13
    for odd in (1, 0, -3, "13", 2.5, True, None, [13]):
        assert input_guard.positions({"sizes": {"P": odd, "Z": 5, "Y": 8, "X": 8}}) == 1, odd
    assert input_guard.positions(NORMAL) == 1


@pytest.mark.parametrize("sizes", [
    {"Z": 76, "C": 4, "Y": 2720, "X": 2720}, {"C": 3, "Y": 2720, "X": 2720},
    {"Y": 36992, "X": 39440}, {"T": 1, "C": 1, "Z": 1, "Y": 60, "X": 200},
    {"T": 5, "C": 2, "Z": 1, "Y": 512, "X": 512}, {"T": 5, "Z": 30, "Y": 512, "X": 512},
    {"P": 13, "Z": 89, "C": 4, "Y": 2720, "X": 2720}, {"P": 3, "Y": 100, "X": 100},
    {"Z": 2, "Y": 8, "X": 8}, {"Z": None, "Y": 8, "X": 8}, {},
])
def test_one_plane_agrees_with_planar_one_plane_header(sizes):
    """nd2-style sizes (no Z axis for one plane) and bioio-style sizes (Z written as 1)."""
    meta = {"sizes": sizes}
    assert input_guard.one_plane(meta) is planar.one_plane_header(meta)


def test_one_plane_of_no_header():
    for meta in (None, {}, {"sizes": None}):
        assert input_guard.one_plane(meta) is planar.one_plane_header(meta) is False


# --------------------------------------------------------------------------------------------------
# The recipes the rule acts on
# --------------------------------------------------------------------------------------------------

RULE_ON = [
    "config/config.yaml", "config/config_ccw77.yaml", "config/config_n2dryice.yaml",
    "config/profiles/rad51_foci.yaml", "config/profiles/segmentation_only.yaml",
    "config/profiles/n2_sc.yaml", "config/profiles/live_syp2.yaml",
    "config/profiles/bench_log_tuned.yaml", "config/profiles/bench_spotmax_tuned.yaml",
    "config/profiles/ccw77_partition.yaml", "config/profiles/generic.yaml",
    "config/profiles/spotmax_8666f07.yaml",
    "packs/cultured_cells/config/profiles/nuclei_foci_3d.yaml",
    "tests/fixtures/packs/test_pack/config/profiles/basic.yaml",
]
RULE_OFF = [
    "config/profiles/generic_2d.yaml",                              # io.planar auto
    "packs/cultured_cells/config/profiles/nuclei_foci.yaml",        # project max
    "packs/budding_yeast/config/profiles/cells_spots.yaml",         # project plane
]


@pytest.mark.parametrize("rel", RULE_ON)
def test_the_rule_is_on_for_the_shipped_3d_recipes(rel):
    cfg = load_config(ROOT / rel)
    assert input_guard.overview_rule_applies(cfg) is True
    check = input_guard.header_check(cfg, Path("some folder") / "slide_overview.nd2")
    assert callable(check) and check(NORMAL) is None and check(HEADER_C) is None
    with pytest.raises(InputRefused, match="slide_overview.nd2 looks like a stitched overview"):
        check(HEADER_A)


@pytest.mark.parametrize("rel", RULE_OFF)
def test_the_rule_is_off_for_recipes_that_take_one_plane_as_a_2d_image(rel):
    cfg = load_config(ROOT / rel)
    assert input_guard.overview_rule_applies(cfg) is False
    assert input_guard.header_check(cfg, "slide_overview.nd2") is None


@pytest.mark.parametrize("key, value, applies", [
    ("io.planar", None, True), ("io.planar", False, True),
    ("io.planar", True, False), ("io.planar", "auto", False),
    ("io.planar", "false", False),        # a quoted false is text: malformed, refused elsewhere
    ("io.planar", 0, False),              # malformed as well
    ("segmentation.nuclei.project", "none", True), ("segmentation.nuclei.project", "None", True),
    ("segmentation.nuclei.project", None, True), ("segmentation.nuclei.project", False, True),
    ("segmentation.nuclei.project", "max", False), ("segmentation.nuclei.project", "MEAN", False),
    ("segmentation.nuclei.project", "plane", False),
    ("segmentation.nuclei.labels_from", None, True),
    ("segmentation.nuclei.labels_from", LABELS_TEMPLATE, False),    # a labels run segments nothing
    ("segmentation.nuclei.method", "classical", True),              # the method plays no part
    ("segmentation.nuclei.method", "cellpose", True),
])
def test_recipe_scope_follows_three_existing_keys(key, value, applies):
    cfg = _with(key, value)
    assert input_guard.overview_rule_applies(cfg) is applies
    assert (input_guard.header_check(cfg, "x.nd2") is not None) is applies


def test_a_malformed_planar_key_is_left_to_the_recipe_check():
    cfg = _with("io.planar", "false")
    assert input_guard.overview_rule_applies(cfg) is False
    assert any("io.planar" in p for p in recipe_keys.problems(cfg))      # refused there, as before
    # and a recipe the rule cannot read at all is left alone, never refused
    assert input_guard.overview_rule_applies(None) is False
    assert input_guard.overview_rule_applies(SimpleNamespace(get=lambda *a: 1 / 0)) is False


# --------------------------------------------------------------------------------------------------
# The texts and the exception
# --------------------------------------------------------------------------------------------------

def test_the_refusal_says_what_was_seen_and_what_to_do():
    text = input_guard.refusal_message("slide_overview.nd2", REASON_A)
    assert text == (
        "slide_overview.nd2 looks like a stitched overview scan, not a z-stack: one plane of 36992 "
        "x 39440 pixels (1459 megapixels). This recipe analyses z-stacks, and a single plane of 20 "
        "megapixels or more is taken for a stitched scan. No pixel was read. Give the z-stack "
        "files of the individual fields instead. If this is one large 2D image that should be "
        "analysed, use a recipe that sets io.planar, for example --profile generic_2d "
        "(docs/PLANAR.md).")
    note = input_guard.multi_position_note("multi.nd2", 13)
    assert note == (
        "multi.nd2 holds 13 stage positions (P = 13). germquant reads one position per file: only "
        "the first is analysed, under this file's name, and the other 12 are not. Split the file "
        "into one file per position and run those.")
    assert "the other one is not" in input_guard.multi_position_note("two.nd2", 2)
    # packs analyse cells and yeast, and nothing claims that the file could never be analysed
    for said in (text, note, REASON_A):
        assert "cannot" not in said and "gonad" not in said
        assert said.isascii()


def test_input_refused_is_an_unsupported_image_error_with_a_kind():
    err = InputRefused("refused", "overview_scan")
    assert isinstance(err, UnsupportedImageError) and isinstance(err, ValueError)
    assert str(err) == "refused" and err.kind == "overview_scan"
    back = pickle.loads(pickle.dumps(err))          # a run in a worker process hands it back whole
    assert type(back) is InputRefused and str(back) == "refused" and back.kind == "overview_scan"


def test_importing_the_guard_loads_no_reader_and_no_torch():
    heavy = ("torch", "dask", "nd2", "bioio", "cellpose")
    code = (f"import sys, germquant.input_guard as g; "
            f"print(sorted(m for m in {heavy!r} if m in sys.modules)); "
            f"print(g.OVERVIEW_MIN_PLANE_PX)")
    env = dict(os.environ)
    old = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(ROOT / "src") + (os.pathsep + old if old else "")
    r = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True, env=env,
                       timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.split() == ["[]", "20000000"]


def test_nd2_sizes_reads_the_sizes_and_nothing_else(monkeypatch, tmp_path):
    events = []
    sizes = {"T": 5, "P": 13, "Z": 89, "C": 4, "Y": 2720, "X": 2720}

    class FakeFile:
        def __init__(self, path):
            events.append(("open", path))

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            events.append(("close",))
            return False

        @property
        def sizes(self):
            events.append(("sizes",))
            return MappingProxyType(sizes)

        def __getattr__(self, name):             # the voxel size, the channels, a frame record ...
            raise AssertionError(f"the screen read {name}")

    path = Path("a folder") / "series.nd2"
    with monkeypatch.context() as mp:
        mp.setitem(sys.modules, "nd2", SimpleNamespace(ND2File=FakeFile))
        got = input_guard.nd2_sizes(path)
    assert got == {"sizes": sizes} and type(got["sizes"]) is dict
    assert events == [("open", str(path)), ("sizes",), ("close",)]
    # the real package on a file it cannot open: the error is passed on (the screen keeps the file)
    empty = tmp_path / "empty.nd2"
    empty.write_bytes(b"")
    with pytest.raises(OSError):
        input_guard.nd2_sizes(empty)


# --------------------------------------------------------------------------------------------------
# pipeline._read_input and process_image
# --------------------------------------------------------------------------------------------------

def test_read_input_runs_the_check_between_the_header_and_the_pixels(monkeypatch):
    order = []
    meta, stack = {"sizes": {"Z": 5, "Y": 8, "X": 8}}, object()

    def said(what, result):
        return lambda path, **kw: order.append((what, kw)) or result

    def check(m):
        order.append(("check", m))

    monkeypatch.setattr(pipeline, "read_nd2_metadata", said("meta", meta))
    monkeypatch.setattr(pipeline, "read_stack", said("stack", stack))
    # without check: the old tuple from the old two calls
    assert pipeline._read_input(Path("g.nd2"), xy_stride=1, z_range=None) == (meta, stack)
    assert order == [("meta", {}), ("stack", {"xy_stride": 1, "z_range": None})]
    # with check: the same two calls with the same keywords, and the check in between
    order.clear()
    got = pipeline._read_input(Path("g.nd2"), xy_stride=2, z_range=(1, 5), t=3, check=check)
    assert got == (meta, stack)
    assert order == [("meta", {"t": 3}), ("check", meta),
                     ("stack", {"xy_stride": 2, "z_range": (1, 5), "t": 3})]
    # a check that raises: the pixels are never asked for
    order.clear()

    def refuse(m):
        raise InputRefused("no", "overview_scan")

    with pytest.raises(InputRefused):
        pipeline._read_input(Path("g.nd2"), xy_stride=1, z_range=None, check=refuse)
    assert order == [("meta", {})]
    # the other formats: the same shape through read_image_metadata and read_image
    order.clear()
    monkeypatch.setattr(pipeline, "read_image_metadata", said("meta", meta))
    monkeypatch.setattr(pipeline, "read_image", said("image", stack))
    got = pipeline._read_input(Path("g.ome.tif"), xy_stride=1, z_range=None, check=check)
    assert got == (meta, stack)
    assert order == [("meta", {}), ("check", meta), ("image", {"xy_stride": 1, "z_range": None})]
    # read_fn replaces both readers, and the check is not part of that path
    order.clear()
    got = pipeline._read_input(Path("g.nd2"), xy_stride=1, z_range=None, check=check,
                               read_fn=lambda path, **kw: ("m", "s"))
    assert got == ("m", "s") and order == []


def _recording_reader(monkeypatch, meta: dict) -> list:
    """The .nd2 reader seam with a record of the keywords the pipeline passed; the pixel read ends
    the run."""
    calls = []

    def fake_meta(path, **kw):
        calls.append(("meta", kw))
        return meta

    def fake_stack(path, **kw):
        calls.append(("stack", kw))
        raise _Stop

    monkeypatch.setattr(pipeline, "read_nd2_metadata", fake_meta)
    monkeypatch.setattr(pipeline, "read_stack", fake_stack)
    return calls


def test_the_default_read_is_todays_with_the_guard_armed(tmp_path, monkeypatch):
    """The pins of tests/test_timelapse_reader.py (the reader calls of a fixed image and of a
    timepoint), repeated under config.yaml as shipped, where the rule is on and process_image
    passes its check."""
    cfg = load_config(CONFIG)
    assert input_guard.overview_rule_applies(cfg)
    for header in (NORMAL, HEADER_C, E2E_HEADER):
        calls = _recording_reader(monkeypatch, header)
        with pytest.raises(_Stop):
            pipeline.process_image(NAME, cfg, tmp_path / "fixed", prov=None)
        assert calls == [("meta", {}), ("stack", {"xy_stride": 1, "z_range": None})]
        calls.clear()
        with pytest.raises(_Stop):
            pipeline.process_image(NAME, cfg, tmp_path / "t3", prov=None, t=3)
        assert calls == [("meta", {"t": 3}), ("stack", {"xy_stride": 1, "z_range": None, "t": 3})]
        calls.clear()
        with pytest.raises(_Stop):
            pipeline.process_image(NAME, cfg, tmp_path / "cut", prov=None, xy_stride=4,
                                   z_range=(2, 9))
        assert calls == [("meta", {}), ("stack", {"xy_stride": 4, "z_range": (2, 9)})]


def _spy_read_input(monkeypatch) -> list:
    seen = []

    def spy(path, **kw):
        seen.append(kw)
        raise _Stop

    monkeypatch.setattr(pipeline, "_read_input", spy)
    return seen


def test_process_image_passes_the_check_only_when_the_rule_can_act(tmp_path, monkeypatch):
    seen = _spy_read_input(monkeypatch)
    today = {"xy_stride": 1, "z_range": None, "t": None}
    # a 3D recipe: today's keywords plus the check
    with pytest.raises(_Stop):
        pipeline.process_image(NAME, load_config(CONFIG), tmp_path / "a", prov=None)
    kw = seen.pop()
    assert set(kw) == set(today) | {"check"} and callable(kw.pop("check")) and kw == today
    # recipes the rule cannot act on: today's call exactly, no new keyword
    for cfg in (load_config(GENERIC_2D), _with("segmentation.nuclei.project", "max"),
                _with("segmentation.nuclei.labels_from", LABELS_TEMPLATE)):
        with pytest.raises(_Stop):
            pipeline.process_image(NAME, cfg, tmp_path / "b", prov=None)
        assert seen.pop() == today
    # the read_fn path (the pack golden runner) is never checked

    def read_fn(path, **kw):
        raise AssertionError("the spy stands in for the reader")

    with pytest.raises(_Stop):
        pipeline.process_image(NAME, load_config(CONFIG), tmp_path / "c", prov=None,
                               read_fn=read_fn)
    assert seen.pop() == {**today, "read_fn": read_fn}
    assert seen == []


def _no_pixels(*a, **k):
    raise AssertionError("a pixel was read")


def _no_model(*a, **k):
    raise AssertionError("a model was resolved")


def _header_only_reader(monkeypatch, meta: dict, bioio: bool = False) -> None:
    """The reader seam answers with ``meta``; a pixel read, a model lookup and a segmenter call
    all fail the test."""
    if bioio:
        monkeypatch.setattr(pipeline, "read_image_metadata", lambda path, **kw: meta)
        monkeypatch.setattr(pipeline, "read_image", _no_pixels)
    else:
        monkeypatch.setattr(pipeline, "read_nd2_metadata", lambda path, **kw: meta)
        monkeypatch.setattr(pipeline, "read_stack", _no_pixels)
    monkeypatch.setattr(pipeline, "resolve_model_path", _no_model)
    monkeypatch.setattr(pipeline, "segment_nuclei", _no_pixels)


@pytest.mark.parametrize("header, reason", [(HEADER_A, REASON_A), (HEADER_B, REASON_B)])
def test_process_image_refuses_an_overview_before_any_pixel_and_any_model(tmp_path, monkeypatch,
                                                                         header, reason):
    _header_only_reader(monkeypatch, header)
    cfg = load_config(CONFIG)                    # as shipped: method auto and the lab's model name
    out = tmp_path / "out"
    with pytest.raises(InputRefused, match="stitched overview scan") as err:
        pipeline.process_image(Path("slides") / "slide_overview.nd2", cfg, out, prov=None)
    e = err.value
    assert isinstance(e, UnsupportedImageError) and isinstance(e, ValueError)
    assert e.kind == "overview_scan"
    assert str(e) == input_guard.refusal_message("slide_overview.nd2", reason)
    assert "No pixel was read" in str(e)
    assert out.is_dir() and not list(out.iterdir())      # the folder is made before the read
    # one timepoint of such a file is refused the same way
    with pytest.raises(InputRefused, match="stitched overview scan"):
        pipeline.process_image("slide_overview.nd2", cfg, out, prov=None, t=0)
    assert not list(out.iterdir())


def test_process_image_refuses_an_overview_tiff_through_the_bioio_branch(tmp_path, monkeypatch):
    _header_only_reader(monkeypatch, _header(T=1, C=1, Z=1, Y=36992, X=39440), bioio=True)
    out = tmp_path / "out"
    with pytest.raises(InputRefused, match="x.ome.tif looks like a stitched overview") as err:
        pipeline.process_image("x.ome.tif", load_config(CONFIG), out, prov=None)
    assert "(1459 megapixels)" in str(err.value) and not list(out.iterdir())


def test_a_recipe_for_2d_images_reads_the_same_large_plane(tmp_path, monkeypatch):
    """generic_2d (io.planar auto) takes one plane as a 2D image: the rule is off, so the pixel
    read is reached as before (here it ends the run)."""
    calls = _recording_reader(monkeypatch, HEADER_A)
    with pytest.raises(_Stop):
        pipeline.process_image("big_tissue_section.nd2", load_config(GENERIC_2D), tmp_path / "out",
                               prov=None)
    assert calls == [("meta", {}), ("stack", {"xy_stride": 1, "z_range": None})]


# --------------------------------------------------------------------------------------------------
# germquant run
# --------------------------------------------------------------------------------------------------

def test_germquant_run_says_refused_and_returns_2(tmp_path, monkeypatch, capsys):
    _header_only_reader(monkeypatch, HEADER_A)
    out = tmp_path / "out"
    rc = cli.main(["run", "slide_overview.nd2", "--config", str(CONFIG), "--out", str(out)])
    captured = capsys.readouterr()
    assert rc == 2
    refused = [line for line in captured.err.splitlines() if line.startswith("REFUSED: ")]
    assert refused == ["REFUSED: " + input_guard.refusal_message("slide_overview.nd2", REASON_A)]
    assert captured.err.startswith("REFUSED: ")
    assert "Traceback" not in captured.err and "Traceback" not in captured.out
    assert not list(out.iterdir())


def test_germquant_run_catches_no_other_error(tmp_path, monkeypatch):
    def gone(path, **kw):
        raise OSError("the share went away")

    monkeypatch.setattr(pipeline, "read_nd2_metadata", gone)
    monkeypatch.setattr(pipeline, "read_stack", _no_pixels)
    args = ["run", "g.nd2", "--config", str(CONFIG), "--out", str(tmp_path / "out")]
    with pytest.raises(OSError, match="the share went away"):
        cli.main(args)

    def series(path, **kw):
        raise UnsupportedImageError("g.nd2 is a time-lapse")

    monkeypatch.setattr(pipeline, "read_nd2_metadata", series)
    with pytest.raises(UnsupportedImageError, match="is a time-lapse") as err:
        cli.main(args)
    assert not isinstance(err.value, InputRefused)


def test_run_t_on_an_overview_refuses_each_timepoint(tmp_path, monkeypatch, capsys):
    """`germquant run --t` has no refusal of its own for an overview (cli._series_refusal is
    unchanged): each requested timepoint goes through the same check and is recorded as failed in
    the series record."""
    header = {**_header(T=2, Y=36992, X=39440), "n_timepoints": 2, "period_s": 300.0,
              "t_seconds": [0.0, 300.0]}
    monkeypatch.setattr(pipeline, "read_nd2_metadata", lambda path, **kw: header)
    monkeypatch.setattr(pipeline, "read_stack", _no_pixels)
    monkeypatch.setattr(pipeline, "segment_nuclei", _no_pixels)
    out = tmp_path / "series"
    rc = cli.main(["run", "slide_overview.nd2", "--config", str(_study(tmp_path)), "--out",
                   str(out), "--t", "all"])
    assert rc == 1                                       # no timepoint finished
    (record_path,) = out.glob("*__series.json")
    record = json.loads(record_path.read_text(encoding="utf-8"))
    assert [e["status"] for e in record["timepoints"]] == ["failed", "failed"]
    refusal = input_guard.refusal_message("slide_overview.nd2", REASON_A)
    want = "EXCEPTION:InputRefused: " + refusal
    assert [e["qc_flags"] for e in record["timepoints"]] == [[want], [want]]
    printed = capsys.readouterr().out
    assert "t000 FAILED: EXCEPTION:InputRefused: slide_overview.nd2 looks like" in printed


# --------------------------------------------------------------------------------------------------
# germquant batch
# --------------------------------------------------------------------------------------------------

# a study folder of zero-byte stand-ins, and what the header of each says
TREE = {
    "a_HERM_001.nd2": NORMAL,
    "b_MALE_002.nd2": NORMAL,
    "multi.nd2": HEADER_C,
    "real_overview_stack.nd2": _header(Z=80, C=4, Y=2720, X=2720),    # a stack, whatever its name
    "s1_overview.nd2": HEADER_A,
    "s2_overview.nd2": HEADER_B,
    "unreadable.nd2": OSError("file not recognized as ND2"),
}
PROCESSED = ["a_HERM_001.nd2", "b_MALE_002.nd2", "multi.nd2", "real_overview_stack.nd2",
             "unreadable.nd2"]
SKIP_LINES = ["skipped s1_overview.nd2: " + REASON_A, "skipped s2_overview.nd2: " + REASON_B]
RECAP_LINES = [
    "2 file(s) skipped as overview scans by their headers (named above and in run_manifest.json "
    "under skipped_by_header).",
    "1 file(s) with more than one stage position: only the first position of each was analysed "
    "(run_manifest.json, multi_position).",
]
MULTI_WARNING = "warning: " + input_guard.multi_position_note("multi.nd2", 13)


def _tree(tmp_path: Path, names) -> Path:
    src = tmp_path / "in"
    src.mkdir()
    for n in names:
        (src / n).write_bytes(b"")
    return src


def _screen_reader(monkeypatch, headers: dict = TREE) -> list:
    """Replace the batch screen's own reader (input_guard.nd2_sizes) by one that answers by file
    name with the sizes of ``headers``, or raises what stands there. Returns the names it was asked
    for, in order."""
    opened = []

    def by_name(path):
        name = Path(path).name
        opened.append(name)
        got = headers[name]
        if isinstance(got, BaseException):
            raise got
        return {"sizes": dict(got["sizes"])}

    monkeypatch.setattr(input_guard, "nd2_sizes", by_name)
    return opened


def _seg_hash(cfg) -> str:
    from germquant.stages import stage_hashes

    return stage_hashes(cfg, {}, provenance.tool_versions(), "unused")["segment"]


def _strict_process(calls: list):
    """process_image with today's exact keywords (a call with any other keyword raises TypeError,
    which the batch would turn into an EXCEPTION row). It reads nothing, and writes the image
    summary and a completion marker, as the fake of tests/test_batch.py does."""
    def fake(nd2, cfg, out_dir, *, xy_stride=1, z_range=None, prov=None):
        iid = image_stem(nd2)
        calls.append(Path(nd2).name)
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        row = {"image_id": iid, "n_nuclei": 3, "n_germline_nuclei": 2, "qc_pass": True,
               "qc_flags": ""}
        pd.DataFrame([row]).to_csv(out_dir / f"{iid}__image_summary.csv", index=False)
        provenance.write_done_marker(out_dir, iid, config_hash=cfg.hash,
                                     enabled_stages=batch.enabled_stage_names(cfg),
                                     stage_hashes={"segment": _seg_hash(cfg)}, xy_stride=xy_stride)
        return {"image_id": iid, "n_nuclei": 3, "qc_pass": True, "qc_flags": [],
                "out_dir": str(out_dir), "stages": {},
                "tables": {"image_summary": pd.DataFrame([{"n_germline_nuclei": 2}])}}
    return fake


def _batch_env(monkeypatch, headers: dict = TREE):
    """The strict process_image fake, the screen's reader by name, a spy on discover_files, and
    readers of the pipeline seam that fail the test: the screen must not go through them."""
    calls: list = []
    monkeypatch.setattr(pipeline, "process_image", _strict_process(calls))
    opened = _screen_reader(monkeypatch, headers)
    seen: list = []
    real = batch.discover_files
    monkeypatch.setattr(batch, "discover_files", lambda *a, **k: seen.append(k) or real(*a, **k))
    monkeypatch.setattr(pipeline, "read_nd2_metadata", _no_pixels)
    monkeypatch.setattr(pipeline, "read_image_metadata", _no_pixels)
    monkeypatch.setattr(pipeline, "read_stack", _no_pixels)
    return calls, opened, seen


def _manifest(out: Path) -> dict:
    return json.loads((out / "run_manifest.json").read_text(encoding="utf-8"))


def test_batch_skips_overviews_by_their_headers_and_records_them(tmp_path, monkeypatch, capsys):
    src = _tree(tmp_path, TREE)
    calls, opened, seen = _batch_env(monkeypatch)
    study, out = _study(tmp_path), tmp_path / "out"
    assert cli.main(["batch", str(src), "--config", str(study), "--out", str(out)]) == 0
    printed = capsys.readouterr().out.splitlines()
    # the files that are processed, in sorted order: the overviews never reach process_image
    assert calls == PROCESSED
    assert opened == sorted(TREE)                    # every .nd2 header once, and nothing twice
    assert seen == [{}]                              # discover_files gets today's arguments
    # the console: each skip with its reason and the multi-position warning before the first image,
    # the recap after the Done line
    assert MULTI_WARNING.startswith("warning: multi.nd2 holds 13 stage positions")
    assert printed == [
        *SKIP_LINES, MULTI_WARNING,
        f"Processing 5 files -> {out}",
        *[f"[{i}/5] {n}" for i, n in enumerate(PROCESSED, 1)],
        "", f"Done. 5/5 passed QC. Summary -> {out / 'batch_summary.csv'}",
        *RECAP_LINES,
    ]
    # the batch-root manifest: the paths in excluded (plain strings, as always), the reasons, the
    # count of the files that are processed
    man = _manifest(out)
    s1, s2 = str(src / "s1_overview.nd2"), str(src / "s2_overview.nd2")
    assert man["excluded"] == [s1, s2] and man["n_files"] == 5
    assert man["skipped_by_header"] == [{"file": s1, "reason": REASON_A},
                                        {"file": s2, "reason": REASON_B}]
    assert man["multi_position"] == [{"file": str(src / "multi.nd2"), "positions": 13}]
    # the summary: the six columns, one row per processed image, none for a skipped file
    summ = pd.read_csv(out / "batch_summary.csv")
    assert list(summ.columns) == batch.SUMMARY_COLS
    assert list(summ["image_id"]) == [Path(n).stem for n in PROCESSED]
    assert not summ["qc_flags"].fillna("").str.contains("EXCEPTION").any()
    assert not (out / "s1_overview").exists() and not (out / "s2_overview").exists()

    # a second pass with --resume: nothing is processed, the overviews are skipped and named again
    calls.clear()
    opened.clear()
    args = ["batch", str(src), "--config", str(study), "--out", str(out), "--resume"]
    assert cli.main(args) == 0
    printed = capsys.readouterr().out.splitlines()
    assert calls == [] and opened == sorted(TREE)
    assert printed[:3] == [*SKIP_LINES, MULTI_WARNING] and printed[-2:] == RECAP_LINES
    assert sum("already done" in line for line in printed) == 5
    assert printed[-3].startswith("Done. Resumed batch collected: ")
    ids = sorted(pd.read_csv(out / "batch_summary.csv")["image_id"])
    assert ids == sorted(Path(n).stem for n in PROCESSED)
    man = _manifest(out)
    assert [e["file"] for e in man["skipped_by_header"]] == [s1, s2] and man["n_files"] == 5


def test_a_batch_that_meets_no_overview_prints_and_writes_what_it_did(tmp_path, monkeypatch,
                                                                     capsys):
    names = [n for n in PROCESSED if n != "multi.nd2"]
    src = _tree(tmp_path, names)
    calls, opened, seen = _batch_env(monkeypatch)
    out = tmp_path / "out"
    args = ["batch", str(src), "--config", str(_study(tmp_path)), "--out", str(out)]
    assert cli.main(args) == 0
    captured = capsys.readouterr()
    assert calls == names and opened == names and seen == [{}]
    # the whole console of the batch: today's lines and nothing else
    assert captured.out.splitlines() == [
        f"Processing 4 files -> {out}",
        *[f"[{i}/4] {n}" for i, n in enumerate(names, 1)],
        "", f"Done. 4/4 passed QC. Summary -> {out / 'batch_summary.csv'}",
    ]
    # the batch-root manifest: today's keys and nothing else
    man = _manifest(out)
    assert "skipped_by_header" not in man and "multi_position" not in man
    assert man["excluded"] == [] and man["n_files"] == 4
    assert set(man) == {"pipeline_version", "git_sha", "pixi_lock_sha256", "config_hash",
                        "run_timestamp", "tool_versions", "config", "n_files", "input_root",
                        "excluded", "xy_stride", "model_sha256", "enabled_stages"}
    assert list(pd.read_csv(out / "batch_summary.csv").columns) == batch.SUMMARY_COLS


def test_a_planar_recipe_processes_the_large_planes(tmp_path, monkeypatch, capsys):
    """Under a recipe that takes one plane as a 2D image (a generic_2d study) nothing is skipped:
    the two files with the overview headers are processed. The multi-position file is announced
    under every recipe, and the screen opens the .nd2 files only, never the TIFFs of the folder."""
    names = sorted([*TREE, "plate.tif", "well.ome.tif"])
    src = _tree(tmp_path, names)
    calls, opened, _seen = _batch_env(monkeypatch)
    study = _study(tmp_path, base=GENERIC_2D, name="study_2d.yaml")
    out = tmp_path / "out"
    assert cli.main(["batch", str(src), "--config", str(study), "--out", str(out)]) == 0
    printed = capsys.readouterr().out
    assert calls == names                            # every file is processed, the TIFFs included
    assert opened == sorted(TREE)                    # only the .nd2 headers were opened, once each
    assert "skipped" not in printed and "overview scans" not in printed
    assert MULTI_WARNING in printed
    man = _manifest(out)
    assert "skipped_by_header" not in man and man["n_files"] == 9 and man["excluded"] == []
    assert man["multi_position"] == [{"file": str(src / "multi.nd2"), "positions": 13}]


def test_a_folder_of_overviews_only_says_so(tmp_path, monkeypatch, capsys):
    # s3_10x.nd2 is left out by its name (io.exclude_patterns), silently as before: the line says so
    src = _tree(tmp_path, ["s1_overview.nd2", "s2_overview.nd2", "s3_10x.nd2"])
    calls, opened, _seen = _batch_env(monkeypatch)
    study, out = _study(tmp_path), tmp_path / "out"
    rc = cli.main(["batch", str(src), "--config", str(study), "--out", str(out)])
    captured = capsys.readouterr()
    assert rc == 1 and calls == [] and opened == ["s1_overview.nd2", "s2_overview.nd2"]
    assert captured.out.splitlines() == SKIP_LINES
    assert (f"Every file under {src} that was not left out by its name was skipped as an overview "
            f"scan by its header (listed above); nothing to process") in captured.err
    assert "matched" not in captured.err
    assert not out.exists()                           # no manifest, no folder: nothing was started
    # a folder in which nothing matches keeps the old line
    empty = tmp_path / "empty"
    empty.mkdir()
    rc = cli.main(["batch", str(empty), "--config", str(study), "--out", str(out)])
    captured = capsys.readouterr()
    assert rc == 1 and captured.out == ""
    assert f"No .nd2 files matched **/*.nd2 under {empty}" in captured.err
    assert "skipped" not in captured.err and not out.exists()


# --------------------------------------------------------------------------------------------------
# batch.screen_headers
# --------------------------------------------------------------------------------------------------

def _files_and_reader(tmp_path: Path):
    """Names that are not on disk (the reader is the only access), their headers, and a reader that
    records what it is handed before anything else: the screen swallows whatever a reader raises, so
    a failed assertion in here would be lost, and the tests compare the record instead."""
    headers = {
        "a.nd2": NORMAL, "b.tif": HEADER_A, "c_overview.nd2": HEADER_A, "d.ome.tif": HEADER_A,
        "e_multi.nd2": HEADER_C, "f_broken.nd2": OSError("not recognized as ND2"),
        "G_OVERVIEW.ND2": HEADER_B, "h.czi": HEADER_B,
        "i_no_nd2.nd2": ImportError("No module named 'nd2'"),
    }
    files = [tmp_path / n for n in headers]
    opened: list = []

    def reader(path):
        opened.append(path)
        got = headers[Path(path).name]
        if isinstance(got, BaseException):
            raise got
        return got

    return files, opened, reader


def test_screen_headers_with_an_injected_reader(tmp_path):
    files, opened, reader = _files_and_reader(tmp_path)
    a, b, c, d, e, f, g, h, i = files
    kept, skipped, multi = batch.screen_headers(files, load_config(CONFIG), read_header=reader)
    assert kept == [a, b, d, e, f, h, i]             # the given order; unread and unreadable kept
    assert skipped == [(c, REASON_A), (g, REASON_B)]
    assert multi == [(e, 13)]
    # each .nd2 exactly once, in order, as the path it was given, whatever the letter case of its
    # suffix; the .tif, the .ome.tif and the .czi are never handed to the reader
    assert opened == [a, c, e, f, g, i]
    assert all(got is given for got, given in zip(opened, [a, c, e, f, g, i]))
    # the three lists are consistent: kept and skipped share no file and together are the input
    assert sorted(kept + [s[0] for s in skipped]) == sorted(files)
    assert all(m[0] in kept for m in multi)
    assert batch.screen_headers([], load_config(CONFIG), read_header=reader) == ([], [], [])
    assert opened == [a, c, e, f, g, i]              # nothing more was opened for the empty list


def test_screen_headers_skips_only_under_a_recipe_the_rule_acts_on(tmp_path):
    for cfg in (load_config(GENERIC_2D), _with("segmentation.nuclei.labels_from", LABELS_TEMPLATE),
                _with("segmentation.nuclei.project", "max")):
        files, opened, reader = _files_and_reader(tmp_path)
        kept, skipped, multi = batch.screen_headers(files, cfg, read_header=reader)
        assert kept == files and skipped == []       # a labels run or a 2D recipe is left alone
        assert multi == [(files[4], 13)]             # the positions are counted under every recipe
        assert opened == [files[k] for k in (0, 2, 4, 5, 6, 8)]      # still one read per .nd2


def test_screen_headers_reads_through_nd2_sizes_looked_up_at_call_time(tmp_path, monkeypatch):
    opened = _screen_reader(monkeypatch)
    files = [tmp_path / n for n in sorted(TREE)]
    kept, skipped, multi = batch.screen_headers(files, load_config(CONFIG))
    assert opened == sorted(TREE)
    assert [f.name for f in kept] == PROCESSED
    assert [(f.name, why) for f, why in skipped] == [("s1_overview.nd2", REASON_A),
                                                     ("s2_overview.nd2", REASON_B)]
    assert [(f.name, n) for f, n in multi] == [("multi.nd2", 13)]


def test_screen_headers_keeps_what_the_real_reader_cannot_open(tmp_path):
    """Zero-byte stand-ins, a folder named like an image and a file that is gone: the nd2 package
    raises for each, the file is kept, and process_image meets it at its turn as before."""
    (tmp_path / "empty.nd2").write_bytes(b"")
    (tmp_path / "folder.nd2").mkdir()
    (tmp_path / "text.nd2").write_bytes(b"not an nd2 file " * 64)
    files = [tmp_path / n for n in ("empty.nd2", "folder.nd2", "gone.nd2", "text.nd2")]
    assert batch.screen_headers(files, load_config(CONFIG)) == (files, [], [])


# --------------------------------------------------------------------------------------------------
# Multi-position files in process_image
# --------------------------------------------------------------------------------------------------

def test_a_multi_position_file_is_read_as_before_with_a_warning_and_a_record(tmp_path, monkeypatch,
                                                                            caplog):
    stack = e2e._synthetic_stack()
    c, z, y, x = stack.data.shape
    base = {"spacing": stack.spacing, "spacing_ok": True, "dtype": "float32", "is_2d": False,
            "channel_names": list(stack.channel_names)}
    quick = ("spots:", "  enabled: false", "render:", "  montage: false")
    cfg = load_config(_study(tmp_path, extra=quick))
    reads = []

    def run(folder: str, sizes: dict, **kw):
        header = {**base, "sizes": sizes}
        monkeypatch.setattr(pipeline, "read_nd2_metadata", lambda path, **k: header)
        monkeypatch.setattr(pipeline, "read_stack", lambda path, **k: reads.append(k) or stack)
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="germquant.pipeline"):
            res = pipeline.process_image(NAME, cfg, tmp_path / folder, prov=None, **kw)
        warned = [r.getMessage() for r in caplog.records if "stage positions" in r.getMessage()]
        out, iid = Path(res["out_dir"]), res["image_id"]
        stages = json.loads((out / f"{iid}__stages.json").read_text(encoding="utf-8"))
        return res, warned, stages, _manifest(out), provenance.read_done_marker(out, iid)

    plain = run("plain", {"Z": z, "C": c, "Y": y, "X": x})
    multi = run("multi", {"P": 13, "Z": z, "C": c, "Y": y, "X": x})
    series = run("series", {"T": 4, "P": 13, "Z": z, "C": c, "Y": y, "X": x}, t=0)
    record = {"positions": 13, "position_read": 0}
    # a file without a P axis: no warning, no key anywhere
    res0, warned0, stages0, manifest0, marker0 = plain
    assert warned0 == [] and "multi_position" not in stages0 and "multi_position" not in manifest0
    # 13 positions: one warning that says so, and the record in the stage record and the manifest
    res1, warned1, stages1, manifest1, marker1 = multi
    assert warned1 == [input_guard.multi_position_note(NAME, 13)]
    assert stages1["multi_position"] == record and manifest1["multi_position"] == record
    assert sorted(set(stages1) - set(stages0)) == ["multi_position"]
    assert sorted(set(manifest1) - set(manifest0)) == ["multi_position"]
    # the read and the results are the plain file's: same calls, flags, counts, columns and marker
    today = {"xy_stride": 1, "z_range": None}
    assert reads == [today, today, {**today, "t": 0}]
    assert res1["n_nuclei"] == res0["n_nuclei"] >= 1 and res1["qc_flags"] == res0["qc_flags"]
    assert stages1["stage_hashes"] == stages0["stage_hashes"]
    for table in ("nuclei", "image_summary"):
        assert list(res1["tables"][table].columns) == list(res0["tables"][table].columns)
    keys = ["image_id", "config_hash", "enabled_stages", "stage_hashes", "xy_stride", "z_range",
            "failed_stages", "finished"]
    assert list(marker0) == keys and list(marker1) == keys
    # one timepoint of a multi-position series: the record is written, the warning is not repeated
    _res2, warned2, stages2, manifest2, marker2 = series
    assert warned2 == []
    assert stages2["multi_position"] == record and manifest2["multi_position"] == record
    assert "multi_position" not in marker2 and marker2["t_index"] == 0


# --------------------------------------------------------------------------------------------------
# workflow/Snakefile (snakemake is not installed for the tests: its text, and its new helpers)
# --------------------------------------------------------------------------------------------------

def _snakefile() -> tuple[str, str]:
    """The Snakefile's text and the source of its _kept_indices helper, which is plain Python."""
    text = (ROOT / "workflow" / "Snakefile").read_text(encoding="utf-8")
    start = text.index("def _kept_indices(files):")
    return text, text[start:text.index("\nFILES = ", start)]


def test_the_snakefile_filters_the_index_list_and_never_the_file_list():
    text, helper = _snakefile()
    assert "from germquant.batch import screen_headers" in helper
    assert "screen_headers(files, _gq_cfg)" in helper
    assert "return [i for i, f in enumerate(files) if f not in gone]" in helper
    assert 'print(f"[germquant] skipped {f.name}: {why}")' in helper
    assert 'print(f"[germquant] warning: {multi_position_note(f.name, n)}")' in helper
    # FILES is what discover_files returns, OUT_DIRS stays aligned with it, both rules index FILES
    assert "FILES = [] if PROJECT else _discover()" in text
    discover = text[text.index("def _discover():"):text.index("def _kept_indices(files):")]
    assert "    return files\n" in discover and "screen_headers" not in discover
    assert "image_stem(p) for p in FILES]" in text
    assert text.count("nd2=lambda wc: str(FILES[int(wc.idx)])") == 2
    assert text.count("outdir=lambda wc: str(OUT_DIRS[int(wc.idx)])") == 2
    # the jobs and the collect step go by the kept indices, which are screened lazily: rule all and
    # batch_summary ask for them, a process_one job (Snakemake parses the file again for each job it
    # submits) never does
    assert "IDX" not in text and "list(range(len(FILES)))" not in text
    assert "@lru_cache(maxsize=None)\ndef _idx():\n" in text
    assert "    return tuple(_kept_indices(FILES)) if FILES else ()\n" in text
    assert ('    return expand((OUTPUT_ROOT / "_done" / "{idx}.done").as_posix(), idx=_idx())\n'
            in text)
    assert text.count("        _done_files,\n") == 2       # the input of rule all and the summary
    assert "image_ids={image_stem(FILES[i]) for i in _idx()}" in text
    assert "image_ids={image_stem(p) for p in FILES}" not in text
    # one definition of each, in the order the file is read, and no other use of the screen: the
    # definition and the one call of _kept_indices, and _idx in its definition, in _done_files and
    # in the collect call only
    assert text.count("\nFILES = ") == 1 and text.count("def _idx():") == 1
    assert text.count("_kept_indices(") == 2 and text.count("_idx()") == 3
    assert (text.index("def _kept_indices(files):") < text.index("\nFILES = ")
            < text.index("def _idx():") < text.index("def _done_files(") < text.index("rule all:"))
    top_level = [ln for ln in text.splitlines() if ln[:1] not in ("", " ", "#", "@")
                 and not ln.startswith("def ")]
    assert not [ln for ln in top_level if "_kept_indices(" in ln or "_idx(" in ln], top_level


def test_the_snakefile_helper_keeps_every_index_but_the_overviews(tmp_path, monkeypatch, capsys):
    _text, helper = _snakefile()
    namespace = {"_gq_cfg": load_config(CONFIG)}
    exec(compile(helper, "workflow/Snakefile", "exec"), namespace)     # as the Snakefile holds it
    kept_indices = namespace["_kept_indices"]
    files = [tmp_path / n for n in sorted(TREE)]
    opened = _screen_reader(monkeypatch)
    assert kept_indices(files) == [0, 1, 2, 3, 6]        # indices 4 and 5 are the two overviews
    assert opened == sorted(TREE)
    assert files == [tmp_path / n for n in sorted(TREE)]   # the file list itself is left alone
    printed = capsys.readouterr().out.splitlines()
    assert printed == [f"[germquant] {line}" for line in (*SKIP_LINES, MULTI_WARNING)]
    # a parse in which no header can be read (no nd2 package, a share that does not answer) keeps
    # every index, so an index never names another file than before
    _screen_reader(monkeypatch, {n: OSError("no answer") for n in TREE})
    assert kept_indices(files) == list(range(len(files)))
    assert capsys.readouterr().out == ""
    # a recipe the rule does not act on gets a job for every file
    namespace["_gq_cfg"] = load_config(GENERIC_2D)
    _screen_reader(monkeypatch)
    assert kept_indices(files) == list(range(len(files)))


def test_the_snakefile_screens_once_per_process_and_only_when_asked(tmp_path, monkeypatch, capsys):
    """_idx and _done_files as the Snakefile holds them: defining them opens no header (a
    process_one job parses the file and never asks), and a process that asks several times (rule
    all, then batch_summary) screens once. The paths use slashes, as Snakemake writes the output of
    process_one on every system."""
    text, helper = _snakefile()
    lazy = text[text.index("@lru_cache(maxsize=None)\ndef _idx():"):text.index("\nrule all:")]
    files = [tmp_path / n for n in sorted(TREE)]

    def expand(pattern, idx):                         # snakemake.io.expand, for one wildcard
        return [pattern.format(idx=i) for i in idx]

    namespace = {"_gq_cfg": load_config(CONFIG), "lru_cache": functools.lru_cache,
                 "expand": expand, "FILES": files, "OUTPUT_ROOT": tmp_path / "out"}
    opened = _screen_reader(monkeypatch)
    exec(compile(helper + lazy, "workflow/Snakefile", "exec"), namespace)
    assert opened == []                               # defined, not asked: nothing is opened
    done = namespace["_done_files"]()
    want = [f"{(tmp_path / 'out' / '_done').as_posix()}/{i}.done" for i in (0, 1, 2, 3, 6)]
    assert done == want and all("\\" not in p for p in done)
    assert namespace["_done_files"](SimpleNamespace()) == want      # with wildcards, as Snakemake
    assert namespace["_idx"]() == (0, 1, 2, 3, 6)
    assert opened == sorted(TREE)                     # asked three times, screened once
    printed = capsys.readouterr().out.splitlines()
    assert printed == [f"[germquant] {line}" for line in (*SKIP_LINES, MULTI_WARNING)]
    # an empty file list (project mode, an empty folder) asks no header at all
    namespace["FILES"] = []
    namespace["_idx"].cache_clear()
    assert namespace["_done_files"]() == [] and opened == sorted(TREE)
