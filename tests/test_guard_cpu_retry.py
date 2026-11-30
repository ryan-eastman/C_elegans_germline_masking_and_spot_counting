"""The CPU retry gate of the built-in Cellpose backend (germquant.segment.cpu_retry,
docs/BACKENDS.md).

After an accelerator failure the backend used to run the same Cellpose call again on the processor,
whatever its size; on 2026-11-17 that stalled a lab batch for 13.5 hours. The gate starts the retry
only for a small call and never after a main memory error, and a declined retry fails the image
under every method. What is pinned here:

* the tile arithmetic as literals (a camera plane 169, a full-size stack 94,380, the two overview
  scans of the incident), and its parity with the installed Cellpose: the padding, the tiling, and
  the whole count from Cellpose's own loop with a counting stand-in for the network;
* a MemoryError is never retried, whatever the size and the limit; a call beyond the budget is not
  retried; a small call is retried exactly once, as before, in the default, the planar and the
  object diameter branch;
* $GERMQUANT_CPU_RETRY_MAX_TILES (unset, a number, 0, unlimited, nonsense);
* the old paths stay old: an ImportError, a CPU device, success, an estimate that fails;
* where the retry really runs: with $GERMQUANT_DEVICE set to an accelerator the second attempt is
  left as it was, with no tile budget, and a MemoryError is still declined;
* a declined retry is fatal under method auto too: it leaves segment_nuclei, planar.segment_planar,
  process_image and a batch as an error, the classical watershed never runs in its place, no
  completion marker is written and ``batch --resume`` runs the image again.

No GPU, no model and no large array: Cellpose is replaced at the seam the existing retry tests use
(nuclei._cellpose, nuclei._cellpose_2d and device.available), and a full-size stack is a zero-copy
view of one number.
"""
from __future__ import annotations

import ast
import logging
import re
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from test_end_to_end import patched_reader  # noqa: F401  (fixture: the synthetic 3-channel gonad)

from germquant import cli, pipeline, planar
from germquant import device as D
from germquant.config import load_config
from germquant.segment import backends as B
from germquant.segment import cpu_retry as R
from germquant.segment import nuclei as N

ROOT = Path(__file__).resolve().parents[1]
ND2 = "20251105_n2_nohs_HERM_001.nd2"
LAB = (0.2, 0.1083, 0.1083)          # the lab's 60x voxel in um: (dz, dy, dx)
SCAN = (1.0, 0.65, 0.65)             # a 10x overview scan: one plane, the z step is the reader's
SMALL = (0.4, 0.2, 0.2)
FULL_STACK = (76, 2720, 2720)        # 94,380 network tiles
OVERVIEW = (1, 36992, 39440)         # the incident's file: 13,738,270 tiles in 3D, 32,190 in 2D
ALLOC = ("Unable to allocate 4.08 TiB for an array with shape (36992, 3, 256, 39456) and data type "
         "float32")
OOM = "CUDA out of memory. Tried to allocate 20.00 MiB."
OLD_LINE = "retrying on the CPU."
NEW_LINE = "not retrying on the CPU"
BACKEND_LOG = "germquant.segment.backends"
GATE_LOG = "germquant.segment.cpu_retry"


class _ArrayMemoryError(MemoryError):
    """Stands in for numpy's error of the same name: a MemoryError by inheritance only."""


@pytest.fixture(autouse=True)
def _clean_environment(monkeypatch):
    """A developer shell that exports the retry limit or a device must not change an outcome, and
    no test leaves a device record behind."""
    monkeypatch.delenv(R.ENV, raising=False)
    monkeypatch.delenv("GERMQUANT_DEVICE", raising=False)
    D.record_segment_device(None)
    yield
    D.record_segment_device(None)


@pytest.fixture
def on_cuda(monkeypatch):
    monkeypatch.setattr(D, "available", lambda: {"cuda": True, "mps": False})


def _view(shape):
    """An array of that shape that is a view of one number: no memory, whatever the size."""
    return np.broadcast_to(np.float32(0), shape)


def _fake_cellpose(monkeypatch, outcome):
    """nuclei._cellpose and nuclei._cellpose_2d replaced by stand-ins. Each call is noted as
    (kind, shape, device_pref, diameter_px); then ``outcome(n, device_pref)`` decides the n-th call:
    the exception it returns is raised, and None returns labels of ones (a view too)."""
    calls = []

    def run(kind, shape, device_pref, diameter_px, out_shape):
        calls.append((kind, tuple(shape), device_pref, diameter_px))
        err = outcome(len(calls), device_pref)
        if err is not None:
            raise err
        return np.broadcast_to(np.int32(1), out_shape)

    def fake_3d(dna, spacing, model, diam, device_pref=None, diameter_px=None):
        return run("3d", np.shape(dna), device_pref, diameter_px, np.shape(dna))

    def fake_2d(img2d, model, device_pref=None, diameter_px=None):
        return run("2d", np.shape(img2d), device_pref, diameter_px, (1, *np.shape(img2d)))

    monkeypatch.setattr(N, "_cellpose", fake_3d)
    monkeypatch.setattr(N, "_cellpose_2d", fake_2d)
    return calls


def _off_cpu(err):
    """Accelerator trouble: the call fails unless it is told to run on the CPU."""
    return lambda n, pref: err if pref != "cpu" else None


def _never_on_cpu(err):
    """The same, and a retry on the CPU would be the test's failure (it never returns an array)."""
    return lambda n, pref: err if pref != "cpu" else AssertionError("the CPU retry was started")


def _always(err):
    return lambda n, pref: err


def _no_watershed(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("the classical watershed ran after a declined CPU retry")

    monkeypatch.setattr(N, "_classical", boom)


def _blobs(shape=(6, 24, 24)):
    """Two bright blobs: something the real classical watershed can segment."""
    zz, yy, xx = np.indices(shape).astype(np.float32)
    img = np.zeros(shape, np.float32)
    for cx in (6, 17):
        r2 = ((zz - shape[0] // 2) * SMALL[0]) ** 2 + ((yy - 12) * SMALL[1]) ** 2 \
            + ((xx - cx) * SMALL[2]) ** 2
        img += np.exp(-r2 / 2.0) * 1000.0
    return img


def _backend(dna, spacing, *, device=None, section=None, **kw):
    return B.cellpose_backend(dna, spacing, model="models/m", diameter_um=3.0, device=device,
                              cfg_section=section or {}, **kw)


def _lines(caplog, logger):
    return [r.getMessage() for r in caplog.records if r.name == logger]


# ---- the tile arithmetic ---------------------------------------------------------------------

def test_padding_and_tiles_along_as_literals():
    sides = (1, 100, 240, 241, 255, 256, 257, 2720, 36992, 39440)
    assert [R.padded(n) for n in sides] == [256, 256, 256, 257, 271, 272, 288, 2736, 37008, 39456]
    assert [R.tiles_along(n) for n in sides] == [1, 1, 1, 2, 2, 2, 2, 13, 174, 185]
    assert (R.TILE, R.TILE_OVERLAP, R.CPU_RETRY_MAX_TILES) == (256, 0.1, 2000)
    assert R.ENV == "GERMQUANT_CPU_RETRY_MAX_TILES"


@pytest.mark.parametrize("shape, spacing, kw, tiles", [
    ((2720, 2720), LAB, {"planar": True}, 169),                 # one camera plane as a 2D call
    ((1, 2720, 2720), LAB, {"planar": True}, 169),              # the plane as the backend gets it
    (FULL_STACK, LAB, {}, 94_380),                              # 23,660 + 35,360 + 35,360
    ((95, 2720, 2720), LAB, {}, 100_295),
    ((66, 2720, 2720), LAB, {}, 91_169),                        # 121 planes after the z resize
    ((89, 2720, 2720), LAB, {}, 98_436),
    ((1, 2720, 2720), LAB, {}, 70_889),                         # one camera plane as a 3D call
    ((140, 2720, 2720), LAB, {}, 185_042),                      # 258 planes after the resize: tz 2
    ((130, 20, 12), SMALL, {}, 324),                            # 260 + 20 * 2 + 12 * 2: tz 2
    (OVERVIEW, SCAN, {}, 13_738_270),                           # 32,190 + 6,843,520 + 6,862,560
    (OVERVIEW, SCAN, {"planar": True}, 32_190),
    ((1, 36992, 36992), SCAN, {}, 12_903_492),                  # the incident's second overview
    ((1, 36992, 36992), SCAN, {"planar": True}, 30_276),
    ((4, 8, 8), SMALL, {}, 24),                                 # the arrays of the old retry tests
    ((8, 24, 24), SMALL, {}, 64),
    ((10, 300, 300), (0.2, 0.2, 0.2), {}, 1_240),               # isotropic: z is kept
    ((10, 300, 300), (0.4, 0.2, 0.2), {}, 1_280),               # twice the planes after the resize
    ((10, 300, 300), (0.2, 0.2, 0.2), {"diameter_px": 60.0}, 305),      # scaled by 30 / 60 first
    ((300, 600), SMALL, {"planar": True}, 6),
    ((300, 600), SMALL, {"planar": True, "diameter_px": 15.0}, 18),     # scaled by 30 / 15 first
    ((300, 600), SMALL, {"planar": True, "diameter_px": 30.0}, 6),      # 30 px: no rescale
])
def test_tile_counts_as_literals(shape, spacing, kw, tiles):
    assert R.cellpose_tiles(shape, spacing, **kw) == tiles


def test_a_shape_that_is_no_stack_has_no_estimate():
    for shape, kw in (((2720, 2720), {}), ((2, 3, 8, 8), {}), ((2, 8, 8), {"planar": True}),
                      ((8,), {"planar": True})):
        with pytest.raises(ValueError, match="Cellpose call takes"):
            R.cellpose_tiles(shape, SMALL, **kw)
    # ... and then the gate has no opinion: the retry runs as it always did
    err = RuntimeError(OOM)
    assert R.refusal(err, (2720, 2720), LAB) is None
    assert R.refusal(err, FULL_STACK, (0.2, 0.0, 0.1)) is None        # a pixel size of zero
    assert R.refusal(err, FULL_STACK, None) is None
    assert R.refusal(err, None, LAB) is None
    assert R.refusal(err, FULL_STACK, LAB) is not None                # the same error, estimated


def test_padding_and_tiling_equal_the_installed_cellpose():
    """A Cellpose release that pads or tiles differently fails here; cpu_retry must then follow
    it."""
    transforms = pytest.importorskip("cellpose.transforms")
    for n in (1, 100, 240, 241, 255, 256, 257, 2720, 36992, 39440):
        y1, y2, x1, x2 = transforms.get_pad_yx(n, n, min_size=(R.TILE, R.TILE))
        assert R.padded(n) == n + y1 + y2 == n + x1 + x2, n
        side = np.zeros((1, R.padded(n), 16), np.float32)             # the padded side, 16 px wide
        tiles = transforms.make_tiles(side, bsize=R.TILE, tile_overlap=R.TILE_OVERLAP)[0]
        assert tiles.shape[:2] == (R.tiles_along(n), 1), n


def test_the_tile_count_equals_what_the_installed_cellpose_runs():
    """The whole count, not only its pieces: Cellpose's own loop (CellposeModel._run_net with
    core.run_3D and core.run_net, called as eval calls it) on small arrays of zeros, with a stand-in
    for the network that counts the tiles it is given. No model is built or loaded."""
    torch = pytest.importorskip("torch")
    models = pytest.importorskip("cellpose.models")

    class CountingNet:
        device, dtype = torch.device("cpu"), torch.float32
        tiles = 0

        def eval(self):
            return self

        def __call__(self, x):
            assert tuple(x.shape[2:]) == (R.TILE, R.TILE)
            self.tiles += int(x.shape[0])
            return torch.zeros((x.shape[0], 3, R.TILE, R.TILE)), torch.zeros((x.shape[0], 256))

    def cellpose_runs(shape, *, do_3d, anisotropy=None, diameter=None):
        net = CountingNet()
        model = types.SimpleNamespace(net=net, backbone="sam_vitl")   # all that _run_net reads
        rescale = 30. / diameter if diameter else 1.0                  # as CellposeModel.eval does
        models.CellposeModel._run_net(model, np.zeros((*shape, 1), np.float32), rescale=rescale,
                                      anisotropy=anisotropy, do_3D=do_3d)
        return net.tiles

    for shape, spacing, diameter in (((3, 40, 20), SMALL, None),              # z resized by 2
                                     ((5, 30, 12), (0.2, 0.2, 0.2), None),     # isotropic
                                     ((7, 33, 17), LAB, None),                 # int() of 12.9
                                     ((3, 20, 10), (0.2, 0.2, 0.2), 15.0),     # object diameter
                                     ((3, 20, 10), (0.3, 0.2, 0.2), 20.0),     # both
                                     # more than one tile on an axis: z (resized to 260 planes),
                                     # y, or two axes at once
                                     ((130, 20, 12), SMALL, None),             # tz 2: 324
                                     ((130, 260, 20), SMALL, None),            # tz 2, ty 2: 1,120
                                     ((3, 300, 20), SMALL, None),              # ty 2: 352
                                     ((2, 270, 260), (0.2, 0.2, 0.2), None)):  # ty 2, tx 2: 1,068
        got = cellpose_runs(shape, do_3d=True, anisotropy=spacing[0] / spacing[1],
                            diameter=diameter)
        assert got == R.cellpose_tiles(shape, spacing, diameter_px=diameter), (shape, spacing)
    for plane, diameter in (((300, 600), None), ((64, 64), None), ((257, 100), None),
                            ((150, 300), 15.0), ((241, 700), 40.0)):
        got = cellpose_runs((1, *plane), do_3d=False, diameter=diameter)
        assert got == R.cellpose_tiles(plane, SMALL, planar=True, diameter_px=diameter), plane
        assert got == R.cellpose_tiles((1, *plane), SMALL, planar=True, diameter_px=diameter)


def test_the_gate_module_needs_the_standard_library_only():
    """segment.nuclei and planar import it, so it may import nothing of germquant (no cycle) and no
    torch or numpy."""
    tree = ast.parse(Path(R.__file__).read_text(encoding="utf-8"))
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            assert node.level == 0, "a relative import in cpu_retry.py"
            imported.add(node.module.split(".")[0])
    assert imported <= set(sys.stdlib_module_names), imported


# ---- a main memory error is never retried ----------------------------------------------------

@pytest.mark.parametrize("limit", [None, "unlimited", "0", "999999999"])
def test_a_main_memory_error_is_never_retried(monkeypatch, on_cuda, caplog, limit):
    if limit is not None:
        monkeypatch.setenv(R.ENV, limit)
    err = _ArrayMemoryError(ALLOC)
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(err))
    dna = np.zeros((4, 8, 8), np.float32)                     # 24 tiles: the size plays no part
    with caplog.at_level(logging.WARNING), pytest.raises(R.CpuRetryDeclined) as ei:
        _backend(dna, SMALL, device="cuda")
    assert calls == [("3d", (4, 8, 8), "cuda", None)]                 # exactly one call, no retry
    assert ei.value.__cause__ is err and isinstance(ei.value, RuntimeError)
    assert D.segment_device_used() is None
    (line,) = _lines(caplog, BACKEND_LOG)                             # one warning
    assert line == (f"Cellpose failed on cuda (_ArrayMemoryError: {ALLOC}); {NEW_LINE}: this is "
                    "the computer's main memory, not the graphics memory, and a CPU run needs the "
                    "same main memory")
    assert OLD_LINE not in caplog.text
    text = str(ei.value)
    assert text.startswith(f"Cellpose failed on cuda (_ArrayMemoryError: {ALLOC}) and was not "
                           "retried on the CPU: this is the computer's main memory, not the ")
    assert "close them and run the image again" in text and "germquant info" in text
    # nothing that is untrue here: the card is not the problem and the processor is no way out
    assert "Imaris" not in text and "GERMQUANT_DEVICE" not in text and R.ENV not in text


def test_a_main_memory_error_is_declined_in_the_planar_and_the_diameter_branch(monkeypatch,
                                                                               on_cuda):
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(MemoryError(ALLOC)))
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        _backend(np.zeros((1, 8, 9), np.float32), SMALL, planar=True)
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        _backend(np.zeros((3, 8, 9), np.float32), SMALL,
                 section={"cellpose": {"object_diameter_um": 2.0}})
    assert calls == [("2d", (8, 9), None, None), ("3d", (3, 8, 9), None, 10.0)]
    assert D.segment_device_used() is None


def test_torch_out_of_memory_is_not_a_main_memory_error():
    """torch.OutOfMemoryError is a RuntimeError, so graphics memory takes the budget path: a small
    call is retried, a full-size stack is not, and only main memory is refused outright."""
    torch = pytest.importorskip("torch")
    oom = getattr(torch, "OutOfMemoryError", None) or torch.cuda.OutOfMemoryError
    assert issubclass(oom, RuntimeError) and not issubclass(oom, MemoryError)
    err = oom(OOM)
    assert R.refusal(err, (4, 8, 8), SMALL) is None
    why = R.refusal(err, FULL_STACK, LAB)
    assert why.startswith("the CPU run would need about 94,380 Cellpose network tiles")
    text = R.message("cuda", err, why)
    assert f"(OutOfMemoryError: {OOM})" in text and "Free the graphics memory" in text


# ---- the budget ------------------------------------------------------------------------------

def test_a_full_size_stack_is_not_retried_on_the_processor(monkeypatch, on_cuda, caplog):
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(RuntimeError(OOM)))
    with caplog.at_level(logging.WARNING), pytest.raises(R.CpuRetryDeclined) as ei:
        _backend(_view(FULL_STACK), LAB)
    assert calls == [("3d", FULL_STACK, None, None)]                  # one call, none on the CPU
    assert isinstance(ei.value.__cause__, RuntimeError) and D.segment_device_used() is None
    reason = ("the CPU run would need about 94,380 Cellpose network tiles, which takes many hours "
              "to days on a processor; a CPU retry is started only for up to 2,000 tiles "
              "(GERMQUANT_CPU_RETRY_MAX_TILES changes the limit)")
    assert str(ei.value) == (
        f"Cellpose failed on cuda (RuntimeError: {OOM}) and was not retried on the CPU: {reason}. "
        "Free the graphics memory (close Imaris and any other program that uses it) and run the "
        "image again. To use the processor on purpose, set GERMQUANT_DEVICE=cpu.")
    (line,) = _lines(caplog, BACKEND_LOG)
    assert line == f"Cellpose failed on cuda (RuntimeError: {OOM}); {NEW_LINE}: {reason}"
    # no rate and no estimate in hours: the processor's rate was never measured
    assert "per second" not in str(ei.value) and not re.search(r"\d\s*hours?", str(ei.value))


def test_the_budget_holds_in_the_planar_and_the_diameter_branch(monkeypatch, on_cuda):
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(RuntimeError(OOM)))
    with pytest.raises(R.CpuRetryDeclined, match="about 32,190 Cellpose network tiles"):
        _backend(_view(OVERVIEW), SCAN, planar=True)                  # the 2D call on the overview
    with pytest.raises(R.CpuRetryDeclined, match="about 13,738,270 Cellpose network tiles"):
        _backend(_view(OVERVIEW), SCAN)                               # the 3D call of the incident
    # an object diameter of 60 px halves the image first: 22,764 tiles, where the plain call has
    # 96,408
    spacing, section = (0.25, 0.125, 0.125), {"cellpose": {"object_diameter_um": 7.5}}
    assert R.cellpose_tiles(FULL_STACK, spacing) == 96_408
    with pytest.raises(R.CpuRetryDeclined, match="about 22,764 Cellpose network tiles"):
        _backend(_view(FULL_STACK), spacing, section=section)
    assert calls == [("2d", OVERVIEW[1:], None, None), ("3d", OVERVIEW, None, None),
                     ("3d", FULL_STACK, None, 60.0)]
    assert D.segment_device_used() is None


def test_a_full_size_stack_is_not_retried_on_a_mac_either(monkeypatch):
    # select_device sets this variable when it picks mps and would leave it behind
    monkeypatch.setenv("PYTORCH_ENABLE_MPS_FALLBACK", "1")
    monkeypatch.setattr(D, "available", lambda: {"cuda": False, "mps": True})
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(RuntimeError("MPS backend out of memory")))
    with pytest.raises(R.CpuRetryDeclined) as ei:
        _backend(_view(FULL_STACK), LAB)
    assert len(calls) == 1 and "Free the graphics memory" in str(ei.value)
    assert str(ei.value).startswith("Cellpose failed on mps (RuntimeError: MPS backend out of ")


@pytest.mark.parametrize("branch", ["default", "planar", "diameter"])
def test_a_small_call_is_still_retried_exactly_once(monkeypatch, on_cuda, caplog, branch):
    calls = _fake_cellpose(monkeypatch, _off_cpu(RuntimeError(OOM)))
    dna, kw, first = {
        "default": (np.zeros((4, 8, 8), np.float32), {}, ("3d", (4, 8, 8), "cuda", None)),
        "planar": (_view((1, 2720, 2720)), {"planar": True}, ("2d", (2720, 2720), "cuda", None)),
        "diameter": (np.zeros((3, 8, 9), np.float32),
                     {"section": {"cellpose": {"object_diameter_um": 2.0}}},
                     ("3d", (3, 8, 9), "cuda", 10.0)),
    }[branch]
    with caplog.at_level(logging.WARNING, logger=BACKEND_LOG):
        out = _backend(dna, SMALL, device="cuda", **kw)
    assert calls == [first, (*first[:2], "cpu", first[3])]            # the card, then the CPU
    assert out.shape == np.shape(dna) and out.dtype == np.int32
    assert D.segment_device_used() == "cpu"
    assert _lines(caplog, BACKEND_LOG) == [
        f"Cellpose failed on cuda (RuntimeError: {OOM}); {OLD_LINE}"]  # the old line, as it was


def test_the_budget_is_inclusive_and_only_a_long_run_is_called_long(monkeypatch, on_cuda):
    calls = _fake_cellpose(monkeypatch, _off_cpu(RuntimeError(OOM)))
    dna = np.zeros((4, 8, 8), np.float32)                             # 24 tiles
    monkeypatch.setenv(R.ENV, "24")
    assert _backend(dna, SMALL).shape == (4, 8, 8) and [c[2] for c in calls] == [None, "cpu"]
    monkeypatch.setenv(R.ENV, "23")
    with pytest.raises(R.CpuRetryDeclined) as ei:
        _backend(dna, SMALL)
    assert len(calls) == 3
    assert ("the CPU run would need about 24 Cellpose network tiles; a CPU retry is started only "
            "for up to 23 tiles") in str(ei.value)
    assert "hours" not in str(ei.value)                               # 24 tiles take no hours
    # the default budget of 2,000 is inclusive too: 40 x 50 tiles pass, 29 x 69 do not
    monkeypatch.delenv(R.ENV)
    err = RuntimeError(OOM)
    assert R.cellpose_tiles((8320, 10448), SMALL, planar=True) == 2000
    assert R.refusal(err, (8320, 10448), SMALL, planar=True) is None
    assert R.refusal(err, (5968, 14496), SMALL, planar=True) == (
        "the CPU run would need about 2,001 Cellpose network tiles; a CPU retry is started only "
        "for up to 2,000 tiles (GERMQUANT_CPU_RETRY_MAX_TILES changes the limit)")
    # "many hours to days" is said from ten times the budget on, where the incident's bound on the
    # processor's rate supports it; a preview of a stack at --xy-stride 4 gets the count alone
    preview = R.refusal(err, (76, 680, 680), (LAB[0], LAB[1] * 4, LAB[2] * 4))
    assert preview.startswith("the CPU run would need about 6,000 Cellpose network tiles; a CPU ")
    assert "hours" not in R.refusal(err, (21120, 42240), SMALL, planar=True)          # 19,900
    assert ("about 20,000 Cellpose network tiles, which takes many hours to days on a processor; "
            in R.refusal(err, (21120, 42448), SMALL, planar=True))


# ---- the environment variable ----------------------------------------------------------------

def test_the_environment_variable_sets_the_budget(monkeypatch, caplog):
    with caplog.at_level(logging.WARNING, logger=GATE_LOG):
        assert R.max_tiles() == 2000                                  # unset
        for raw, want in (("5000", 5000), (" 250 ", 250), ("0", 0), ("unlimited", None),
                          (" Unlimited ", None), ("", 2000), ("  ", 2000)):
            monkeypatch.setenv(R.ENV, raw)
            assert R.max_tiles() == want, raw
        assert caplog.records == []                                   # nothing to warn about
        for bad in ("abc", "-1", "2e3", "1.5", "2,000", "none"):
            caplog.clear()
            monkeypatch.setenv(R.ENV, bad)
            assert R.max_tiles() == 2000, bad
            (line,) = _lines(caplog, GATE_LOG)                        # one warning per reading
            assert line == (f"GERMQUANT_CPU_RETRY_MAX_TILES={bad!r} is not a whole number "
                            "(0 or more) or 'unlimited'; using 2000")


def test_zero_declines_every_retry_and_unlimited_retries_whatever_the_size(monkeypatch, on_cuda):
    err = RuntimeError(OOM)
    monkeypatch.setenv(R.ENV, "0")
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(err))
    with pytest.raises(R.CpuRetryDeclined, match="only for up to 0 tiles"):
        _backend(np.zeros((4, 8, 8), np.float32), SMALL)
    with pytest.raises(R.CpuRetryDeclined, match="only for up to 0 tiles"):
        _backend(np.zeros((1, 8, 9), np.float32), SMALL, planar=True)
    assert [c[2] for c in calls] == [None, None]
    monkeypatch.setenv(R.ENV, "unlimited")
    calls = _fake_cellpose(monkeypatch, _off_cpu(err))
    out = _backend(_view(FULL_STACK), LAB)                            # as before the gate
    assert out.shape == FULL_STACK and [c[2] for c in calls] == [None, "cpu"]
    assert D.segment_device_used() == "cpu"
    monkeypatch.setenv(R.ENV, "100000")                               # a limit above a full stack
    D.record_segment_device(None)
    assert _backend(_view(FULL_STACK), LAB).shape == FULL_STACK and D.segment_device_used() == "cpu"


def test_a_malformed_limit_warns_once_and_keeps_the_default(monkeypatch, on_cuda, caplog):
    monkeypatch.setenv(R.ENV, "plenty")
    calls = _fake_cellpose(monkeypatch, _off_cpu(RuntimeError(OOM)))
    with caplog.at_level(logging.WARNING):
        _backend(np.zeros((4, 8, 8), np.float32), SMALL)              # small: retried
        assert [c[2] for c in calls] == [None, "cpu"]
        assert len(_lines(caplog, GATE_LOG)) == 1                     # once for this failure
        with pytest.raises(R.CpuRetryDeclined, match="only for up to 2,000 tiles"):
            _backend(_view(FULL_STACK), LAB)                          # full size: the default holds
    assert [c[2] for c in calls] == [None, "cpu", None] and len(_lines(caplog, GATE_LOG)) == 2


# ---- the old paths stay old ------------------------------------------------------------------

def test_an_import_error_is_retried_as_before(monkeypatch, on_cuda, caplog):
    """Cellpose is not installed: the gate has no opinion, the old retry fails the same way, and
    method auto goes on with the classical watershed, as it always did."""
    monkeypatch.setenv(R.ENV, "0")                                    # even a zero budget: no gate
    calls = _fake_cellpose(monkeypatch, _always(ImportError("No module named 'cellpose'")))
    with caplog.at_level(logging.WARNING), pytest.raises(ImportError, match="No module named"):
        _backend(_view(FULL_STACK), LAB)
    assert [c[2] for c in calls] == [None, "cpu"]
    assert OLD_LINE in caplog.text and NEW_LINE not in caplog.text
    dna = _blobs()
    with caplog.at_level(logging.WARNING):
        labels, used = N.segment_nuclei(dna, SMALL, method="auto", min_volume_um3=0.1)
        flat, used_2d = planar.segment_planar(dna[3:4], SMALL, method="auto")
    assert used == "classical" and labels.max() >= 1
    ref, _ = N.segment_nuclei(dna, SMALL, method="classical", min_volume_um3=0.1)
    np.testing.assert_array_equal(labels, ref)
    assert used_2d == "classical" and flat.shape == (1, 24, 24)
    assert caplog.text.count("using classical watershed fallback.") == 2
    assert NEW_LINE not in caplog.text
    with pytest.raises(ImportError):                                  # method cellpose: no fallback
        N.segment_nuclei(dna, SMALL, method="cellpose")


def test_on_a_cpu_device_the_gate_is_never_asked(monkeypatch):
    def no_gate(*a, **k):
        raise AssertionError("the gate was asked although the failure was on a CPU device")

    monkeypatch.setattr(R, "refusal", no_gate)
    calls = _fake_cellpose(monkeypatch, _always(RuntimeError("boom")))
    stack = _view(FULL_STACK)
    monkeypatch.setattr(D, "available", lambda: {"cuda": False, "mps": False})   # no accelerator
    for kw in ({}, {"device": "cuda"}):
        with pytest.raises(RuntimeError, match="boom"):
            _backend(stack, LAB, **kw)
    monkeypatch.setattr(D, "available", lambda: {"cuda": True, "mps": False})
    with pytest.raises(RuntimeError, match="boom"):                   # the config asks for the CPU
        _backend(stack, LAB, device="cpu")
    monkeypatch.setenv("GERMQUANT_DEVICE", "cpu")                     # the environment does
    with pytest.raises(RuntimeError, match="boom"):
        _backend(stack, LAB, device="cuda")
    with pytest.raises(RuntimeError, match="boom"):
        _backend(_view(OVERVIEW), SCAN, planar=True)
    assert [c[2] for c in calls] == [None, "cuda", "cpu", "cuda", None]   # one call each: no retry
    # a failure on a CPU device still ends in the watershed under method auto
    labels, used = N.segment_nuclei(_blobs(), SMALL, method="auto", min_volume_um3=0.1)
    assert used == "classical" and labels.max() >= 1


def test_on_success_the_gate_is_never_asked(monkeypatch, on_cuda):
    def no_gate(*a, **k):
        raise AssertionError("the gate was asked on the success path")

    monkeypatch.setattr(R, "refusal", no_gate)
    labels = np.ones((2, 4, 4), np.int32)
    seen = []

    def fake_cellpose(dna, spacing, model, diam, device_pref=None):   # today's signature
        seen.append(device_pref)
        return labels

    monkeypatch.setattr(N, "_cellpose", fake_cellpose)
    out = _backend(np.zeros((2, 4, 4), np.float32), SMALL, device="cuda")
    assert out is labels and seen == ["cuda"] and D.segment_device_used() is None


def test_an_estimate_that_fails_leaves_the_old_retry(monkeypatch, on_cuda, caplog):
    calls = _fake_cellpose(monkeypatch, _off_cpu(RuntimeError(OOM)))
    odd = np.zeros((1, 2, 4, 4), np.float32)                          # not (Z, Y, X): no tile count
    with caplog.at_level(logging.WARNING, logger=BACKEND_LOG):
        out = _backend(odd, SMALL)
    assert out.shape == odd.shape and [c[2] for c in calls] == [None, "cpu"]
    assert OLD_LINE in caplog.text and D.segment_device_used() == "cpu"


# ---- where the retry really runs -------------------------------------------------------------

@pytest.mark.parametrize("env", ["cuda", "auto"])
def test_a_retry_the_environment_sends_to_the_accelerator_runs_as_before(monkeypatch, on_cuda,
                                                                         caplog, env):
    """$GERMQUANT_DEVICE overrides the retry's "cpu" too (device.select_device), so the second
    attempt runs on the accelerator: no processor is involved and no tile budget applies."""
    monkeypatch.setenv("GERMQUANT_DEVICE", env)
    assert D.select_device("cpu") == "cuda"
    asked = []
    monkeypatch.setattr(R, "max_tiles", lambda: asked.append("budget") or 0)   # would decline all
    calls = _fake_cellpose(monkeypatch, lambda n, pref: RuntimeError(OOM) if n == 1 else None)
    with caplog.at_level(logging.WARNING, logger=BACKEND_LOG):
        out = _backend(_view(FULL_STACK), LAB)
    assert out.shape == FULL_STACK and [c[2] for c in calls] == [None, "cpu"]
    assert asked == [] and OLD_LINE in caplog.text and NEW_LINE not in caplog.text
    assert D.segment_device_used() == "cpu"                           # the record, as before
    calls.clear()
    _fake_cellpose(monkeypatch, lambda n, pref: RuntimeError(OOM) if n == 1 else None)
    out = _backend(_view(OVERVIEW), SCAN, planar=True)                # the opt-in branch as well
    assert out.shape == OVERVIEW and asked == []


@pytest.mark.parametrize("env", ["cuda", "auto"])
def test_a_main_memory_error_is_declined_wherever_the_retry_would_run(monkeypatch, on_cuda, env):
    monkeypatch.setenv("GERMQUANT_DEVICE", env)
    calls = _fake_cellpose(monkeypatch, _always(MemoryError(ALLOC)))
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        _backend(np.zeros((4, 8, 8), np.float32), SMALL)
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        _backend(np.zeros((1, 8, 9), np.float32), SMALL, planar=True)
    assert [c[2] for c in calls] == [None, None]                      # no second attempt anywhere


def test_the_retry_device_decides_what_the_gate_looks_at():
    oom, alloc = RuntimeError(OOM), MemoryError(ALLOC)
    assert R.refusal(oom, FULL_STACK, LAB, retry_device="cpu").startswith("the CPU run would need")
    for dev in ("cuda", "mps"):
        assert R.refusal(oom, FULL_STACK, LAB, retry_device=dev) is None
        assert "main memory" in R.refusal(alloc, FULL_STACK, LAB, retry_device=dev)
    assert R.refusal(ImportError("no cellpose"), FULL_STACK, LAB) is None
    assert R.refusal(ModuleNotFoundError("no cellpose"), OVERVIEW, SCAN) is None


@pytest.mark.parametrize("env", ["mps", "gpu"])     # a device this machine lacks, an unknown name
@pytest.mark.parametrize("branch", ["default", "planar"])
def test_the_gate_adds_no_device_warning(monkeypatch, on_cuda, caplog, env, branch):
    """The gate's own look at the retry device is quiet. With $GERMQUANT_DEVICE naming a device
    that select_device warns about, a retried call warns as often as before the gate (the device
    check and the old log line), and a declined call no more often (the device check and the device
    it names)."""
    monkeypatch.setenv("GERMQUANT_DEVICE", env)
    planar_kw = {"planar": True} if branch == "planar" else {}
    shape = (1, 8, 9) if planar_kw else (4, 8, 8)
    for err, retried in ((RuntimeError(OOM), True), (MemoryError(ALLOC), False)):
        calls = _fake_cellpose(monkeypatch, lambda n, pref, err=err: err if n == 1 else None)
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="germquant.device"):
            if retried:
                _backend(np.zeros(shape, np.float32), SMALL, **planar_kw)
            else:
                with pytest.raises(R.CpuRetryDeclined):
                    _backend(np.zeros(shape, np.float32), SMALL, **planar_kw)
        assert len(calls) == (2 if retried else 1)
        assert len(_lines(caplog, "germquant.device")) == 2, caplog.text


# ---- the text --------------------------------------------------------------------------------

def test_the_advice_fits_the_error():
    why = R.refusal(RuntimeError("x"), FULL_STACK, LAB)

    class OutOfMemoryError(RuntimeError):             # torch's type name, a text that says less
        pass

    for err in (RuntimeError(OOM), RuntimeError("MPS backend out of memory (MPS allocated: 9 GB)"),
                RuntimeError("CUDA error: Out Of Memory"),
                RuntimeError("CUDA error: CUBLAS_STATUS_ALLOC_FAILED when calling cublasCreate"),
                OutOfMemoryError("Tried to allocate 2 GiB")):
        text = R.message("cuda", err, why)
        assert "Free the graphics memory (close Imaris" in text and "GERMQUANT_DEVICE=cpu" in text
    # any other error: the error and the limit, without the advice about graphics memory
    for err in (ValueError("bsize != 256 is not supported for cpsam"), RuntimeError("cuDNN error"),
                RuntimeError("CUDA error: CUBLAS_STATUS_INVALID_VALUE when calling cublasGemm"),
                KeyError("encoder.cls_token")):
        text = R.message("cuda", err, why)
        assert "graphics memory" not in text and "Imaris" not in text
        assert f"({type(err).__name__}: " in text and "only for up to 2,000 tiles" in text
        assert text.endswith("To use the processor on purpose, set GERMQUANT_DEVICE=cpu.")
    alloc = MemoryError(ALLOC)
    for text in (R.message("cuda", RuntimeError(OOM), why),
                 R.message("cuda", alloc, R.refusal(alloc, (4, 8, 8), SMALL))):
        # wording that holds for every recipe: cells and yeast are analysed too
        assert "gonad" not in text and "cannot" not in text and text.isascii()


def test_the_error_is_quoted_by_its_first_line_and_cut():
    two_lines = RuntimeError("CUDA out of memory.\nTried to allocate 20.00 MiB. GPU 0 has ...")
    assert R.message("cuda", two_lines, "why").startswith(
        "Cellpose failed on cuda (RuntimeError: CUDA out of memory.) and was not retried on the "
        "CPU: why.")
    long = R.message("cuda", RuntimeError("x" * 500), "why")
    assert f"(RuntimeError: {'x' * 300}...)" in long and "x" * 301 not in long
    bare = R.message("mps", RuntimeError(), "why")
    assert bare.startswith("Cellpose failed on mps (RuntimeError) and was not retried")


# ---- a declined retry fails the image under every method -------------------------------------

@pytest.mark.parametrize("method", ["auto", "cellpose"])
def test_a_declined_retry_leaves_segment_nuclei_under_every_method(monkeypatch, on_cuda, caplog,
                                                                   method):
    _no_watershed(monkeypatch)
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(RuntimeError(OOM)))
    with caplog.at_level(logging.WARNING), pytest.raises(R.CpuRetryDeclined, match="94,380"):
        N.segment_nuclei(_view(FULL_STACK), LAB, method=method)       # over the budget
    assert calls == [("3d", FULL_STACK, None, None)]
    assert "classical watershed fallback" not in caplog.text
    _fake_cellpose(monkeypatch, _never_on_cpu(MemoryError(ALLOC)))
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        N.segment_nuclei(_blobs(), SMALL, method=method)              # a main memory error
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):      # the object diameter branch
        N.segment_nuclei(_blobs(), SMALL, method=method,
                         cfg_section={"cellpose": {"object_diameter_um": 2.0}})


@pytest.mark.parametrize("method", ["auto", "cellpose"])
def test_a_declined_retry_leaves_segment_planar_under_every_method(monkeypatch, on_cuda, caplog,
                                                                   method):
    _no_watershed(monkeypatch)
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(RuntimeError(OOM)))
    with caplog.at_level(logging.WARNING), pytest.raises(R.CpuRetryDeclined, match="32,190"):
        planar.segment_planar(_view(OVERVIEW), SCAN, method=method)   # a 2D call beyond the budget
    assert calls == [("2d", OVERVIEW[1:], None, None)]
    assert "classical watershed fallback" not in caplog.text
    _fake_cellpose(monkeypatch, _never_on_cpu(MemoryError(ALLOC)))
    with pytest.raises(R.CpuRetryDeclined, match="main memory"):
        planar.segment_planar(_blobs()[3:4], SMALL, method=method)


def test_other_failures_still_fall_back_under_method_auto(monkeypatch, on_cuda, caplog):
    """The one exception is the declined retry: a retry that ran and failed, like every other
    backend error, still ends in the classical watershed under method auto."""
    calls = _fake_cellpose(monkeypatch, _always(RuntimeError("no model for you")))
    dna = _blobs()
    with caplog.at_level(logging.WARNING, logger="germquant.segment.nuclei"):
        labels, used = N.segment_nuclei(dna, SMALL, method="auto", min_volume_um3=0.1)
    assert used == "classical" and labels.max() >= 1
    assert [c[2] for c in calls] == [None, "cpu"]                     # retried (64 tiles), failed
    assert ("Cellpose unavailable (no model for you); using classical watershed fallback."
            in caplog.text)
    flat, used = planar.segment_planar(dna[3:4], SMALL, method="auto")
    assert used == "classical" and flat.shape == (1, 24, 24)


def test_process_image_fails_and_leaves_no_marker(tmp_path, monkeypatch, on_cuda,
                                                  patched_reader):  # noqa: F811
    """config.yaml as shipped (method auto): the decline is the image's error; the watershed does
    not run, so no table and no completion marker with classical masks is left behind."""
    _no_watershed(monkeypatch)
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(_ArrayMemoryError(ALLOC)))
    cfg = load_config(ROOT / "config" / "config.yaml")
    assert cfg.get("segmentation.nuclei.method") == "auto"
    cfg.set("segmentation.nuclei.cellpose_model", "cpsam")            # no model file in a checkout
    cfg.set("spots.enabled", False)
    out = tmp_path / "run"
    with pytest.raises(R.CpuRetryDeclined, match="was not retried on the CPU"):
        pipeline.process_image(ND2, cfg, out, prov=None)
    assert [c[2] for c in calls] == [None]
    left = sorted(p.name for p in out.iterdir())      # the manifest is written before the stages
    assert not [n for n in left if n.endswith(("__done.json", ".csv", ".parquet", ".tif"))], left


def test_a_batch_writes_an_exception_row_and_resume_runs_the_image_again(
        tmp_path, monkeypatch, on_cuda, patched_reader):  # noqa: F811
    _no_watershed(monkeypatch)
    calls = _fake_cellpose(monkeypatch, _never_on_cpu(_ArrayMemoryError(ALLOC)))
    src = tmp_path / "in"
    src.mkdir()
    (src / ND2).write_bytes(b"")
    study = tmp_path / "study.yaml"                                   # method auto, as shipped
    study.write_text(f"extends: {(ROOT / 'config' / 'config.yaml').as_posix()}\n"
                     "segmentation:\n  nuclei:\n    cellpose_model: cpsam\n"
                     "spots:\n  enabled: false\n", encoding="utf-8")
    out, iid = tmp_path / "out", Path(ND2).stem
    args = ["batch", str(src), "--config", str(study), "--out", str(out)]
    assert cli.main(args) == 0
    row = pd.read_csv(out / "batch_summary.csv").set_index("image_id").loc[iid]
    assert row["qc_flags"].startswith("EXCEPTION:Cellpose failed on cuda (_ArrayMemoryError: "
                                      "Unable to allocate 4.08 TiB")
    assert "was not retried on the CPU" in row["qc_flags"] and not row["qc_pass"]
    assert not list(out.rglob("*__done.json")) and len(calls) == 1
    assert cli.main([*args, "--resume"]) == 0                         # no marker: it runs again
    assert len(calls) == 2 and not list(out.rglob("*__done.json"))
    row = pd.read_csv(out / "batch_summary.csv").set_index("image_id").loc[iid]
    assert row["qc_flags"].startswith("EXCEPTION:Cellpose failed on cuda") and not row["qc_pass"]
