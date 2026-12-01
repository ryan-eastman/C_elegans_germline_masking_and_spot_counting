"""The CPU retry gate of the built-in Cellpose backend (docs/BACKENDS.md, "The CPU retry of the
built-in cellpose").

When Cellpose fails on an accelerator, ``backends.cellpose_backend`` runs the same call again on the
processor. It used to do that whatever the size of the call. On 2026-11-17 this stalled a lab batch
for 13.5 hours: a stitched overview scan failed on the graphics card with a main memory error and
the retry ground on in the processor, where it needed the same memory. ``refusal`` is what the two
except paths of the backend ask before they start the retry, after their old lines that re-raise on
a CPU device:

* an ImportError is none of its business: the old retry runs and fails the same way, so method auto
  goes on with the classical watershed where Cellpose is not installed, as it always did;
* a MemoryError is never retried. It is the computer's main memory that ran out, not the graphics
  memory, and a processor run builds the same host arrays;
* otherwise the retry starts only for a small call: at most ``max_tiles()`` network tiles (2,000,
  or what $GERMQUANT_CPU_RETRY_MAX_TILES says), counted as Cellpose counts them
  (``cellpose_tiles``). A full-size z-stack is about 94,000 tiles, so it is never retried on the
  processor. The budget applies only where the retry would really run on the processor: with
  $GERMQUANT_DEVICE set to an accelerator the "CPU retry" is a second accelerator attempt, and
  that is left as it was.

A declined retry leaves the backend as ``CpuRetryDeclined``. ``segment_nuclei`` and
``planar.segment_planar`` re-raise it under every method, so the image fails: no classical watershed
stands in for the Cellpose labels, no completion marker is written, and ``germquant batch --resume``
runs the image again.

The gate decides whether a second attempt starts and nothing else: no number in any table depends
on it, and neither the limit nor the environment variable enters a hash or a record. Standard
library only, so the segmentation modules import it without a cycle and without torch or numpy.
"""
from __future__ import annotations

import logging
import math
import os

log = logging.getLogger(__name__)

# How Cellpose 4.2.1.1 tiles an image for Cellpose-SAM, read in its models.py (eval, _run_net),
# core.py (run_net, run_3D) and transforms.py (get_pad_yx, make_tiles): tiles of 256 x 256 pixels
# that overlap by a tenth. tests/test_guard_cpu_retry.py holds the arithmetic below against the
# installed Cellpose, so a release that pads or tiles differently fails there.
TILE = 256
TILE_OVERLAP = 0.1

# The most network tiles for which the retry on the processor is started. The processor's rate was
# never measured. The incident of 2026-11-17 bounds it below 0.67 tiles per second on the lab
# workstation, so 2,000 tiles is about an hour of processor time there (50 minutes or more), and one
# full-size z-stack is about 94,000 tiles. $GERMQUANT_CPU_RETRY_MAX_TILES changes the limit.
CPU_RETRY_MAX_TILES = 2_000
ENV = "GERMQUANT_CPU_RETRY_MAX_TILES"
# From this count on the reason says that the processor run "takes many hours to days": ten times
# the budget, about eight hours or more by the same bound, and every full-size z-stack is far
# beyond it. Below it the reason gives the count and the limit only, because the duration would be
# a guess, and plainly wrong for a call of a few tiles declined under a lowered limit.
_MANY_HOURS_TILES = 10 * CPU_RETRY_MAX_TILES

_MEMORY_REASON = ("this is the computer's main memory, not the graphics memory, and a CPU run "
                  "needs the same main memory")


class CpuRetryDeclined(RuntimeError):
    """Cellpose failed on an accelerator and the retry on the processor was not started. The text
    says why and what to do, and ``__cause__`` is the accelerator's error. segment_nuclei and
    planar.segment_planar re-raise it under every method, method auto included, so the image fails
    and is not finished with the classical watershed."""


def padded(n: int) -> int:
    """The length Cellpose pads an image side of ``n`` pixels to before it tiles
    (transforms.get_pad_yx with div 16, extra 1 and a minimum size of one tile): for a side of one
    tile or more the next multiple of 16 plus 16, for a shorter side n + 16 and at least one
    tile."""
    n = int(n)
    if n >= TILE:
        return 16 * math.ceil(n / 16) + 16
    return max(n + 16, TILE)


def tiles_along(n: int) -> int:
    """How many tiles Cellpose lays along an image side of ``n`` pixels (core.run_net and
    transforms.make_tiles): one while the padded side fits a tile, else ceil(1.2 * padded / 256).
    The expression is written as Cellpose writes it, so the float rounding is the same."""
    p = padded(n)
    return 1 if p <= TILE else math.ceil((1. + 2 * TILE_OVERLAP) * p / TILE)


def cellpose_tiles(shape, spacing, *, planar: bool = False,
                   diameter_px: float | None = None) -> int:
    """The number of network tiles one call of the built-in Cellpose backend runs: the size of its
    work, from the shape alone.

    * The 2D call (``planar``, nuclei._cellpose_2d) on one plane, given as (Y, X) or (1, Y, X):
      tiles_along(Y) * tiles_along(X).
    * The 3D call (nuclei._cellpose, do_3D) on (Z, Y, X) with ``spacing`` (dz, dy, dx): Cellpose
      resizes z by the anisotropy dz / dy, Zr = int(Z * dz / dy), and then runs the network on the
      planes of three orientations, Zr planes of (Y, X), Y planes of (Zr, X) and X planes of
      (Zr, Y): Zr * ty * tx + Y * tz * tx + X * tz * ty tiles. A plane a few pixels tall is still
      padded to a whole tile, which is why one plane of a stitched scan costs millions of tiles in
      this call.
    * ``diameter_px`` (segmentation.nuclei.cellpose.object_diameter_um in pixels) makes Cellpose
      scale the image by 30 / diameter_px first, in both calls.

    Any other shape raises ValueError. The count holds for Cellpose-SAM models (the built-in and
    the fine-tuned germline models) under Cellpose 4.2; for another Cellpose it is an estimate."""
    dims = tuple(int(s) for s in shape)
    rescale = 30. / float(diameter_px) if diameter_px is not None and diameter_px > 0 else 1.0
    if planar:
        if len(dims) == 3 and dims[0] == 1:
            dims = dims[1:]
        if len(dims) != 2:
            raise ValueError(f"a planar Cellpose call takes (Y, X) or (1, Y, X); got shape {dims}")
        y, x = dims
        if rescale != 1.0:
            y, x = int(y * rescale), int(x * rescale)
        return tiles_along(y) * tiles_along(x)
    if len(dims) != 3:
        raise ValueError(f"a 3D Cellpose call takes (Z, Y, X); got shape {dims}")
    z, y, x = dims
    anisotropy = spacing[0] / spacing[1]
    if rescale != 1.0 or anisotropy != 1.0:
        z, y, x = int(z * anisotropy * rescale), int(y * rescale), int(x * rescale)
    tz, ty, tx = tiles_along(z), tiles_along(y), tiles_along(x)
    return z * ty * tx + y * tz * tx + x * tz * ty


def max_tiles() -> int | None:
    """The tile budget of the retry: CPU_RETRY_MAX_TILES unless $GERMQUANT_CPU_RETRY_MAX_TILES says
    otherwise. A whole number of 0 or more is the budget (0: never retry on the processor); the text
    ``unlimited`` gives None, no budget, which is the behaviour before this gate except that a
    MemoryError is still not retried. Any other value is reported with one warning and the default
    is used. Like GERMQUANT_DEVICE this is a property of the machine, read from the environment so
    that it enters no config hash and no record."""
    raw = (os.environ.get(ENV) or "").strip()
    if not raw:
        return CPU_RETRY_MAX_TILES
    if raw.lower() == "unlimited":
        return None
    if raw.isascii() and raw.isdigit():
        return int(raw)
    log.warning("%s=%r is not a whole number (0 or more) or 'unlimited'; using %d", ENV, raw,
                CPU_RETRY_MAX_TILES)
    return CPU_RETRY_MAX_TILES


def refusal(exc, shape, spacing, *, planar: bool = False, diameter_px: float | None = None,
            retry_device: str = "cpu") -> str | None:
    """Why the retry after ``exc`` is not started, or None when it is; the rules are in the module
    docstring. ``shape``, ``spacing``, ``planar`` and ``diameter_px`` describe the failed call as
    cellpose_tiles takes them. ``retry_device`` is the device the retry would run on,
    select_device("cpu"): an accelerator when $GERMQUANT_DEVICE names one, and then only a
    MemoryError is refused. An estimate that fails gives None, so the gate never puts an error of
    its own in the place of the retry."""
    if isinstance(exc, ImportError):
        return None
    if isinstance(exc, MemoryError):
        return _MEMORY_REASON
    if retry_device != "cpu":
        return None
    limit = max_tiles()
    if limit is None:
        return None
    try:
        tiles = cellpose_tiles(shape, spacing, planar=planar, diameter_px=diameter_px)
    except Exception:  # noqa: BLE001 - no estimate, no opinion: the retry runs as it always did
        return None
    if tiles <= limit:
        return None
    slow = ", which takes many hours to days on a processor" if tiles >= _MANY_HOURS_TILES else ""
    return (f"the CPU run would need about {tiles:,} Cellpose network tiles{slow}; a CPU retry is "
            f"started only for up to {limit:,} tiles ({ENV} changes the limit)")


def message(device, exc, why: str) -> str:
    """The text of CpuRetryDeclined: the device Cellpose failed on, its error (the type and the
    first line, see _short), the reason from ``refusal`` and what to do. The advice to free the
    graphics memory is given only for an out-of-memory error of the accelerator; any other error is
    reported with the limit alone. After a main memory error the advice is about main memory, and
    the processor is not offered, because it needs the same."""
    text = f"Cellpose failed on {device} ({_short(exc)}) and was not retried on the CPU: {why}."
    if isinstance(exc, MemoryError):
        return text + (" Either other programs hold the main memory (close them and run the image "
                       "again), or the image is too large for Cellpose on this computer (germquant "
                       "info FILE prints its size).")
    if _accelerator_out_of_memory(exc):
        text += (" Free the graphics memory (close Imaris and any other program that uses it) and "
                 "run the image again.")
    return text + " To use the processor on purpose, set GERMQUANT_DEVICE=cpu."


def _accelerator_out_of_memory(exc) -> bool:
    """Whether an error (not a MemoryError, which is main memory) says the accelerator ran out of
    memory: torch.OutOfMemoryError by its type name, a Metal or older CUDA RuntimeError by its
    text, and cuBLAS failing to allocate its workspace (CUBLAS_STATUS_ALLOC_FAILED)."""
    text = str(exc)
    return (type(exc).__name__.endswith("OutOfMemoryError") or "out of memory" in text.lower()
            or "CUBLAS_STATUS_ALLOC_FAILED" in text)


def _short(exc) -> str:
    """``Type: message`` with only the first line of the message, cut to 300 characters: the text
    ends up in one cell of batch_summary.csv."""
    lines = str(exc).strip().splitlines()
    first = lines[0].strip() if lines else ""
    if len(first) > 300:
        first = first[:300].rstrip() + "..."
    return f"{type(exc).__name__}: {first}" if first else type(exc).__name__
