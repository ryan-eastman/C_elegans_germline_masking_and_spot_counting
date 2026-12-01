"""What an image's header says before any pixel is read: stitched overview scans, and files that
hold several stage positions.

Why this exists. On 2026-11-17 a lab batch stalled for 13.5 hours on a stitched 10x overview of a
slide: an .nd2 with one plane and one channel, 36992 x 39440 pixels, whose file name matched none of
the name patterns in io.exclude_patterns. Cellpose failed on it on the graphics card and the same
model was started again on the processor. The header alone tells such a file from a z-stack, so it
is recognised here, from the dict the readers already return. The file name plays no part.

Rule O, overview scan. A file is taken for a stitched overview scan when all three hold:

1. its header shows one plane: the sizes have no Z axis (the nd2 package leaves out an axis of
   length 1) or a Z of 1 (what bioio writes). This is the definition of planar.one_plane_header;
   is_2d is not used;
2. that plane has OVERVIEW_MIN_PLANE_PX pixels or more (Y times X of the file itself, before
   --xy-stride and --z-range);
3. the recipe would segment that single plane as a z-stack: io.planar is unset or false,
   segmentation.nuclei.project is none, and segmentation.nuclei.labels_from is unset (a labels run
   never calls a segmenter, so it is left alone).

A missing or malformed fact never refuses. A header without sizes, without Y or X, with a size that
is not a whole number above zero, or one that is no mapping at all lets the file through, and the
file then behaves as it always has. The rule does not look at the name, the channels, the pixel
size, the objective, T, P, the segmentation method or the size of the file on disk. It does not
catch a stitched scan that was saved with a z axis, nor a single plane below the bound.

Rule P, several stage positions. An .nd2 whose sizes carry a P above 1 holds several stage
positions, and the reader takes the first (io/nd2_reader.read_stack, index 0). positions() and
multi_position_note() only announce that. The read does not change.

Who calls what. process_image builds header_check(cfg, path) and hands it to pipeline._read_input,
which calls it between the header read and the pixel read. So `germquant run`, the API and
`germquant project run` refuse an overview with InputRefused before a pixel is read and before a
model is resolved. `germquant run --t` is not refused up front (cli._series_refusal is unchanged):
each requested timepoint is refused through the same hook and recorded as failed in the series
record. batch.screen_headers applies the rule to the .nd2 files of a folder before the batch loop,
for `germquant batch` and workflow/Snakefile, reading the sizes alone through nd2_sizes.

Nothing here enters a config hash, a stage hash or a completion marker, and there is no config key
and no environment variable for the rule. The ways out are two keys that exist already, io.planar
and segmentation.nuclei.project (docs/PLANAR.md), which make the image a 2D image.

Importing this module loads no torch, dask, nd2 or bioio; nd2_sizes imports nd2 when it is called.
"""
from __future__ import annotations

import operator
from collections.abc import Mapping
from pathlib import Path

from .io.bioio_reader import UnsupportedImageError

# A single plane with at least this many pixels (Y times X) is taken for a stitched scan under a
# recipe that analyses z-stacks. Where the number comes from: on the 3D path the built-in Cellpose
# call turns every image row into a plane one pixel tall, pads it to 256 rows and holds one float32
# buffer of (Y, 3, 256, X + 16) for that pass, about 3 kB of main memory per pixel of a single
# plane. 20 megapixels therefore already mean about 57 GiB. A camera frame used for z-stacks is far
# smaller (2720 x 2720 = 7.4 megapixels on the lab's camera, 4096 x 4096 = 16.8), a 2 x 2 stitch of
# the lab frame has about 25 to 30 megapixels (5440 x 5440 = 29.6 without tile overlap), and the
# two overviews of the incident have 1368 and 1459. A code constant: it enters no hash and no
# record.
OVERVIEW_MIN_PLANE_PX = 20_000_000

# InputRefused.kind for rule O, and the first word of the reason a batch prints and records
KIND_OVERVIEW = "overview_scan"
_REASON_HEAD = KIND_OVERVIEW + ": "
_REASON_TAIL = ", not a z-stack"


class InputRefused(UnsupportedImageError):
    """An image refused from its header, before any pixel is read. ``kind`` says which rule refused
    it ("overview_scan"). It is an UnsupportedImageError, and so a ValueError: a caller that catches
    api.UnsupportedImageError sees it, `germquant run` prints it as "REFUSED: <message>" with exit
    code 2, and in a batch, a project run or a series it fails that one image, as any failed read
    does."""

    def __init__(self, message: str, kind: str):
        super().__init__(message)
        self.kind = kind

    def __reduce__(self):
        # both arguments, so the error survives a pickle (a run in a worker process) with its kind
        return type(self), (self.args[0] if self.args else "", self.kind)


def _sizes(meta):
    """The header's sizes mapping, or None when the header is no mapping or carries none."""
    sizes = meta.get("sizes") if isinstance(meta, Mapping) else None
    return sizes if isinstance(sizes, Mapping) else None


def _whole(value) -> int | None:
    """``value`` when it is a whole number above zero (an int or a numpy integer, not a bool), else
    None: None, text, a float, zero and a negative number (the nd2 package writes X as -1 for a
    missing width) are all facts the rules do not act on."""
    if isinstance(value, bool):
        return None
    try:
        n = operator.index(value)
    except TypeError:
        return None
    return n if n > 0 else None


def one_plane(meta) -> bool:
    """Whether the header ``meta`` describes one plane: its sizes have no Z axis, or a Z of 1. The
    same definition as planar.one_plane_header (a test keeps the two in step; planar is not imported
    here), except that this one never raises: a header without sizes, or with a Z that is no number,
    is not one plane."""
    sizes = _sizes(meta)
    if not sizes:
        return False
    z = sizes.get("Z")
    if z is None:
        return True
    try:
        return int(z) == 1
    except (TypeError, ValueError, OverflowError):
        return False


def overview_rule_applies(cfg) -> bool:
    """Condition 3 of rule O: whether the recipe ``cfg`` would segment a single plane as a z-stack,
    so that a very large one is a stitched scan it was not written for. True when io.planar is unset
    or false (the reading of planar.planar_setting), segmentation.nuclei.project is none (null,
    false or the text none in any letter case, the reading of planar.projection_settings) and
    segmentation.nuclei.labels_from is unset. False for a recipe that treats one plane as a 2D image
    (io.planar auto or true, a projection), for a labels run, for a malformed value of either key
    (the recipe check refuses that run itself) and on any error: the rule then stays out of the
    way."""
    try:
        planar = cfg.get("io.planar")
        if not (planar is None or planar is False):
            return False
        project = cfg.get("segmentation.nuclei.project", "none")
        if not (project is None or project is False or str(project).strip().lower() == "none"):
            return False
        return cfg.get("segmentation.nuclei.labels_from") is None
    except Exception:  # noqa: BLE001 - a recipe the rule cannot read is left alone, never refused
        return False


def _plane_text(y: int, x: int) -> str:
    return f"one plane of {y} x {x} pixels ({round(y * x / 1e6)} megapixels)"


def overview_reason(meta) -> str | None:
    """Why the header ``meta`` is taken for a stitched overview scan (conditions 1 and 2 of rule O),
    as the text a batch prints and records: "overview_scan: one plane of 36992 x 39440 pixels (1459
    megapixels), not a z-stack". None for every other header, and for one the rule cannot read (no
    sizes, no Y or X, a size that is not a whole number above zero); it never raises. Condition 3,
    the recipe, is overview_rule_applies."""
    try:
        sizes = _sizes(meta)
        if not sizes or not one_plane(meta):
            return None
        y, x = _whole(sizes.get("Y")), _whole(sizes.get("X"))
        if y is None or x is None or y * x < OVERVIEW_MIN_PLANE_PX:
            return None
        return f"{_REASON_HEAD}{_plane_text(y, x)}{_REASON_TAIL}"
    except Exception:  # noqa: BLE001 - a header the rule cannot read is let through, never refused
        return None


def positions(meta) -> int:
    """How many stage positions the header ``meta`` holds: the P of its sizes (an .nd2 of a
    multipoint acquisition), and 1 without a P or on any doubt (no sizes, a P that is not a whole
    number above zero)."""
    try:
        sizes = _sizes(meta)
        n = _whole(sizes.get("P", 1)) if sizes else None
    except Exception:  # noqa: BLE001 - on any doubt the file counts as one position
        return 1
    return n if n is not None else 1


def multi_position_note(name: str, n: int) -> str:
    """The warning for a file that holds ``n`` stage positions: what is read, what is not, and what
    to do about it."""
    rest = "the other one is not" if n == 2 else f"the other {n - 1} are not"
    return (f"{name} holds {n} stage positions (P = {n}). germquant reads one position per file: "
            f"only the first is analysed, under this file's name, and {rest}. Split the file into "
            f"one file per position and run those.")


def refusal_message(name: str, reason: str) -> str:
    """The text of InputRefused for an overview scan, from the file name and overview_reason's
    reason. It says what the header shows, where the bound lies, that nothing was read, and the two
    ways on: the z-stack files of the fields, or a recipe that takes one plane as a 2D image."""
    what = str(reason)
    if what.startswith(_REASON_HEAD):
        what = what[len(_REASON_HEAD):]
    if what.endswith(_REASON_TAIL):
        what = what[:-len(_REASON_TAIL)]
    bound = f"{OVERVIEW_MIN_PLANE_PX / 1e6:g}"
    return (f"{name} looks like a stitched overview scan, not a z-stack: {what}. This recipe "
            f"analyses z-stacks, and a single plane of {bound} megapixels or more is taken for a "
            f"stitched scan. No pixel was read. Give the z-stack files of the individual fields "
            f"instead. If this is one large 2D image that should be analysed, use a recipe that "
            f"sets io.planar, for example --profile generic_2d (docs/PLANAR.md).")


def header_check(cfg, path):
    """The check process_image hands to pipeline._read_input for this recipe and file, or None when
    rule O cannot act under the recipe (overview_rule_applies); such a run then makes exactly the
    reader calls it always has. The function returned takes the header dict, raises InputRefused
    (kind "overview_scan") when overview_reason gives a reason for it, and returns quietly for every
    other header."""
    if not overview_rule_applies(cfg):
        return None
    name = Path(path).name

    def check(meta) -> None:
        reason = overview_reason(meta)
        if reason:
            raise InputRefused(refusal_message(name, reason), KIND_OVERVIEW)

    return check


def nd2_sizes(path) -> dict:
    """The axis sizes of an .nd2 and nothing else, as ``{"sizes": {...}}``: all the batch screen
    needs of a header (batch.screen_headers). read_nd2_metadata also reads the voxel size, the
    channel names and one frame record per timepoint, which is too slow for a folder of time series;
    this opens the file, copies ND2File.sizes and closes it. nd2 is imported here, not with the
    module. Whatever the nd2 package raises for a file it cannot open (OSError for an empty or a
    foreign file) is passed on, and the screen then keeps that file."""
    import nd2

    with nd2.ND2File(str(path)) as f:
        return {"sizes": dict(f.sizes)}
