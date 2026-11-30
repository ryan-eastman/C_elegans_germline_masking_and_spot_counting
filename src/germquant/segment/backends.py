"""Pluggable nucleus segmentation backends (docs/BACKENDS.md).

A backend is any callable with this signature:

    backend(dna, spacing, *, model, diameter_um, device, cfg_section) -> labels

* ``dna``: the DNA (DAPI) channel as a (Z, Y, X) array, as read from the .nd2 (uint16 or float32).
* ``spacing``: (dz, dy, dx) voxel size in micrometres from the .nd2 metadata.
* ``model``: the resolved value of ``segmentation.nuclei.cellpose_model`` (a model file path, resolved
  against the repository or ``$GERMQUANT_MODELS``, or a bare built-in name such as 'cpsam'). A backend
  may use it as its own model reference or ignore it.
* ``diameter_um``: ``segmentation.nuclei.diameter_um``, the expected nucleus diameter.
* ``device``: ``segmentation.nuclei.device`` ('cuda' | 'mps' | 'cpu' | 'auto' | None). None means
  auto; ``$GERMQUANT_DEVICE`` overrides it (``germquant.device.select_device``).
* ``cfg_section``: a copy of the whole ``segmentation.nuclei`` config section, so a backend can read
  keys of its own without a change to this package.
* returns an integer label image of shape (Z, Y, X): 0 is background, every nucleus one label.

``segment_nuclei`` applies the minimum-volume filter and the consecutive relabel afterwards, exactly as
it always has for the Cellpose path, so a backend only produces instance labels. Built-ins: 'cellpose'
(the Cellpose-SAM path with the explicit device and the CPU retry), 'classical' (the spacing-aware
watershed) and 'nuclei3d' (EXPERIMENTAL: the in-house 3D U-Net of segment/nuclei3d, selected only by
``segmentation.nuclei.backend: nuclei3d``). A backend callable may carry a ``provenance(cfg_section)``
attribute; ``backend_provenance`` reads it (nuclei3d: its model file's sha256), and the pipeline adds a
non-empty record to the segment stage sub-hash and the run manifest, so the default run is unchanged.
A backend callable may also carry ``planar_ok = True`` (cellpose and classical do; docs/PLANAR.md): in a
projected or single-plane run it then receives one plane as a (1, Y, X) array with the extra keyword
``planar=True`` and returns (1, Y, X) labels; a backend without the attribute never sees that keyword, and
``germquant.planar.check_planar`` refuses it in such a run.
An installed package adds a backend by declaring an entry point in the group
``germquant.segment_backends``; the entry point's name is the backend name. A backend that fails to
load is logged and skipped, never fatal, so a broken plugin cannot stop a run that does not use it.
"""
from __future__ import annotations

import logging
from collections.abc import Callable
from importlib import metadata

import numpy as np

log = logging.getLogger(__name__)

ENTRY_POINT_GROUP = "germquant.segment_backends"
DEFAULT_BACKEND = "cellpose"

Backend = Callable[..., np.ndarray]


class UnknownBackendError(LookupError):
    """A backend name that is neither built in, registered in this process, nor provided by an
    installed package's entry point."""


# ---- the two built-ins ----------------------------------------------------------------------

def cellpose_backend(dna, spacing, *, model, diameter_um, device, cfg_section, planar=False) -> np.ndarray:
    """The Cellpose-SAM path: ``nuclei._cellpose`` with the explicit device from ``germquant.device``
    (honours ``$GERMQUANT_DEVICE``) and, when the accelerator fails (out of memory, an operator
    Metal cannot run), one retry on the CPU if the call is small enough for one (below).
    ``cfg_section`` is read for one opt-in key only,
    ``cellpose.object_diameter_um``; every other Cellpose knob is an argument. The first call is the old
    line exactly (rule R3); only after a CPU retry is "cpu" recorded in
    ``germquant.device.SEGMENT_DEVICE_USED``, which a pack run reports as post_run.segment_device_used.

    The gate of the retry (``segment/cpu_retry.py``). After a failure on an accelerator the same
    call runs once more on the CPU only when that is worth starting: for at most 2,000 Cellpose
    network tiles ($GERMQUANT_CPU_RETRY_MAX_TILES changes the limit), which a 2D call on a camera
    frame or a small crop is and a full-size z-stack, about 94,000 tiles, is not; and never after a
    MemoryError, because the CPU run needs the same main memory. Otherwise one warning says why and
    ``CpuRetryDeclined`` leaves the backend, which segment_nuclei and planar.segment_planar re-raise
    under every method: the image fails, and method auto does not go on with the classical
    watershed. The tile budget applies when the retry would run on the CPU; with $GERMQUANT_DEVICE
    set to an accelerator the second attempt runs there, as before. An ImportError takes the old
    path as well.

    Two opt-in branches (docs/PLANAR.md), both taken by ``_cellpose_opt_in`` with the same CPU retry and
    the same device record: ``planar=True`` (a projected or single-plane run hands over one plane,
    (1, Y, X)) runs the 2D call ``nuclei._cellpose_2d``, and ``segmentation.nuclei.cellpose.object_diameter_um``
    passes Cellpose diameter = d / dy pixels in the 2D and the 3D call. Without both, the call is exactly
    today's: a call with neither ``planar`` nor a ``cellpose:`` mapping in the section runs only the lines
    that follow the opt-in block."""
    from ..device import select_device
    from . import nuclei  # looked up at call time, so a test can monkeypatch nuclei._cellpose

    if planar or (cfg_section or {}).get("cellpose") is not None:
        diameter_px = object_diameter_px(cfg_section, spacing)
        if planar or diameter_px is not None:
            return _cellpose_opt_in(dna, spacing, model=model, diameter_um=diameter_um, device=device,
                                    planar=bool(planar), diameter_px=diameter_px)
    _ = cfg_section
    try:
        return nuclei._cellpose(dna, spacing, model, diameter_um, device_pref=device)
    except Exception as e:  # accelerator trouble: the same model on the CPU first
        if select_device(device) == "cpu":
            raise
        from . import cpu_retry              # the gate: is the retry on the CPU worth starting?

        # an accelerator when $GERMQUANT_DEVICE names one (quiet: the line above has warned)
        retry_dev = select_device("cpu", quiet=True)
        why = cpu_retry.refusal(e, np.shape(dna), spacing, retry_device=retry_dev)
        if why:
            failed_on = select_device(device)
            log.warning("Cellpose failed on %s (%s: %s); not retrying on the CPU: %s", failed_on,
                        type(e).__name__, e, why)
            raise cpu_retry.CpuRetryDeclined(cpu_retry.message(failed_on, e, why)) from e
        log.warning("Cellpose failed on %s (%s: %s); retrying on the CPU.", select_device(device),
                    type(e).__name__, e)
        labels = nuclei._cellpose(dna, spacing, model, diameter_um, device_pref="cpu")
        from ..device import record_segment_device

        record_segment_device("cpu")              # the device Cellpose finally ran on (a record only)
        return labels


def object_diameter_px(cfg_section: dict | None, spacing) -> float | None:
    """Cellpose's diameter in pixels from ``segmentation.nuclei.cellpose.object_diameter_um`` (a recipe key,
    code default null): d / dy, with dy the pixel size after xy_stride. None when unset, so the Cellpose
    calls stay exactly today's. A malformed value (not a positive number, or a ``cellpose:`` entry that is
    not a mapping) raises ValueError naming the key (germquant.recipe_keys). process_image runs the same
    check before any stage, because under method auto the segment stage would turn this error into the
    classical fallback. Cellpose 4 then rescales the image by 30 / diameter, for objects outside
    Cellpose-SAM's native size range."""
    from ..recipe_keys import object_diameter_um

    d = object_diameter_um(cfg_section)
    return None if d is None else d / float(spacing[1])


def _cellpose_opt_in(dna, spacing, *, model, diameter_um, device, planar: bool, diameter_px: float | None):
    """The opt-in branch of cellpose_backend: the 2D call of a projected or single-plane run (``planar``,
    ``nuclei._cellpose_2d`` on the one plane of the (1, Y, X) input, returning (1, Y, X) labels) and/or the
    object diameter (``diameter_px``, passed as Cellpose's diameter). The same retry on the CPU as the
    default branch when the accelerator fails, behind the same gate (``cpu_retry.refusal``, here
    with the tile count of the 2D call or of the rescaled image): a call beyond the tile budget and
    a MemoryError are not retried and leave as ``CpuRetryDeclined``."""
    from ..device import select_device
    from . import nuclei  # looked up at call time, so a test can monkeypatch the Cellpose calls

    if planar:
        arr = np.asarray(dna)
        if arr.ndim != 3 or arr.shape[0] != 1:
            raise ValueError(f"a planar Cellpose call takes one plane as (1, Y, X); got shape {arr.shape}")

    def call(device_pref):
        if planar:
            return nuclei._cellpose_2d(arr[0], model, device_pref=device_pref, diameter_px=diameter_px)
        return nuclei._cellpose(dna, spacing, model, diameter_um, device_pref=device_pref, diameter_px=diameter_px)

    try:
        return call(device)
    except Exception as e:  # accelerator trouble: the same model on the CPU first
        if select_device(device) == "cpu":
            raise
        from . import cpu_retry              # the gate: is the retry on the CPU worth starting?

        # an accelerator when $GERMQUANT_DEVICE names one (quiet: the line above has warned)
        retry_dev = select_device("cpu", quiet=True)
        why = cpu_retry.refusal(e, np.shape(dna), spacing, planar=planar, diameter_px=diameter_px,
                                retry_device=retry_dev)
        if why:
            failed_on = select_device(device)
            log.warning("Cellpose failed on %s (%s: %s); not retrying on the CPU: %s", failed_on,
                        type(e).__name__, e, why)
            raise cpu_retry.CpuRetryDeclined(cpu_retry.message(failed_on, e, why)) from e
        log.warning("Cellpose failed on %s (%s: %s); retrying on the CPU.", select_device(device),
                    type(e).__name__, e)
        labels = call("cpu")
        from ..device import record_segment_device

        record_segment_device("cpu")              # the device Cellpose finally ran on (a record only)
        return labels


def classical_backend(dna, spacing, *, model, diameter_um, device, cfg_section, planar=False) -> np.ndarray:
    """The spacing-aware watershed (``nuclei._classical``): a baseline that needs no GPU and no model.
    ``model``, ``device`` and ``cfg_section`` are unused, and so is ``planar``: the watershed runs unchanged
    on the one plane of a (1, Y, X) input (docs/PLANAR.md)."""
    from . import nuclei

    _ = (model, device, cfg_section, planar)
    return nuclei._classical(dna, spacing, diameter_um)


def nuclei3d_backend(dna, spacing, *, model, diameter_um, device, cfg_section) -> np.ndarray:
    """EXPERIMENTAL in-house 3D U-Net (segment/nuclei3d, ``segmentation.nuclei.nuclei3d.model``); never the
    default. ``model`` (the Cellpose model key) and ``diameter_um`` are unused."""
    from .nuclei3d.backend import segment_nuclei3d

    _ = (model, diameter_um)
    return segment_nuclei3d(dna, spacing, device=device, cfg_section=cfg_section)


def _nuclei3d_provenance(cfg_section: dict) -> dict:
    from .nuclei3d.backend import nuclei3d_provenance

    return nuclei3d_provenance(cfg_section)


# the model file's sha256 enters the segment stage sub-hash and the run manifest (backend_provenance)
nuclei3d_backend.provenance = _nuclei3d_provenance
# 2D objects (docs/PLANAR.md): a backend that declares planar_ok gets planar=True and one plane as (1, Y, X)
# in a projected or single-plane run; nuclei3d does not declare it and is refused there (planar.check_planar)
cellpose_backend.planar_ok = True
classical_backend.planar_ok = True

_BUILTINS: dict[str, Backend] = {"cellpose": cellpose_backend, "classical": classical_backend,
                                 "nuclei3d": nuclei3d_backend}
_REGISTRY: dict[str, Backend] = dict(_BUILTINS)
_SOURCES: dict[str, str] = {name: "built-in" for name in _BUILTINS}
_FAILED: dict[str, str] = {}      # entry points that could not be loaded, name -> reason (for error messages)
_STATE: dict[str, bool] = {"discovered": False}      # entry points are scanned once per process


# ---- the registry ---------------------------------------------------------------------------

def register_backend(name: str, fn: Backend, *, replace: bool = False) -> None:
    """Make ``fn`` available as backend ``name`` in this process (an installed package does this
    through its entry point; call it directly from a script, a notebook or a test). Registering a name
    twice is an error unless ``replace=True``, which also lets a test stand in for a built-in."""
    if not isinstance(name, str):
        raise TypeError(f"a backend name must be a string, got {type(name).__name__}")
    name = name.strip()
    if not name:
        raise ValueError("a backend name must not be empty")
    if not callable(fn):
        raise TypeError(f"backend {name!r} must be a callable, got {type(fn).__name__}")
    if name in _REGISTRY and not replace:
        raise ValueError(f"backend {name!r} is already registered ({_SOURCES.get(name, 'registered')}); "
                         f"pass replace=True to override it")
    _REGISTRY[name] = fn
    _SOURCES[name] = "registered"


def unregister_backend(name: str) -> None:
    """Undo ``register_backend``. A built-in name goes back to its built-in implementation; it is
    never removed."""
    if name in _BUILTINS:
        _REGISTRY[name] = _BUILTINS[name]
        _SOURCES[name] = "built-in"
        return
    if name not in _REGISTRY:
        raise UnknownBackendError(_unknown_message(name))
    del _REGISTRY[name]
    del _SOURCES[name]


def get_backend(name: str | None = None) -> Backend:
    """The callable registered as ``name`` (None or '' means the default, 'cellpose'): a built-in, a
    backend registered in this process, or an installed package's entry point (discovered on the first
    call). An unknown name raises ``UnknownBackendError`` naming what is available; it is never
    silently replaced by another backend."""
    discover_entry_points()
    key = _normalise(name)
    try:
        return _REGISTRY[key]
    except KeyError:
        raise UnknownBackendError(_unknown_message(key)) from None


def list_backends() -> list[str]:
    """Sorted names of every available backend (built-ins, registered, installed entry points)."""
    discover_entry_points()
    return sorted(_REGISTRY)


def declared_backend_names() -> list[str]:
    """Sorted names of every backend this environment declares, WITHOUT loading any: the built-ins, the
    ones registered in this process and the entry-point names read from the installed packages' metadata
    (importlib.metadata; no module is imported, so nothing pulls in torch or CuPy). pack status checks a
    pack's needed backends with it (docs/DESIGN_system_packs.md, section 5.1). A declared entry point may
    still fail to load when it is used; get_backend reports that."""
    names = set(_REGISTRY)
    try:
        names |= {str(ep.name).strip() for ep in _iter_entry_points()}
    except Exception as e:  # noqa: BLE001 - a damaged installation must not stop a listing
        log.warning("could not read the %r entry points (%s: %s)", ENTRY_POINT_GROUP, type(e).__name__, e)
    return sorted(n for n in names if n)


def backend_provenance(name: str | None, cfg_section: dict | None) -> dict:
    """What a backend records about itself before any pixel is read, through the optional
    ``provenance(cfg_section) -> dict`` attribute of its callable (nuclei3d: its model file and sha256).
    {} for a backend without the attribute (cellpose, classical), for an unknown name (the segment stage
    raises its own error) and when the hook returns nothing; a failing hook is logged and recorded as
    ``provenance_error``, never raised."""
    try:
        fn = get_backend(name)
    except UnknownBackendError:
        return {}
    hook = getattr(fn, "provenance", None)
    if hook is None:
        return {}
    key = _normalise(name)
    try:
        rec = hook(dict(cfg_section or {}))
    except Exception as e:  # noqa: BLE001 - provenance is a record, it must not stop a run
        log.warning("segmentation backend %r: provenance hook failed (%s: %s)", key, type(e).__name__, e)
        return {"backend": key, "provenance_error": f"{type(e).__name__}: {e}"}
    return dict(rec) if rec else {}


def backend_sources() -> dict[str, str]:
    """``{name: origin}`` for every available backend: 'built-in', 'registered' (register_backend in
    this process) or 'entry point module:attr' (an installed package)."""
    discover_entry_points()
    return {name: _SOURCES[name] for name in sorted(_REGISTRY)}


def discover_entry_points(*, force: bool = False) -> dict[str, str]:
    """Register the backends that installed packages declare under ``ENTRY_POINT_GROUP``.

    Runs once per process, lazily on the first lookup; ``force=True`` scans again (for a package
    installed after the first lookup). Returns ``{backend name: 'module:attr'}`` for the entry points
    this call loaded. A load failure (import error, missing attribute, not a callable) is logged with
    the entry point's origin and skipped, never raised, so a broken plugin cannot stop a run that does
    not use it. A name that is already registered (a built-in, or one registered earlier in this
    process) keeps its implementation and the entry point is skipped with a warning.
    """
    if _STATE["discovered"] and not force:
        return {}
    _STATE["discovered"] = True
    loaded: dict[str, str] = {}
    try:
        eps = _iter_entry_points()
    except Exception as e:  # noqa: BLE001 - a damaged installation must not stop the run
        log.warning("could not read the %r entry points (%s: %s); only the built-in segmentation "
                    "backends are available", ENTRY_POINT_GROUP, type(e).__name__, e)
        return loaded
    for ep in eps:
        name = str(ep.name).strip()
        origin = f"entry point {ep.value}"
        if name in _REGISTRY:
            if _SOURCES.get(name) != origin:          # a forced rescan meets its own earlier loads
                log.warning("segmentation backend %r (%s) is already registered as %s; keeping that one",
                            name, ep.value, _SOURCES.get(name))
            continue
        try:
            fn = ep.load()
        except Exception as e:  # noqa: BLE001 - never fatal: logged, and that backend is unavailable
            log.warning("segmentation backend %r (%s) failed to load and is unavailable: %s: %s",
                        name, ep.value, type(e).__name__, e)
            _FAILED[name] = f"{ep.value}: {type(e).__name__}: {e}"
            continue
        if not callable(fn):
            log.warning("segmentation backend %r (%s) is not callable and is unavailable", name, ep.value)
            _FAILED[name] = f"{ep.value}: not callable"
            continue
        _REGISTRY[name] = fn
        _SOURCES[name] = origin
        loaded[name] = ep.value
    return loaded


def _iter_entry_points() -> list:
    """The installed entry points of our group (a seam for tests)."""
    return list(metadata.entry_points(group=ENTRY_POINT_GROUP))


def _normalise(name) -> str:
    if name is None:
        return DEFAULT_BACKEND
    key = str(name).strip()
    return key or DEFAULT_BACKEND


def _unknown_message(name) -> str:
    failed = ""
    if _FAILED:
        failed = (" Installed backends that failed to load: "
                  + "; ".join(f"{k} ({v})" for k, v in sorted(_FAILED.items())) + ".")
    return (f"unknown nucleus segmentation backend {name!r}; available: {', '.join(sorted(_REGISTRY))}.{failed} "
            f"Check the spelling of segmentation.nuclei.backend; a third-party backend must be installed "
            f"in this Python environment and declare an entry point in the group {ENTRY_POINT_GROUP!r} "
            f"(docs/BACKENDS.md).")
