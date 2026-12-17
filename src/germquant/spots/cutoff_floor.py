"""A floor under SpotMAX's one-per-picture spot cutoff: the recipe keys spots.cutoff_floor_contrast and
spots.cutoff_fallback_contrast (set in config/config.yaml from config hash 421f8fa2a6b5; absent, there is no floor;
docs/BACKENDS.md, "Optional SpotMAX keys").

SpotMAX's semantic segmentation sets one cutoff per picture from the values inside the nuclei (with its default
aggregation, the max projection of the smoothed spot channel inside the nuclei) by an automatic method such as
threshold_triangle. On a picture whose spot channel is haze or noise that method can put the cutoff below the
typical nucleus, and then most of every nucleus passes: the counter floods (tens of thousands of candidates, up
to the flood guard's cap) or counts several times too many. The floor measures the cutoff against the picture:

    contrast = (cutoff - offset) / (median - offset)

where offset is the camera offset, the 0.5th percentile of the whole raw spot channel (signal_qc takes the same
percentile on a sub-sampled copy), and median is the median of the values the cutoff is computed from. When the
contrast is below ``floor`` the cutoff becomes offset + ``fallback`` * (median - offset); otherwise the automatic
cutoff is returned as the method computed it, to the bit. A picture whose median is not above the offset (no
signal at all) keeps its automatic cutoff: the ratio means nothing there.

The floor is meant for the picture where the automatic cutoff fails outright, not for tuning: where the
automatic cutoff works its contrast sits well above 1, so a floor of 1.0 leaves those pictures exactly as they
were. A fallback of 3.0 puts the cutoff at three times the nuclei's typical signal above the camera offset.

This module imports numpy only at call time and skimage only to resolve a method given by name, exactly as
SpotMAX resolves it (spotmax.filters._get_threshold_funcs: getattr(skimage.filters, name)).
"""
from __future__ import annotations

import math

# the stage flag a spot detection hands back when the floor replaced the cutoff (the calling stage raises it as
# spots:cutoff_floor_used=<contrast>, or spots_<name>:... for a spots instance)
FLAG = "cutoff_floor_used"
DEFAULT_FALLBACK = 3.0


def camera_offset(spot_img) -> float:
    """The 0.5th percentile of the whole raw spot channel, taken on the array as it is (before any float
    conversion)."""
    import numpy as np

    return float(np.percentile(np.asarray(spot_img), 0.5))


class FloorCutoff:
    """A cutoff function for SpotMAX's spots_semantic_segmentation (it accepts a callable as
    thresholding_method): the automatic method, with the floor of the module docstring under it. Every call
    is recorded in ``calls`` (median, offset, the automatic cutoff, its contrast, the cutoff returned, whether
    the floor applied)."""

    def __init__(self, method, offset: float, floor: float, fallback: float | None = None):
        if isinstance(method, str):
            import skimage.filters

            self.base = getattr(skimage.filters, method)
        elif callable(method):
            self.base = method
        else:
            raise TypeError(f"thresholding_method must be a skimage.filters name or a callable; got {method!r}")
        self.method = method if isinstance(method, str) else getattr(method, "__name__", type(method).__name__)
        self.offset = float(offset)
        self.floor = float(floor)
        self.fallback = DEFAULT_FALLBACK if fallback is None else float(fallback)
        self.calls: list[dict] = []

    def __call__(self, vals):
        import numpy as np

        auto = self.base(vals)                       # the method on SpotMAX's own values, as it would run
        v = np.asarray(vals, dtype=float)
        median = float(np.median(v)) if v.size else math.nan
        spread = median - self.offset
        rec = {"n_vals": int(v.size), "median": median, "offset": self.offset, "auto": float(auto),
               "contrast": math.nan, "cutoff": float(auto), "applied": False}
        if v.size and math.isfinite(spread) and spread > 0:
            rec["contrast"] = (float(auto) - self.offset) / spread
            if rec["contrast"] < self.floor:
                rec["cutoff"] = self.offset + self.fallback * spread
                rec["applied"] = True
        self.calls.append(rec)
        return rec["cutoff"] if rec["applied"] else auto

    @property
    def applied(self) -> bool:
        return any(c["applied"] for c in self.calls)

    def stage_flags(self) -> list[str]:
        """[FLAG=<lowest contrast that triggered>] when the floor applied on any call, else []."""
        hit = [c["contrast"] for c in self.calls if c["applied"]]
        return [f"{FLAG}={min(hit):.2f}"] if hit else []
