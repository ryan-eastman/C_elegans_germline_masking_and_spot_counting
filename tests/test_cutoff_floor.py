"""The floor under SpotMAX's per-picture spot cutoff (spots/cutoff_floor.py; recipe keys
spots.cutoff_floor_contrast and spots.cutoff_fallback_contrast, docs/BACKENDS.md).
config/config.yaml sets it (1.0 and 3.0) since config hash 421f8fa2a6b5;
config/profiles/spotmax_8666f07.yaml, the previous default, has none.

Unit tests of the cutoff function, the real SpotMAX chain on planted foci (a floor that does not apply leaves
every table as it was; one that applies raises the stage flag and lifts the cutoff), the recipe
checks, and pipeline runs that carry the flag into qc_flags."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from test_end_to_end import CHANNELS, SPACING, _synthetic_stack
from test_pack_knobs import _planted_foci

from germquant import pipeline, recipe_keys
from germquant.config import load_config
from germquant.spots.cutoff_floor import FLAG, FloorCutoff, camera_offset
from germquant.spots.detect import detect_spots_spotmax


class _Cfg:
    def __init__(self, data):
        self.data = data

    def get(self, dotted, default=None):
        node = self.data
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                return default
            node = node[part]
        return node


# ---- the cutoff function ----------------------------------------------------------------------------------

def test_a_cutoff_above_the_floor_is_returned_as_the_method_gave_it():
    sentinel = np.float32(123.456)
    fc = FloorCutoff(lambda v: sentinel, offset=100.0, floor=1.0)
    vals = np.array([110.0, 120.0, 130.0], np.float32)          # median 120: contrast (123.456 - 100) / 20 > 1
    assert fc(vals) is sentinel
    (rec,) = fc.calls
    assert not rec["applied"] and rec["median"] == 120.0 and math.isclose(rec["contrast"], 23.456 / 20, rel_tol=1e-6)
    assert not fc.applied and fc.stage_flags() == []


def test_a_cutoff_below_the_floor_becomes_the_fallback():
    fc = FloorCutoff(lambda v: 105.0, offset=100.0, floor=1.0)    # contrast 5 / 20 = 0.25
    assert fc(np.array([110.0, 120.0, 130.0])) == 100.0 + 3.0 * 20.0
    assert fc.applied and fc.stage_flags() == [f"{FLAG}=0.25"]
    fc2 = FloorCutoff(lambda v: 105.0, offset=100.0, floor=1.0, fallback=2.0)
    assert fc2(np.array([110.0, 120.0, 130.0])) == 140.0


def test_no_signal_above_the_offset_keeps_the_automatic_cutoff():
    fc = FloorCutoff(lambda v: 90.0, offset=100.0, floor=1.0)
    assert fc(np.array([95.0, 99.0, 100.0])) == 90.0
    assert not fc.applied and math.isnan(fc.calls[0]["contrast"])


def test_a_method_name_resolves_as_spotmax_resolves_it():
    import skimage.filters

    vals = np.random.default_rng(3).gamma(2.0, 50.0, 5000) + 100.0
    fc = FloorCutoff("threshold_otsu", offset=float(vals.min()), floor=0.0)
    assert fc(vals) == skimage.filters.threshold_otsu(vals)
    assert fc.method == "threshold_otsu"
    with pytest.raises(TypeError):
        FloorCutoff(3, offset=0.0, floor=1.0)


def test_triangle_collapses_on_haze_and_the_floor_catches_it():
    """A nucleus channel that is mostly flat haze with a long dim tail: the triangle method takes the long
    side of the histogram and puts the cutoff under the median, the failure the floor is for."""
    from skimage.filters import threshold_triangle

    rng = np.random.default_rng(0)
    vals = np.concatenate([rng.normal(1000.0, 15.0, 20000), np.linspace(120.0, 980.0, 6000)])
    offset, median = 100.0, float(np.median(vals))
    assert threshold_triangle(vals) < median                   # the collapse itself
    fc = FloorCutoff("threshold_triangle", offset=offset, floor=1.0)
    assert fc(vals) == pytest.approx(offset + 3.0 * (median - offset))
    assert fc.calls[0]["contrast"] < 1.0


def test_the_camera_offset_is_the_half_percentile_of_the_raw_array():
    img = np.arange(1000, dtype=np.uint16).reshape(10, 10, 10)
    assert camera_offset(img) == float(np.percentile(img, 0.5))


# ---- the real SpotMAX chain ------------------------------------------------------------------------------

PARAMS = dict(spot_radius_um=0.25, gauss_sigma_um=0.08, thresholding_method="threshold_triangle",
              effect_size_min=0.0, merge_z_columns=True)


def test_a_floor_that_does_not_apply_leaves_the_tables_exactly_as_they_were():
    pytest.importorskip("spotmax")
    img, labels, sp = _planted_foci(seed=9)
    ref = detect_spots_spotmax(img, labels, sp, **PARAMS)
    got = detect_spots_spotmax(img, labels, sp, cutoff_floor_contrast=1.0, **PARAMS)
    assert len(ref[0]) > 0
    pd.testing.assert_frame_equal(got[0], ref[0])
    pd.testing.assert_frame_equal(got[1], ref[1])
    assert "stage_flags" not in got[0].attrs and "stage_flags" not in got[1].attrs


def test_a_floor_that_applies_lifts_the_cutoff_and_flags_both_tables(caplog):
    pytest.importorskip("spotmax")
    img, labels, sp = _planted_foci(seed=9)
    ref = detect_spots_spotmax(img, labels, sp, **PARAMS)
    with caplog.at_level("WARNING"):
        got = detect_spots_spotmax(img, labels, sp, cutoff_floor_contrast=50.0, cutoff_fallback_contrast=50.0,
                                   **PARAMS)
    assert len(got[0]) < len(ref[0])
    for table in got:
        (flag,) = table.attrs["stage_flags"]
        assert flag.startswith(f"{FLAG}=")
    assert "spot cutoff floor applied" in caplog.text


def test_the_spotmax_backend_forwards_the_keys_only_when_set(monkeypatch):
    from germquant.spots import backends as B
    from germquant.spots import detect as SD

    seen: list[dict] = []

    def spy(image, labels, spacing, **kw):
        seen.append(kw)
        return SD._empty(labels, kw.get("marker", "RAD-51"), "spotmax")

    monkeypatch.setattr(SD, "detect_spots_spotmax", spy)
    labels = np.zeros((2, 4, 4), np.int32)
    section = dict(SD.SPOTMAX_DEFAULTS)
    B._spotmax_backend(np.zeros((2, 4, 4)), labels, (1, 1, 1), cfg_section=section, marker="RAD-51")
    B._spotmax_backend(np.zeros((2, 4, 4)), labels, (1, 1, 1), marker="RAD-51",
                       cfg_section={**section, "cutoff_floor_contrast": 1.0, "cutoff_fallback_contrast": None})
    assert "cutoff_floor_contrast" not in seen[0]
    assert seen[1]["cutoff_floor_contrast"] == 1.0 and "cutoff_fallback_contrast" not in seen[1]


# ---- recipe checks ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("spots", [
    {}, {"cutoff_floor_contrast": 1.0}, {"cutoff_floor_contrast": 1}, {"cutoff_floor_contrast": None},
    {"cutoff_floor_contrast": 1.0, "cutoff_fallback_contrast": 3.0},
    {"cutoff_floor_contrast": 2.0, "cutoff_fallback_contrast": 2.0},
    {"cutoff_floor_contrast": 1.0, "instances": [{"name": "f2", "role": "foci2", "cutoff_fallback_contrast": 2.0}]},
])
def test_valid_floor_settings_pass(spots):
    assert recipe_keys.problems(_Cfg({"spots": spots})) == []


@pytest.mark.parametrize("spots, fragment", [
    ({"cutoff_floor_contrast": 0}, "spots.cutoff_floor_contrast must be a positive number"),
    ({"cutoff_floor_contrast": -1.0}, "spots.cutoff_floor_contrast must be a positive number"),
    ({"cutoff_floor_contrast": "1.0"}, "a quoted value is text"),
    ({"cutoff_floor_contrast": True}, "spots.cutoff_floor_contrast must be a positive number"),
    ({"cutoff_fallback_contrast": 3.0}, "the fallback only applies under a floor"),
    ({"cutoff_floor_contrast": 2.0, "cutoff_fallback_contrast": 1.5}, "must be at least"),
    ({"instances": [{"name": "f2", "role": "foci2", "cutoff_fallback_contrast": 3.0}]},
     "spots.instances[0].cutoff_fallback_contrast is set but"),
])
def test_bad_floor_settings_are_refused(spots, fragment):
    found = recipe_keys.problems(_Cfg({"spots": spots}))
    assert len(found) == 1 and fragment in found[0], found


# ---- the pipeline ----------------------------------------------------------------------------------------

@pytest.fixture
def hazy_reader(monkeypatch):
    """test_end_to_end's synthetic gonad with a camera offset and a haze in the nuclei on the RAD-51 channel
    (its own RAD-51 channel is zero outside the foci, so the floor would see no signal and stand aside)."""
    stack = _synthetic_stack()
    rng = np.random.default_rng(1)
    rad = stack.data[2]
    rad += 100.0 + rng.normal(0.0, 3.0, rad.shape).astype(np.float32)
    rad += np.where(stack.data[0] > 300.0, 200.0, 0.0).astype(np.float32)
    meta = {"sizes": {"C": 3, "Z": 20, "Y": 80, "X": 320}, "spacing": SPACING,
            "spacing_ok": True, "channel_names": CHANNELS, "dtype": "float32", "is_2d": False}
    monkeypatch.setattr(pipeline, "read_nd2_metadata", lambda *a, **k: meta)
    monkeypatch.setattr(pipeline, "read_stack", lambda *a, **k: stack)


ROOT = Path(__file__).resolve().parents[1]
PREVIOUS_DEFAULT = ROOT / "config" / "profiles" / "spotmax_8666f07.yaml"


def test_the_default_sets_the_floor_and_the_previous_default_has_none():
    spots = load_config(ROOT / "config" / "config.yaml").get("spots")
    assert spots["cutoff_floor_contrast"] == 1.0 and spots["cutoff_fallback_contrast"] == 3.0
    previous = load_config(PREVIOUS_DEFAULT).get("spots")
    assert "cutoff_floor_contrast" not in previous and "cutoff_fallback_contrast" not in previous


def test_the_flag_reaches_the_run_and_spotmax_8666f07_has_none(tmp_path, hazy_reader):
    """The hazy gonad: spotmax_8666f07.yaml (no floor) raises no flag; the same recipe with a floor
    forced high (50 / 50) raises it. Under config/config.yaml (floor 1.0, fallback 3.0) the floor
    stands aside on this gonad: a regression pin, not a check of correctness."""
    pytest.importorskip("spotmax")
    flags = {}
    for name, path, extra in (("previous", PREVIOUS_DEFAULT, {}),
                              ("floor", PREVIOUS_DEFAULT, {"cutoff_floor_contrast": 50.0,
                                                           "cutoff_fallback_contrast": 50.0}),
                              ("default", ROOT / "config" / "config.yaml", {})):
        cfg = load_config(path)
        cfg._data["segmentation"]["nuclei"]["method"] = "classical"
        for k, v in extra.items():
            cfg.set(f"spots.{k}", v)
        res = pipeline.process_image("20251105_n2_nohs_HERM_001.nd2", cfg, tmp_path / name, prov=None)
        flags[name] = [f for f in res["qc_flags"] if f.startswith("spots:")]
    assert not any(FLAG in f for f in flags["previous"])
    assert any(f.startswith(f"spots:{FLAG}=") for f in flags["floor"])
    assert not any(FLAG in f for f in flags["default"]), flags["default"]
