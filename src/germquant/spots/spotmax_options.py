"""The SpotMAX chain with the optional keys of a pack recipe (docs/DESIGN_system_packs.md section 4.7,
docs/BACKENDS.md; tranche 5 package P2a), and its single-plane mode (package P2b, docs/PLANAR.md).

detect.detect_spots_spotmax branches here, at its top, only when one of detect.SPOTMAX_OPTIONAL_KEYS
(spot_radius_z_um, remove_hot_pixels, sharpen) is given, or when the call is planar (one (1, Y, X) plane).
Its own body, the validated default chain, is not edited, and this code lives in a module of its own (design
rule R3: new code in new modules). The chain repeats the default body's steps and calls the same helpers of
the detect module (the flood guard _cap_candidates, the z-split merge _merge_z_columns, _empty and
_finish_tables), looked up on that module at call time, so a fix there reaches both chains.
tests/test_pack_knobs.py spies on every SpotMAX call and on those helpers, and checks with the real SpotMAX
that neutral option values give the default body's tables; tests/test_planar_spots.py spies on the planar
mode's calls the same way and runs it on a synthetic plane with the real SpotMAX.
"""
from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from . import detect as _detect

log = logging.getLogger(__name__)


def spotmax_chain_with_options(
    spot_img, labels, spacing, *, marker, spot_radius_um, gauss_sigma_um, thresholding_method, effect_size_metric,
    effect_size_min, merge_z_columns, z_merge_gap_um, z_merge_valley_frac, max_spot_candidates,
    spot_radius_z_um=None, remove_hot_pixels=None, sharpen=None, planar=False,
    cutoff_floor_contrast=None, cutoff_fallback_contrast=None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """detect_spots_spotmax with the optional keys of a pack recipe (SPOTMAX_OPTIONAL_KEYS; None = absent).
    The steps are those of the default body (preprocess, semantic segmentation, peak detection with the
    replica filter, nucleus assignment, flood guard, features, z-split merge, effect-size filter, tables);
    only these differ:

    * ``spot_radius_z_um``: radii_px = (rz, r, r) / spacing instead of r / spacing, for every SpotMAX call;
    * ``remove_hot_pixels``: passed to preprocess_image as do_remove_hot_pixels;
    * ``sharpen``: as SpotMAX core does it (core.py, sharpen_spots and spots_detection). The preprocessed image
      (hot pixels and smoothing) stays ``pre``; its sharpened copy (spotmax.filters.DoG_spots with the radii
      and the object labels) feeds the semantic segmentation and the peak detection and goes to
      spots_calc_features_and_filter as sharp_spots_image, while ``pre`` stays that call's image. SpotMAX
      then computes the spot-versus-background effect size on the sharpened image (spotmax/pipe.py in 1.3.1:
      "When comparing to the background we use the sharpened image"), so effect_size and effect_size_min
      are on the DoG scale, as in the authors' runs; the other intensity features and the z-merge valley
      test stay on ``pre``, and the flood guard ranks candidates by the raw image, as in the default body.

    * ``cutoff_floor_contrast`` (and ``cutoff_fallback_contrast``, 3.0 when absent): a floor under the
      picture's automatic cutoff (spots/cutoff_floor.py). The cutoff method is wrapped in a FloorCutoff,
      which returns the method's own cutoff unless it lies below the floor, measured against the camera
      offset and the median of the values the cutoff is computed from. When the floor applied, both tables
      carry the stage flag ``cutoff_floor_used=<contrast>`` in attrs["stage_flags"] and a warning is logged.

    With every option at its neutral value (spot_radius_z_um equal to spot_radius_um, remove_hot_pixels and
    sharpen false, no cutoff floor) the tables equal the default body's, which tests/test_pack_knobs.py checks.

    ``planar=True`` (detect_spots_spotmax(planar=True), single-plane runs; tranche 5 package P2b, design 4.7)
    runs the chain on one (1, Y, X) plane with dy and dx from ``spacing`` and the dz passed ignored: radii_px
    (detect.PLANAR_RZ_PX, r / dy, r / dx), the Gaussian sigma over min(dy, dx), the features spacing (1.0, dy,
    dx), which also scales the tables (every z_um is 0.0), and no z-split merge, whatever merge_z_columns says.
    remove_hot_pixels and sharpen apply as above; spot_radius_z_um has no meaning on one plane and is ignored,
    with a warning. With planar False, the default, the chain runs exactly as before (its old lines are the
    else branch)."""
    import spotmax.pipe as P

    from .peak_filter import fast_min_distance_filter

    sp = np.asarray(spacing, dtype=float)
    floor = None
    if cutoff_floor_contrast is not None:
        from .cutoff_floor import FloorCutoff, camera_offset

        floor = FloorCutoff(thresholding_method, camera_offset(spot_img), cutoff_floor_contrast,
                            cutoff_fallback_contrast)
        thresholding_method = floor
    img = np.asarray(spot_img).astype("float32")
    if planar:                       # one plane (P2b): nothing below depends on the dz the caller passed
        dy, dx = float(sp[1]), float(sp[2])
        sp = np.array([1.0, dy, dx])     # the one-plane placeholder dz, planar.PLANAR_DZ
        radii_px = np.array([float(_detect.PLANAR_RZ_PX), spot_radius_um / dy, spot_radius_um / dx], dtype=float)
        gauss = gauss_sigma_um / min(dy, dx)
        merge_z_columns = False
        if spot_radius_z_um is not None:
            log.warning("spots.spot_radius_z_um (%s) does not apply to a single plane; the z radius is "
                        "PLANAR_RZ_PX = %s px", spot_radius_z_um, _detect.PLANAR_RZ_PX)
    else:
        if spot_radius_z_um is not None:
            radii_px = np.array([float(spot_radius_z_um), spot_radius_um, spot_radius_um], dtype=float) / sp
        else:
            radii_px = spot_radius_um / sp
        gauss = gauss_sigma_um / float(sp.min())
    pre_kw = {} if remove_hot_pixels is None else {"do_remove_hot_pixels": bool(remove_hot_pixels)}

    pre = P.preprocess_image(img, lab=labels, gauss_sigma=gauss, use_gpu=False,
                             spots_zyx_radii_pxl=radii_px, **pre_kw)
    detect_img, feat_kw = pre, {}
    if sharpen:
        from spotmax import filters as smf

        detect_img = smf.DoG_spots(pre, radii_px, use_gpu=False, lab=labels)
        feat_kw["sharp_spots_image"] = detect_img
    segm = P.spots_semantic_segmentation(
        detect_img, lab=labels, spots_zyx_radii_pxl=radii_px, do_try_all_thresholds=False,
        return_only_segm=True, thresholding_method=thresholding_method, use_gpu=False)
    with fast_min_distance_filter():
        det = P.spot_detection(detect_img, spots_segmantic_segm=segm, spots_zyx_radii_pxl=radii_px,
                               lab=labels, return_df=True)
    df = det[0] if isinstance(det, tuple) else det
    if df is None or len(df) == 0:
        return _floor_flags(_detect._empty(labels, marker, "spotmax"), floor)

    zi = np.clip(df["z"].astype(int), 0, labels.shape[0] - 1)
    yi = np.clip(df["y"].astype(int), 0, labels.shape[1] - 1)
    xi = np.clip(df["x"].astype(int), 0, labels.shape[2] - 1)
    df = df.assign(nucleus_id=np.asarray(labels)[zi, yi, xi])
    df = df[df["nucleus_id"] > 0].reset_index(drop=True)
    df = _detect._cap_candidates(df, img, max_spot_candidates)

    df["effect_size"] = np.nan
    df["spot_mean_intensity"] = np.nan
    try:
        dfc = df.drop(columns=["nucleus_id"]).copy()
        dfc.index = pd.Index(df["nucleus_id"].to_numpy(), name="Cell_ID")
        out = P.spots_calc_features_and_filter(
            pre, radii_px, dfc, lab=labels, raw_image=img, zyx_voxel_size=tuple(sp),
            gop_filtering_thresholds=None, **feat_kw)
        df = feature_frame(out, df, labels, effect_size_metric)
    except Exception as e:  # noqa: BLE001 - features are an enrichment; detection counts still stand
        log.warning("spot feature computation failed (%s: %s); effect_size unavailable this run.",
                    type(e).__name__, e)

    if merge_z_columns:
        df = _detect._merge_z_columns(df, sp, z_merge_gap_um, pre, z_merge_valley_frac)
    if effect_size_min > 0:
        if df["effect_size"].notna().any():
            df = df[df["effect_size"].fillna(np.inf) >= effect_size_min].reset_index(drop=True)
        else:
            log.warning("effect_size_min=%.2f requested but effect sizes unavailable; NOT filtering.",
                        effect_size_min)
    return _floor_flags(_detect._finish_tables(df, labels, sp, marker, "spotmax"), floor)


def _floor_flags(tables, floor):
    """The tables, with the cutoff floor's stage flag in attrs["stage_flags"] of both when the floor applied
    (and a warning logged); unchanged when there is no floor or it did not apply."""
    if floor is None or not floor.applied:
        return tables
    hit = [c for c in floor.calls if c["applied"]]
    log.warning("spot cutoff floor applied: the %s cutoff %.1f lay at %.2f times the nuclei's signal above the "
                "camera offset (floor %.2f), so the cutoff is %.1f (%.2f times)", floor.method, hit[0]["auto"],
                hit[0]["contrast"], floor.floor, hit[0]["cutoff"], floor.fallback)
    for table in tables:
        table.attrs["stage_flags"] = list(table.attrs.get("stage_flags") or []) + floor.stage_flags()
    return tables


def feature_frame(out, df: pd.DataFrame, labels, effect_size_metric: str) -> pd.DataFrame:
    """The per-spot frame from the result of spots_calc_features_and_filter, built as the default body of
    detect_spots_spotmax builds it (nucleus_id from the feature frame's own positions, effect_size from the
    metric column, spot_mean_intensity from the first spot_raw_mean column), or ``df`` unchanged when the
    result carries no usable feature frame."""
    feat = pd.concat(out[1]) if isinstance(out, tuple) and isinstance(out[1], list) and out[1] else None
    if feat is None or effect_size_metric not in feat.columns or not {"z", "y", "x"}.issubset(feat.columns):
        return df
    feat = feat.reset_index(drop=True)
    fz = np.clip(feat["z"].astype(int), 0, labels.shape[0] - 1)
    fy = np.clip(feat["y"].astype(int), 0, labels.shape[1] - 1)
    fx = np.clip(feat["x"].astype(int), 0, labels.shape[2] - 1)
    feat["nucleus_id"] = np.asarray(labels)[fz, fy, fx]
    feat = feat[feat["nucleus_id"] > 0].reset_index(drop=True)
    feat["effect_size"] = feat[effect_size_metric].astype(float)
    ic = next((c for c in feat.columns if c.startswith("spot_raw_mean")), None)
    feat["spot_mean_intensity"] = feat[ic].astype(float) if ic else np.nan
    return feat
