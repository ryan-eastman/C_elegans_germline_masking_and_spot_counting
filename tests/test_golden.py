"""Numeric-drift guards for the modular-pipeline migration (docs/ROADMAP_modular_pipeline.md, step 0).

Two layers:

1. ``test_synthetic_golden`` (always runs, CPU, seconds): processes the synthetic gonads from
   test_end_to_end (the 3-channel DAPI/SYP/RAD-51 one and the 4-channel one with a PGL-1 channel, which
   exercises the granule and coloc stages) with the classical segmenter and compares every output table
   cell-for-cell with the checked-in references under tests/golden/synthetic/ and
   tests/golden/synthetic_4ch/ (config/config.yaml, the default). The cases
   synthetic_spotmax_8666f07 and synthetic_4ch_spotmax_8666f07 run the same two gonads with
   config/profiles/spotmax_8666f07.yaml (the default up to commit 68768d2, config hash
   84bdda5a5230); their references are the tables of tests/golden/synthetic/ and synthetic_4ch/ at
   commit 68768d2, copied byte for byte, so they show on synthetic data that the frozen profile
   gives the previous default's numbers. A ``config_hash.txt`` sentinel next to each reference pins
   the config text: an edit to the case's config or the channel map fails the test even if no
   number moved. Regenerate the references ONLY for a deliberately number-changing step, with
   ``GERMQUANT_UPDATE_GOLDEN=1 pytest tests/test_golden.py -k "not spotmax_8666f07"`` run from the
   code that is to be certified (for the migration: a worktree of the frozen commit, see
   scripts/make_goldens.py). Never regenerate the two spotmax_8666f07 cases: their tables are the
   record of the previous default.

2. ``test_real_golden`` (opt-in): set ``GERMQUANT_GOLDEN=<golden tree>`` and ``GERMQUANT_CANDIDATE=<run
   tree>`` (both produced by ``germquant run`` / scripts/make_goldens.py); the test runs
   scripts/regression_diff.py on them and fails on any difference, and on an empty comparison.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from test_end_to_end import patched_reader, patched_reader_4ch  # noqa: F401  (fixtures)

from germquant import pipeline
from germquant.config import load_config

ROOT = Path(__file__).resolve().parents[1]
GOLD_ROOT = Path(__file__).parent / "golden"
TABLES = ("nuclei", "spots", "granules", "coloc", "image_summary")
VOLATILE = ["git_sha", "run_timestamp", "pipeline_version", "file_path", "config_hash"]
DEFAULT_CONFIG = "config/config.yaml"
PREVIOUS_DEFAULT = "config/profiles/spotmax_8666f07.yaml"     # the default up to 68768d2, frozen
CASES = {
    # name: (fixture name, image id, config tweaks, config file relative to the checkout)
    "synthetic": ("patched_reader", "20251105_n2_nohs_HERM_001.nd2", {}, DEFAULT_CONFIG),
    "synthetic_4ch": ("patched_reader_4ch", "20251105_n2_nohs_HERM_001.nd2", {"coloc.n_random": 20},
                      DEFAULT_CONFIG),
    "synthetic_spotmax_8666f07": ("patched_reader", "20251105_n2_nohs_HERM_001.nd2", {},
                                  PREVIOUS_DEFAULT),
    "synthetic_4ch_spotmax_8666f07": ("patched_reader_4ch", "20251105_n2_nohs_HERM_001.nd2",
                                      {"coloc.n_random": 20}, PREVIOUS_DEFAULT),
}


def _run_case(tmp_path, name):
    _, nd2, tweaks, config = CASES[name]
    cfg = load_config(ROOT / config)
    cfg._data["segmentation"]["nuclei"]["method"] = "classical"
    for k, v in tweaks.items():
        cfg.set(k, v)
    out = tmp_path / "results"
    res = pipeline.process_image(nd2, cfg, out, prov=None)
    files = {t: next(out.rglob(f"{res['image_id']}__{t}.csv")) for t in TABLES}
    return files, cfg


def _read(p: Path) -> pd.DataFrame:
    # round_trip: pandas' default float parser can land 1 ulp off the exact value of a 17-digit
    # string, which would make a re-written golden disagree with a freshly parsed run.
    df = pd.read_csv(p, low_memory=False, float_precision="round_trip")
    return df.drop(columns=[c for c in VOLATILE if c in df.columns])


# The goldens were made on the lab workstation and are compared exactly there. Other CPUs sum in a different
# vector order, so a correlation or a mean can differ in its last bits (coloc.pearson_r differed by one part
# in 1e14 between the workstation and the GitHub runners). CI sets GERMQUANT_GOLDEN_RTOL (1e-12 on ubuntu and
# windows; 1e-6 on macos-14, where arm64 moves a float32 intensity mean by one float32 step) to allow exactly
# that and nothing more; leave it unset on the workstation so a real change of any size fails.
_RTOL_ENV = os.environ.get("GERMQUANT_GOLDEN_RTOL")
_FLOAT_TOLERANCE = ({"check_exact": False, "rtol": float(_RTOL_ENV), "atol": 0.0} if _RTOL_ENV
                    else {"check_exact": True})
# Row order. On the workstation every table is compared row by row. Another CPU can swap two spots whose sort
# key ties within floating-point noise (macos-14 swapped two spots of synthetic_4ch, CI run 37), so in CI
# tolerance mode the spots table is put in coordinate order on both sides first; the workstation keeps the
# exact row-by-row check, and every value is still compared.
_ORDER_KEYS = {"spots": ["z_um", "y_um", "x_um"]}
# spot_id numbers the spots in detection order, so two swapped spots also swap their ids: in CI tolerance mode
# it is compared as a set of ids (the same ids, each once) instead of row by row.
_ORDINAL_COLUMNS = {"spots": {"spot_id"}}


def _canonical(df: pd.DataFrame, table: str) -> pd.DataFrame:
    keys = _ORDER_KEYS.get(table)
    if not _RTOL_ENV or not keys or not set(keys) <= set(df.columns):
        return df
    k = df[keys].astype(float).round(6)
    order = k.sort_values(keys, kind="mergesort").index
    return df.loc[order].reset_index(drop=True)


@pytest.mark.parametrize("name", list(CASES))
def test_synthetic_golden(tmp_path, request, name):
    request.getfixturevalue(CASES[name][0])          # activate the matching synthetic reader
    files, cfg = _run_case(tmp_path, name)
    gold = GOLD_ROOT / name
    if os.environ.get("GERMQUANT_UPDATE_GOLDEN"):
        gold.mkdir(parents=True, exist_ok=True)
        for t, f in files.items():
            _read(f).to_csv(gold / f"{t}.csv", index=False)
        (gold / "config_hash.txt").write_text(cfg.hash + "\n", encoding="utf-8")
        pytest.skip(f"{name} golden regenerated")
    assert gold.exists(), f"no {name} golden checked in; run with GERMQUANT_UPDATE_GOLDEN=1 once"
    sentinel = (gold / "config_hash.txt").read_text(encoding="utf-8").strip()
    assert cfg.hash == sentinel, (f"{CASES[name][3]} or its channel map changed: the config_hash "
                                  f"of existing runs would no longer reproduce (roadmap rule)")
    for t, f in files.items():
        got, ref = _read(f), pd.read_csv(gold / f"{t}.csv", low_memory=False, float_precision="round_trip")
        got, ref = _canonical(got, t), _canonical(ref, t)
        # append-only schema rule: every golden column is still present, in the same relative order
        # (new declared columns may land before the per-role extras; nothing is renamed or removed)
        common = [c for c in got.columns if c in set(ref.columns)]
        assert common == list(ref.columns), \
            f"{t}: existing columns renamed, removed or reordered (only adding columns is allowed)"
        assert len(got) == len(ref), f"{t}: row count {len(got)} vs {len(ref)}"
        for col in ref.columns:
            a, b = got[col], ref[col]
            if _RTOL_ENV and col in _ORDINAL_COLUMNS.get(t, ()):
                assert sorted(a.astype(float)) == sorted(b.astype(float)), f"{t}.{col}: not the same set of ids"
                continue
            if pd.api.types.is_numeric_dtype(b):
                pd.testing.assert_series_equal(a.astype(float), b.astype(float), check_names=False,
                                               obj=f"{t}.{col}", **_FLOAT_TOLERANCE)
            else:
                assert (a.astype("string").fillna("<NA>") == b.astype("string").fillna("<NA>")).all(), \
                    f"{t}.{col} differs"


@pytest.mark.skipif(not (os.environ.get("GERMQUANT_GOLDEN") and os.environ.get("GERMQUANT_CANDIDATE")),
                    reason="set GERMQUANT_GOLDEN and GERMQUANT_CANDIDATE to compare real runs")
def test_real_golden(tmp_path):
    report = tmp_path / "report.json"
    rc = subprocess.run([sys.executable, str(ROOT / "scripts" / "regression_diff.py"),
                         os.environ["GERMQUANT_GOLDEN"], os.environ["GERMQUANT_CANDIDATE"],
                         "--json", str(report)], check=False).returncode
    assert rc == 0, "real-data regression diff reported differences (see output above)"
    assert json.loads(report.read_text(encoding="utf-8")), "no golden images were compared"
