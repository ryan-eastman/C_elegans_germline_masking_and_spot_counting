# Changelog of the C. elegans germline pack

## 0.2.0 (2026-12-17)

- The recipes default, rad51_foci and n2_sc count RAD-51 foci with the engine's new spot default (config hash
  84bdda5a5230 -> 421f8fa2a6b5): effect_size_min 0.0, spot_radius_z_um 0.6 and the cutoff floor
  (cutoff_floor_contrast 1.0, cutoff_fallback_contrast 3.0). These settings did not pass the selection rule that
  the project's tuning had frozen in advance; the project lead adopted them by judgment, after a second look at
  the benchmark's two validation gonads, and they have no test result (docs/BENCHMARK_PROTOCOL.md, changelog
  entry 23). Counts can differ from 0.1.0 (on real images; on the synthetic test gonads only
  spot_mean_intensity changed).
- The hashes of segmentation_only and live_syp2 move with config/config.yaml (spots are off there, so no count
  changes); live_syp2 also has a corrected comment. ccw77_partition is unchanged.
- New recipe spotmax_8666f07 (config/profiles/spotmax_8666f07.yaml): the previous default, every setting as in
  0.1.0's default. A project that extends pack:celegans_germline@0.1.0/default changes that line to
  pack:celegans_germline@0.2.0/spotmax_8666f07 to keep its numbers, or to @0.2.0/default for the new counter.
  For rad51_foci and n2_sc with the previous counter, the engine README ("Before you trust the numbers") gives
  two short overlays on spotmax_8666f07.
- The spots.effect_size_min tunable of default and rad51_foci now goes down to 0.

## 0.1.0 (2026-10-11)

- First version: the recipes default, rad51_foci, segmentation_only, n2_sc, ccw77_partition and live_syp2,
  pointing at the frozen engine config files (root: checkout), with their config hashes and engine-file digests;
  the release model germline_nuclei_combined with its card. The card records the base-weight comparison
  (scripts/compare_base_weights.py, workstation CPU): the base is cpsam_v2, about 39 times closer than cpsam.
