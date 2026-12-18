# Validation of the C. elegans germline pack

The recipes of this pack are the engine's config files. Validation, where the engine documents it:

- docs/SPOTMAX_VALIDATION.md covers the spot settings up to config hash 84bdda5a5230 (threshold_triangle,
  effect_size_min 3.0, the z-column merge; recipe spotmax_8666f07). The current default (config hash
  421f8fa2a6b5) has no such validation and no test result, and it did not pass its tuning's selection rule
  (docs/BENCHMARK_PROTOCOL.md, changelog entry 23).
- docs/BENCHMARK.md: the RAD-51 benchmark harness and its protocol (docs/BENCHMARK_PROTOCOL.md).
- The 23 real goldens (tests/golden/real_manifest.json; 11 dry-ice and stride variants, 12 RAD-51 gonads)
  were reproduced exactly by every tranche-5 package up to config hash 84bdda5a5230. From config hash
  421f8fa2a6b5 the references of the 8 train and val RAD-51 gonads are made again by one GPU run at the
  release commit (docs/RELEASE_CHECK.md, G4; docs/BENCHMARK_PROTOCOL.md, changelog entry 23 (g)), which has
  not been made yet; the four test gonads are not run with the new default.

This folder holds no validation record in the pack format (validation/<recipe>.json, written only by the
public benchmark tool), so every recipe reads "provisional". Nothing here computes or reads a score on the
sealed RAD-51 test split.
