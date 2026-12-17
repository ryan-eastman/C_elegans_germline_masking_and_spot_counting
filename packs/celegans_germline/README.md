# C. elegans germline pack (celegans_germline 0.2.0)

The germquant recipes for the C. elegans meiotic germline, offered as a system pack. Each recipe IS a frozen
config file of the engine checkout (`root: checkout`), never a copy, so

    germquant run GONAD.nd2 --pack celegans_germline --out results/GONAD

writes exactly what `germquant run GONAD.nd2 --config config/config.yaml --out results/GONAD` writes, with the
same config_hash and stage hashes. Only the run manifest gains two records: the pack and the
runtime (device, torch, python).

## What it is for, and not for

For: fixed, dissected C. elegans gonads imaged as confocal z-stacks (Nikon .nd2) with DAPI and SYP, plus
RAD-51 foci, PGL-1 granules or lamin where a recipe uses them; and live GFP::SYP-2 time-lapse series.

Not for: other organisms or samples. Use an outside pack (cultured cells, budding yeast) or the generic profile.
The worm recipes isolate the germline by SYP, fit a gonad axis and parse the worm file-name convention; on other
samples those stages give wrong answers.

## Recipes

| recipe | dims | profile | stages beyond nuclei | channel naming |
|---|---|---|---|---|
| default | 3d | config/config.yaml | germline, axis, RAD-51 spots, P granules and coloc | n2_dapi_syp_rad51_pgl1 (405, 477, 545, 647) |
| rad51_foci | 3d | config/profiles/rad51_foci.yaml | germline, axis, RAD-51 spots | as default |
| segmentation_only | 3d | config/profiles/segmentation_only.yaml | germline (for Imaris surfaces) | as default |
| n2_sc | 3d | config/profiles/n2_sc.yaml | germline, axis, spots, SC tracing (needs skan) | as default |
| ccw77_partition | 3d | config/profiles/ccw77_partition.yaml | envelope, audit, staging, granules, partition, lit fraction | ccw77_dapi_syp_pgl_lamin |
| live_syp2 | 3d+t | config/profiles/live_syp2.yaml | per-timepoint nuclei on GFP::SYP-2, signal QC | live_gfp_syp2 (no DNA stain) |
| spotmax_8666f07 | 3d | config/profiles/spotmax_8666f07.yaml | as default, with the previous spot counter (the previous default, config hash 84bdda5a5230; this recipe's own hash is 973ea460c133) | as default |

bench_log_tuned, bench_spotmax_tuned and config_n2dryice.yaml (a fixation test, regression use only) are not
recipes of this pack.

Status: every recipe reads "provisional" in the pack format, because the pack format calls a recipe
validated only with a validation record written by the public benchmark tool. The engine's own validation of
these recipes is documented in the files listed under Validation.

## Object kind

nucleus: one row of the nuclei table is one nucleus.

## Model

`germline_nuclei_combined` (release asset, sha256 e4e32320...8f57, 1,218,646,375 bytes; card:
`models/germline_nuclei_combined.card.json`): a June 2026 Cellpose-SAM fine-tune on 48 real hand-labelled
germline nucleus slices plus about 49 synthetic slices. Fetch it with `germquant get-model` or
`germquant pack fetch-models celegans_germline`. The training run did not record its base weights, so they
were compared tensor by tensor with both cached Cellpose bases (scripts/compare_base_weights.py, on the
workstation CPU, 2026-10-11): the fine-tuned weights lie at a relative distance of 0.006 from cpsam_v2 and
0.243 from cpsam (v1), about 39 times farther, so the card names cpsam_v2 (sha256 0f1cc3f7...c667) as the base,
which the file dates also suggest. The card records the method, the numbers per base and the rule (the closest
base must cover at least 90% of the tensors and the next one must be at least 2 times farther).

Licence: Cellpose-SAM weights are BSD-3-Clause, but Cellpose's own training data include CC BY-NC sets, so a
model fine-tuned from them inherits that question for commercial use.

## How the presets were chosen

The default (config hash 421f8fa2a6b5) counts spots with threshold_triangle, effect_size_min 0.0,
spot_radius_z_um 0.6, the cutoff floor and the z-column merge. The effect size and the z radius did not pass the
selection rule that the project's tuning had frozen in advance; its verdict for SpotMAX was no change. The
project lead adopted them in 2026-12 by judgment of the pictures, after a second look at the benchmark's two
validation gonads. The change is post hoc and outside the RAD-51 benchmark protocol's decision rules. The effect
size and the z radius lie outside the grid that the benchmark protocol registered for re-tuning SpotMAX, and
docs/SPOTMAX_VALIDATION.md found effect_size_min 3.0 a knife-edge, with lower values over-counting on its
gonads. The cutoff floor was designed after floods were seen on lab images, a kind of failure already known from
a public test row of the benchmark. The default has no test result, and none can be computed on the benchmark's
four test gonads; any agreement on its training or validation gonads is in-sample (docs/BENCHMARK_PROTOCOL.md,
changelog entry 23). Known weak spots: over-counting in crowded nuclei (heat-shocked males), under-counting on
the pictures of one imaging session, and haze that leaves the automatic cutoff normal, which the floor does not
catch. The previous settings (effect_size_min 3.0, no separate z radius, no floor: recipe spotmax_8666f07, the
recipe the benchmark scored as "SpotMAX deployed") were cross-validated against Imaris counts on six N2 gonads
(docs/SPOTMAX_VALIDATION.md). The germline isolation keeps the gonad's spots
(mean spot recall about 0.97 on 14 real gonads, scripts/validate_germline_select.py), and the nucleus model
scored F1 0.98 on held-out real slices against 0.87 for stock cpsam (both from the comments of
config/config.yaml).

## Validation

See `validation/README.md`: it points at docs/SPOTMAX_VALIDATION.md, docs/BENCHMARK.md and the 23 real goldens.
This pack never computes or reads a test-split score of the RAD-51 benchmark.

## Limitations

The spot settings of the default have no test result (see above); compare a few gonads with hand counts
before quoting absolute numbers, on N2 and above all on other genotypes and treatments. The axis
and germline stages assume one gonad arm in the field. SC lengths are uncalibrated (the sc:uncalibrated flag).

## Citation

See CITATION.cff. Pack text licence: MIT.
