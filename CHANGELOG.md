# Changelog

What changed for users, release by release. The engine version is in `pyproject.toml`, and every output
table records it in the `pipeline_version` column, next to the git commit (`git_sha`) and the settings
fingerprint (`config_hash`). The system packs have their own version numbers and changelogs
(`packs/<pack>/CHANGELOG.md`); the napari plugin (napari-germquant) has its own repository.

## 0.2.0 (not yet tagged; the date is set on the day of the tag, docs/RELEASE_CHECK.md)

The first tagged release. Until now the code was used from the main branch: `CITATION.cff` said 0.1.0
from 2026-10-09, without a tag, and the code called itself 0.2.0.dev0 from October 2026. This list
covers everything up to 0.2.0.

### The default RAD-51 spot settings changed (read this first)

The default spot counter changed in this release (config hash 84bdda5a5230 -> 421f8fa2a6b5; the last
commit with the old default is 68768d2). Runs with `config/config.yaml`, the `rad51_foci` and `n2_sc`
profiles and `--pack celegans_germline` (now pack version 0.2.0) count RAD-51 foci with
`spots.effect_size_min` 0.0, `spots.spot_radius_z_um` 0.6 and a floor under SpotMAX's per-picture cutoff
(`spots.cutoff_floor_contrast` 1.0, `spots.cutoff_fallback_contrast` 3.0; an image where the floor acted
carries the flag `spots:cutoff_floor_used`). The effect size and the z radius did not pass the selection
rule that the project's tuning had fixed in advance: its verdict for SpotMAX was no change. The project
lead adopted them by judgment of the pictures, after a second look at the benchmark's two validation
gonads. The effect size and the z radius lie outside the search that the benchmark protocol registered
for re-tuning SpotMAX. The floor was designed after floods were seen on lab images. The change is post
hoc and outside the RAD-51 benchmark protocol's decision rules: it came after the benchmark's test, it
has no test result, and none can be computed on the benchmark's four test gonads, where SpotMAX has
used both of its scorings. Agreement on the training or validation gonads is in-sample, not an accuracy
estimate. Weak spots seen in the lab's own checks: over-counting in crowded nuclei (heat-shocked males),
under-counting on the pictures of one imaging session, and haze that leaves the automatic cutoff
normal, which the floor does not catch. Counts differ from earlier default runs. `--profile
spotmax_8666f07` runs the previous default, the recipe that "SpotMAX deployed" keeps meaning in the
benchmark documents, with the same settings and stage hashes, but its runs record config hash
973ea460c133, not 84bdda5a5230 (the hash is taken over the file text); for `rad51_foci` and `n2_sc`
with the previous counter, use the overlays in README.md ("Before you trust the numbers"). See protocol
entry 23 (`docs/BENCHMARK_PROTOCOL.md`).

If you ran an earlier copy:

- Default results made from commit 8666f07 up to 68768d2 carry `config_hash` 84bdda5a5230
  (d20d4321faad if made on a Mac, on Linux or in UTF-8 mode before the codec pin, `tests/README.md`).
  The version string does not tell the two defaults apart: earlier runs record the version of their
  install (0.2.0.dev0 since October 2026), and an updated copy keeps writing 0.2.0.dev0 until its
  install is refreshed (README, "Updating to a new release"). Tell them apart by `config_hash` and
  `git_sha`.
- `batch --resume` recounts every folder whose `config_hash` changed, Cellpose included: the default and
  worm profiles, and also `generic`, `generic_2d`, the bench profiles, `live_syp2`, `segmentation_only`
  and every study profile that extends `generic.yaml`, whose numbers do not change. A folder made with
  the old default and resumed with `--profile spotmax_8666f07` is also recounted once, because that
  profile records config hash 973ea460c133, not 84bdda5a5230.
- The Snakemake workflow does not notice the change: it skips every image that has a `_done` marker and
  counts the rest with the new default. Finish an old cluster batch on the old commit or container image,
  and start a new output folder for the new default (`docs/HPC.md`).
- Files that extend `pack:celegans_germline@0.1.0/...` (overlays written by the napari plugin included)
  must name `@0.2.0`, or `@0.2.0/spotmax_8666f07` for the previous counter.
- `generic`, `generic_2d`, the bench profiles, `config/config_ccw77.yaml`, `ccw77_partition` and
  `config/config_n2dryice.yaml` count as before. `live_syp2` and `segmentation_only` extend
  `config/config.yaml`, so their config hash changes, but spots are off in both.

### Pipeline and counting

- One pipeline built from named stages that can be switched off per run (`--no-spots`, `--no-coloc` and
  the others) or chosen with a profile (`--profile`); every run records a hash per stage.
- RAD-51 foci are counted with SpotMAX inside each nucleus, with a merge of foci split across z planes.
  An image flooded with signal keeps only its brightest candidate spots, so the run finishes (its count
  is then a floor, not a measurement).
- More kinds of focus on their own channels, each with its own table, for example COSA-1 crossover foci.
- SYP / PGL-1 colocalization: P granules, a cytoplasmic shell around each nucleus, the lamin envelope,
  and the ccw77 partition analysis as the `ccw77_partition` profile with hand-drawn pachytene staging
  (`trace`, `restage`).
- The synaptonemal-complex tracer and its per-nucleus table (`n2_sc` profile).
- A signal check: channel crosstalk, per-channel background, noise and signal-to-noise, the acquisition
  settings read from the `.nd2` description and a check against expected settings (`docs/QC.md`).
- Whole folders with `batch` (`--resume`, an exclusions file, a sample sheet with `--samples`), tables
  stacked with `collect`, and a flag for an image whose germline nucleus count is far from the batch's
  median (often a framing problem).
- Provenance: every table carries the code version, git commit and config hash, and each run writes a
  manifest with the stage hashes, tool versions and the nucleus model's checksum.
- Stitched overview scans are refused by `run` and skipped by `batch`, by their file header; `.nd2` files
  with several stage positions are announced.
- A Cellpose failure on the graphics card no longer falls back to many hours on the processor for a
  full-size image; small jobs are still retried there (`GERMQUANT_DEVICE`,
  `GERMQUANT_CPU_RETRY_MAX_TILES`).
- `--post-stages`: measurement steps that another installed package adds after each image.

### Nucleus model

- `germquant get-model` downloads and checks the released nucleus model (a fine-tune of Cellpose-SAM,
  GitHub release `model-germline_nuclei_combined-v1`).
- Train your own: `export-training`, `import-labels`, `train-nuclei` (with a model card), `train-curve`
  and `register-model`.
- A run whose Cellpose model path points to no file stops with a message that says where it looked.

### Inputs, outputs and computers

- A Python interface for other programs, `germquant.api`.
- TIFF and OME-TIFF images through the bioio readers (tested on every change); Zeiss `.czi`, Leica `.lif`
  and OME-Zarr through further bioio plugins (not tested on every change).
- Single-plane (2D) images (`--profile generic_2d`), outlines drawn on a projection while spots are
  counted in 3D, and nucleus masks read from files made by other programs.
- Exchangeable segmentation and spot-detection backends, and a `generic` profile for samples that are
  not a worm germline.
- Outputs for Imaris: the 3D nucleus label image with its voxel size, and `spots.tif`.
- Long Windows paths and deep output folders no longer fail.
- Set-up for Windows and Linux with an NVIDIA card, for Apple Silicon Macs (Metal) and for the processor
  alone. Run so far: Windows with an RTX 5090; Linux only inside the cluster container (`docs/HPC.md`);
  the CPU route only in the automated tests; the Mac route in the automated tests, with no recorded
  run on a real Mac (one informal trial is known, without times or a comparison). A container recipe
  for SLURM clusters (`docs/HPC.md`).
- Automated tests on Ubuntu 24.04, Windows and macOS 15 for every change.

### Time-lapse movies

- `run --t` runs every timepoint of a movie into its own folder, with series tables and `--resume`.
- `register` measures drift (rigid, or piecewise along the gonad axis), with caps per gap read from the
  `.nd2` stage record and an optional guard against a folded gonad axis.
- `track-link` follows nuclei across timepoints (overlap by default; `laptrack` and `laptrack_flow`, the
  latter with an optical-flow prior); `track-strips`, `track-validate`, `track-export` and `track-import`
  (Cell-ACDC, TrackMate, Imaris).
- The `live_syp2` profile for live GFP::SYP-2 movies without a DNA stain.

### System packs and projects

- System packs: named, checksummed bundles of recipes and pinned models (`pack list`, `show`, `check`,
  `fetch-models`, `fetch-example`, `install`, `derive`, and `verify`, `build-sums`, `lint`, `golden` for
  pack makers). `celegans_germline` (0.2.0, see the first section), and provisional `cultured_cells` and
  `budding_yeast` packs (0.1.0) that fetch a public example image.
- `germquant assemble` stacks one TIFF per channel into one OME-TIFF.
- Projects: one folder per study, with its images, recipe, channel roles, models and results
  (`project new`, `add`, `edit`, `run`, `status`, `collect`, `export-commands` and the others), shards
  for SLURM arrays, and Snakemake.
- `tune-spots` scores spot settings against spots clicked in the napari plugin; `--apply` puts the chosen
  settings into the project's recipe.
- `python -m germquant.packs --version --json` lists the engine's features for the napari plugin.

### Benchmark

- A benchmark harness that scores spot detection and 3D nucleus segmentation against Imaris truth, gonad
  by gonad (`docs/BENCHMARK.md`), and the RAD-51 benchmark protocol, with its rules fixed in version
  control before scoring (`docs/BENCHMARK_PROTOCOL.md`).

### Changed

- Version 0.2.0. `pipeline_version` in every table reads 0.2.0 once an install is refreshed
  (`uv pip install --no-deps -e .`, README "Updating to a new release"); the version bump changes no
  other value. The time-lapse registration tables read the version from the code, so they say 0.2.0 as
  soon as the code is checked out.
- A run from code that is not installed (no package metadata) now records `pipeline_version` `unknown`;
  it recorded a fixed `0.1.0` before (`src/germquant/provenance.py`).
- `CITATION.cff` has the full title, a longer abstract, version 0.2.0 and the Cellpose-SAM and SpotMAX
  papers under `references`; `.zenodo.json` gives the same metadata to the Zenodo archive.
- README: set-up for Windows, Linux and Mac from a git clone of the release tag, a CPU-only route, an
  "Updating to a new release" section, and wording for any lab.
- The Linux test job runs on `ubuntu-24.04` instead of `ubuntu-latest`, so its image changes only through
  a commit.
- Clusters: `docs/HPC.md`, a guide for any SLURM cluster with Apptainer, replaces `docs/HPC_ALPINE.md`,
  which now only points to it. `apptainer.def` builds the image by itself from a public Ubuntu image and
  the repository at a commit (it no longer needs an image built from the `Dockerfile`), the `Dockerfile`
  follows the same steps, and `scripts/slurm_run_one.sbatch` runs one image on one GPU.

### Removed

- `environment.yml` and `pixi.toml`: older environment descriptions that did not pin the versions the
  results were made with. Install with `uv` and the files in `constraints/` (README).

### Known issues in 0.2.0

- The default spot settings have no test result (first section; protocol entry 23).
- Counts from a run on the processor, or from an image retried there, have not been compared with
  runs on a graphics card.
- The Mac route has passed the automated tests; no run on a real Mac has been recorded (one informal
  trial is known, without times or a comparison). No install on a Linux desktop has been rehearsed;
  the tests run on Ubuntu 24.04 without a graphics card.
- `constraints/desktop-2026-09.txt` pins 20 packages; the packages they bring in resolve to their
  current releases, so a new install can differ from the one that made the reference results.
- The cluster container was built once, on a PC, from `apptainer.def` (then kept outside the
  repository) with the pipeline at an earlier commit, and run for one image on a cluster. No image of
  0.2.0 has been built; a build on a cluster, SLURM arrays, the Snakemake route,
  `scripts/slurm_run_one.sbatch` and any build from the `Dockerfile` have not been tested (`docs/HPC.md`).
- The nucleus model's hold-out score quoted in comments of `config/config.yaml` and
  `config/config_n2dryice.yaml` came from a split that overlapped the training data; it is not an
  accuracy estimate. The comments were left as they are: this release changed only the spot settings of
  `config/config.yaml`, and editing `config/config_n2dryice.yaml` would change its config hash.
- Frozen records (the benchmark protocol, the golden manifests and some settings comments) keep machine
  paths and names from where they were made; changing them would change hashes or the protocol record.
- The `cultured_cells` and `budding_yeast` packs are provisional: neither has a validation record.
- Straightening along the synaptonemal complex (open draft pull request #18) is not part of 0.2.0.
- There is no archived DOI yet; it is added after the tag.
