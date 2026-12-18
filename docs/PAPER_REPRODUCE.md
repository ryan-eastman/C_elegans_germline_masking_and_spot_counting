# Reproducing the numbers of a paper

Status: skeleton. The rows of the claim map are filled in as the paper's runs are recorded; a row
without a recorded run says `pending`. This page holds no results: it says which code, which settings
and which command made each reported number, and where the inputs are.

## 1. Scope and the rule

- Each number is cited at the commit that made it, with the settings it was made with. A number is not
  rerun on a later release unless a reviewer needs it; when one is, the rerun gets its own row.
- A recipe is named by its config hash, never as "the default" alone:
  - the 8666f07 recipe: config hash 84bdda5a5230 (`config/config.yaml` up to commit 68768d2), or
    973ea460c133 when run today with `--profile spotmax_8666f07` (the same resolved settings and stage
    hashes; the hash differs because it is taken over the file text); the recipe the RAD-51 benchmark
    scored ("SpotMAX deployed");
  - the 0.2.0 default: config hash 421f8fa2a6b5 (`config/config.yaml` from release 0.2.0 on, protocol
    entry 23 of `docs/BENCHMARK_PROTOCOL.md`).
- Every output table carries `pipeline_version`, `git_sha` and `config_hash`, and every run folder a
  `run_manifest.json` with the stage hashes, so a row can be checked against the files it cites.

## 2. Versions

| item | value |
|---|---|
| engine release | `v0.2.0` (commit: pending, set when the tag is made, `docs/RELEASE_CHECK.md`) |
| engine DOI | pending (Zenodo, after the tag) |
| napari plugin release | napari-germquant `v0.2.0` (pending) |
| plugin DOI | pending |
| nucleus model | `germline_nuclei_combined`, GitHub release `model-germline_nuclei_combined-v1`, 1,218,646,375 bytes, sha256 `e4e32320cfc321a145ccbc0c52138eded50e37b87130f34bae2296c88b148f57` (`germquant get-model` checks it) |
| nucleus model DOI | pending |
| config hashes | 84bdda5a5230 (the 8666f07 recipe as the default), 973ea460c133 (the same recipe as `--profile spotmax_8666f07`), 421f8fa2a6b5 (the 0.2.0 default) |

## 3. Claim map

One row per reported number or figure panel. `commit` is the engine commit whose code made the number;
`recipe` names the config file or profile and its config hash; `input` names the data set and where it
is (section 8).

| claim (section, figure) | commit | recipe (config hash) | command | input | device, time | status |
|---|---|---|---|---|---|---|
| `<claim>` | `<commit>` | `<profile>` (`<hash>`) | `<command>` | `<data set>` | `<device>`, `<time>` | pending |
| `<claim>` | `<commit>` | `<profile>` (`<hash>`) | `<command>` | `<data set>` | `<device>`, `<time>` | pending |

## 4. Install

Install the release as the README says ("Setting up a Windows computer (one time)", "Setting up a
Linux computer (one time)", "Setting up a Mac (one time)"), from a git clone of the tag, so that every
table records the commit. To rerun a number made at another commit, check that commit out in a
separate worktree and run it there with the same environment.

## 5. Checks that need no lab data

- `pytest -q -rs -m "not model"`: the unit suite and the synthetic goldens (CI runs it on Ubuntu 24.04,
  Windows and macOS 15).
- `germquant pack golden <pack>`: the reference test of each recipe of a pack on its small example.
- `germquant pack fetch-example cultured_cells` and `germquant pack fetch-example budding_yeast`: the
  packs' public example images, checked against their checksums; how to run them and what a run should
  give is in `docs/PACKS.md` and each pack's README.

## 6. The check on the lab's reference images

G4 in `docs/RELEASE_CHECK.md`. It needs the lab's images and a GPU, so only the lab can run it.

## 7. Key resources

| resource | identifier | licence |
|---|---|---|
| germquant (engine) | this repository, tag `v0.2.0`; DOI pending | MIT |
| napari-germquant (plugin) | https://github.com/ryan-eastman/napari-germquant; DOI pending | MIT |
| nucleus model | release `model-germline_nuclei_combined-v1` (section 2) | pending (see the model card) |
| Cellpose-SAM | doi 10.1101/2025.04.28.651001 | see the Cellpose project |
| SpotMAX | doi 10.1126/sciadv.adw3811 | see the SpotMAX project |
| DeepFoci example data (`cultured_cells` pack) | Zenodo, doi 10.5281/zenodo.4067741 | CC BY 4.0 |
| budding yeast example data (`budding_yeast` pack) | BioImage Archive S-BIAD3750, doi 10.6019/S-BIAD3750 | CC0 |

## 8. Data availability

| data set | used for | where | status |
|---|---|---|---|
| `<data set>` | `<claims>` | `<repository and identifier, or "on request">` | pending |

## 9. Limitations

- The 0.2.0 default spot settings are post hoc and outside the RAD-51 benchmark protocol's decision
  rules. The effect size and the z radius did not pass the selection rule that their tuning had frozen
  in advance (its verdict for SpotMAX was no change); the project lead adopted them by judgment after a
  second look at the benchmark's two validation gonads. The cutoff floor was designed after floods were
  seen on lab images. The settings have no test result and no unbiased accuracy estimate, none can be
  computed on the benchmark's four test gonads, and any agreement on its training or validation gonads
  is in-sample (protocol entry 23). The RAD-51 benchmark's test ran before 0.2.0 changed the default;
  none of its results describe the 0.2.0 default, and "SpotMAX deployed" there means the 8666f07
  recipe.
- The nucleus model's hold-out score quoted in comments of the frozen config files came from a split that
  overlapped the training data; there is no leak-free score yet.
- Counts from a run on the processor have not been compared with runs on a graphics card, and the Mac
  route has no recorded run on a real Mac.
- The full list is under "Known issues" in `CHANGELOG.md`.

## 10. Updating this page

Add a row when a run for the paper is recorded, with its commit, recipe, command, input and device.
Never edit a filled row: a rerun is a new row that says which row it replaces and why. Write DOIs in once
they are issued.
