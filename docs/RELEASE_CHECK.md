# Release check

What has to pass before a release of germquant is tagged, and how the tag is made. Written for 0.2.0;
later releases follow the same steps. The check on real images (G4, section 2) needs the lab's reference
images, its reference result trees and a GPU, so only the lab can run it. Everything else runs anywhere.

Placeholders used below:

- `<engine>`: a checkout of this repository with a working `.venv` and the nucleus model in `models/`.
- `<golden-dir>`: the folder that holds the reference result trees, one sub-folder per commit
  (`<golden-dir>/<sha>/<tag>/`), as `scripts/make_goldens.py` writes them.
- `<rc>`: the release candidate, the merge commit of the release pull request on `main`, before the tag;
  `<rc7>` is its first 7 characters.

## 1. Before the release pull request is merged

1. CI is green on all four jobs.
2. On the release branch: `ruff check src tests scripts` and `pytest -q -rs -m "not model"`.
3. The frozen paths: `python scripts/t5_scope_check.py --base origin/main` on the release branch ends in
   `FAIL` on purpose, because 0.2.0 makes the one change of the frozen default that protocol entry 23
   records (`docs/DESIGN_system_packs.md`, section 2). Its `FROZEN` lines must name only
   `config/config.yaml`; `bench_log_tuned`, `bench_spotmax_tuned`, `generic`, `generic_2d`, `live_syp2` and
   `rad51_foci` in `config/profiles/`; `docs/BENCHMARK_PROTOCOL.md`; `config_hash.txt` and `spots.csv` in
   `tests/golden/synthetic/` and `tests/golden/synthetic_4ch/`; and 25 config hash, sentinel and spots
   stage hash pins of `tests/golden/default_invariants.json`, whose old values its block
   `rebaseline_0_2_0` keeps. Anything else is a finding. `git diff origin/main -- docs/BENCHMARK_PROTOCOL.md`
   shows only lines added at the end of the file (entry 23).
4. The config hashes are those of the new default and of the unchanged dry-ice config:
   ```
   python -c "from germquant.config import load_config as L; print(L('config/config.yaml').hash, L('config/config_n2dryice.yaml').hash)"
   ```
   prints `421f8fa2a6b5 0908054e5db8`.
5. `germquant pack lint packs/celegans_germline` and `germquant pack verify celegans_germline` report no
   problem.
6. `git diff --stat origin/main -- tests/fixtures/packs/test_pack` prints nothing (the napari plugin's CI
   compares that pack's SHA256SUMS byte for byte).
7. The citation files: `uvx cffconvert --validate -i CITATION.cff` says the metadata are valid, and
   `python -m json.tool .zenodo.json` reads the file. `json.tool` checks only the syntax: before the first
   release that Zenodo archives, try the same `.zenodo.json` on sandbox.zenodo.org with a throwaway
   repository, because a field Zenodo rejects makes the archive fail, and a published tag is never moved.
8. The privacy check of the release plan (a `git grep` for names, machine paths and addresses; the
   pattern is kept outside the repository, because it holds names). Every remaining hit is listed in the
   pull request with its reason (frozen or sealed path, hashed config text, test data, a script code
   default, or accepted by the project lead), and nothing in a file this release adds or rewrites is a
   hit except the author name and GitHub account the lead kept on purpose.

Merge with a merge commit, not a squash, so that `<rc>` is one commit on `main` and `<rc>^1` is `main`
just before the release.

## 2. G4: the reference images on the release candidate (lab only)

G4 runs the lab's reference images with the code of `<rc>` and compares the outputs, table by table and
label image by label image, with reference results. For 0.2.0 it is one GPU job of about 7 hours on an
RTX 5090. It starts only when the project lead says go, and it runs through the lab's GPU lock, so that no
other job uses the card at the same time. Everything after the GPU job runs on the CPU.

0.2.0 changes the default spot settings (protocol entry 23), so the job has two parts:

- The 11 dry-ice runs count with `config/config_n2dryice.yaml`, which 0.2.0 does not change. Each must
  equal its run in `<golden-dir>/bc62476` exactly. This shows that nothing the dry-ice config runs has
  moved.
- The 8 training and validation RAD-51 gonads count with `config/config.yaml`, the new default. No earlier
  tree holds these settings, so there is nothing to compare them with: their outputs become the reference
  tree for config hash 421f8fa2a6b5, which later releases are compared with. No benchmark metric is
  computed on them (protocol entry 23 (g)).

The job writes a new folder, `<golden-dir>/<rc7>`. The older trees `<golden-dir>/8666f07` and
`<golden-dir>/bc62476` are only read. This is the regeneration that protocol entry 23 (g) plans: at a
commit with config hash 421f8fa2a6b5, into a new folder, after the project lead's go, without the four
test gonads.

### Which images

The reference set, `tests/golden/real_manifest.json`, lists 23 runs. G4 runs 19 of them: the 8 RAD-51
gonads whose benchmark role is train or val, and the 11 dry-ice runs (7 gonads, plus 4 variants run at a
quarter of the x and y resolution, two of them with `--no-coloc` or `--no-spots`). The four test gonads of
the RAD-51 benchmark are never run: they are sealed by the benchmark protocol
(`docs/BENCHMARK_PROTOCOL.md`), and nobody opens their outputs.

Time: Cellpose takes most of it. One RAD-51 gonad takes 1220 to 1460 s on the RTX 5090
(`docs/BENCHMARK.md`), so the 8 RAD-51 gonads take about 3 hours and all 19 runs about 7 hours.

### 2.1 Make the candidate tree (GPU)

PowerShell, in `<engine>`. `scripts/make_goldens.py --commit` makes a clean worktree of `<rc>` next to
`<engine>` (`germquant_wt_<rc7>`, with the models folder linked in) and runs the code from there with the
venv of `<engine>`. It can be stopped and started again: images already in the folder are skipped. So
`<golden-dir>/<rc7>` must not exist before the first start (`Test-Path` prints `False`).

```
git -C <engine> fetch origin
Test-Path <golden-dir>/<rc7>
$env:PYTHONIOENCODING = "utf-8"
Remove-Item Env:PYTHONPATH, Env:CUDA_VISIBLE_DEVICES, Env:GERMQUANT_MODELS -ErrorAction SilentlyContinue
$tags = (.venv\Scripts\python.exe -c "import json; from germquant.validate.benchmark_split import PREREGISTERED_ROLES as R; print(' '.join(r['tag'] for r in json.load(open('tests/golden/real_manifest.json')) if R.get(r['tag']) != 'test'))").Split(" ")
$tags.Count
.venv\Scripts\python.exe scripts\make_goldens.py tests\golden\real_manifest.json --out <golden-dir> --commit <rc7> --only @tags
```

`$tags.Count` must print 19 (every run whose benchmark role is not `test`). Start the last line through
the lab's GPU lock, after the project lead's go.

Then check `<golden-dir>/<rc7>/golden_manifest.json`: 19 runs, each with return code 0 and `git_sha`
`<rc7>` (a `-dirty` suffix means the worktree was not clean); config hash 421f8fa2a6b5 for the RAD-51
runs and 0908054e5db8 for the dry-ice runs without flags. The two variants run with `--no-coloc` and
`--no-spots` carry their own hash (runtime overrides are hashed), which must equal the hash of the same tag
in `<golden-dir>/bc62476` (`regression_diff.py` checks it, section 2.2). The `pipeline_version` column of
these tables comes from the install record of the venv of `<engine>` (for example 0.2.0.dev0), not from
`<rc>`; the comparisons ignore that column, so this is expected.

### 2.2 Compare (CPU)

Run everything below in `<engine>` (the one-liners read the manifest there), with the scripts of the
worktree:

```
$wt = "<path of germquant_wt_<rc7>, next to <engine>>"
$env:CUDA_VISIBLE_DEVICES = "-1"
Remove-Item Env:GERMQUANT_GOLDEN, Env:GERMQUANT_CANDIDATE, Env:GERMQUANT_GOLDEN_LEGACY -ErrorAction SilentlyContinue
```

1. The dry-ice runs, one by one, against `bc62476`:

   ```
   $dry = (<engine>\.venv\Scripts\python.exe -c "import json; from germquant.validate.benchmark_split import PREREGISTERED_ROLES as R; print(' '.join(r['tag'] for r in json.load(open('tests/golden/real_manifest.json')) if r['tag'] not in R))").Split(" ")
   $dry.Count
   foreach ($t in $dry) {
     <engine>\.venv\Scripts\python.exe $wt\scripts\regression_diff.py "<golden-dir>/bc62476/$t" "<golden-dir>/<rc7>/$t" --strict-cols --strict-ids --json "<golden-dir>/g4_<rc7>_$t.json"
     "$t exit $LASTEXITCODE"
   }
   ```

   `$dry.Count` must print 11, and each line must end with `exit 0`. Any difference, however small, is a
   finding: do not tag, and the project lead decides what happens next.

2. The RAD-51 runs have nothing to pass against: they are the new reference. Only the checks of
   `golden_manifest.json` above apply. Quote no count from them.

3. The gate, from the worktree, so that it tests the worktree's own code (its pytest step takes about 15
   minutes on the workstation), then the scope check on its own:

   ```
   git -C $wt status --short
   <engine>\.venv\Scripts\python.exe $wt\scripts\t5_gate.py --base <rc7>^1 --skip scope --markdown <golden-dir>\g4_<rc7>.md --json <golden-dir>\g4_<rc7>.json
   <engine>\.venv\Scripts\python.exe $wt\scripts\t5_scope_check.py --base <rc7>^1
   ```

   `git status --short` must print nothing. The gate must end with `t5_gate: INCOMPLETE (skipped: scope)`
   (exit code 3), with ruff, pytest and workstation at PASS and scope, golden, filelist and legacy at SKIP.
   The scope check ends in `FAIL` on purpose, and its `FROZEN` lines must be the list of section 1, item 3,
   and nothing else. `--base <rc7>^1` compares the release with `main` just before it. (On the merged
   commit the default base compares the commit with itself and checks nothing; the base 22d70eb of earlier
   gates fails by construction, because later pull requests changed frozen benchmark files on `main`.)

What the gate's golden steps mean for 0.2.0: `golden` and `filelist` compare a whole candidate tree with a
whole reference tree, and `legacy` with an older tree such as `8666f07`. No earlier tree holds the new
default, so none of the three is used for 0.2.0: the per-run comparisons of step 1 replace `golden` and
`legacy` for the dry-ice runs, and the RAD-51 runs become the reference. Never point `GERMQUANT_GOLDEN` or
`GERMQUANT_GOLDEN_LEGACY` at `bc62476` or `8666f07`: those trees also hold runs of the four test gonads.
Never build the detector bench cache (`scripts/bench_cache.py`) from `<golden-dir>/<rc7>`: its RAD-51 runs
carry the new `spots:` settings, so the cache's `spotmax_deployed` arm would no longer be the 8666f07
recipe.
From the next release on, `golden` and `filelist` compare with `<golden-dir>/<rc7>` of 0.2.0, the 19 runs
made here; `legacy` stays unset until the project lead defines it, so the gate runs without
`--require-golden` (with it, a skipped step counts as a FAIL).

### 2.3 Record

Keep the make_goldens log, the gate's markdown and JSON and the comparison reports next to the trees,
outside the repository. `<golden-dir>/<rc7>` is from now on the reference tree for config hash
421f8fa2a6b5: never run into it again (no `--force`) and never delete it. The GitHub release text says
that G4 passed, on which commit, with which images and against which tree; it quotes no counts.

If anything fails, do not tag. Fix it in a new pull request; its merge commit is the new `<rc>`, and G4
runs again, into a new folder, after a new go from the project lead.

## 3. The tag

- The tag goes on `<rc>`, or on a later commit on `main` that has changed nothing under `src/`, `config/`
  or `constraints/` and not `pyproject.toml` since `<rc>`:
  `git diff --name-only <rc> <tag-commit> -- src config constraints pyproject.toml` must print nothing.
  A change there means G4 again on the new commit.
- In practice the tag commit is the one that sets the release date: `date-released` in `CITATION.cff` and
  the heading of the 0.2.0 section in `CHANGELOG.md`, set to the tag day in one commit that changes
  nothing else.
- The tag commit is on `main`.

```
git ls-remote --tags origin
git tag -a v0.2.0 <tag-commit> -m "germquant 0.2.0"
git push origin v0.2.0
git ls-remote --tags origin
```

The first `ls-remote` records the tags before; the second must show `v0.2.0` added and every other tag
unchanged. Then make the GitHub release from `v0.2.0`, with the 0.2.0 section of `CHANGELOG.md` as its
text and no model weights attached. Zenodo archives the tag (once its GitHub integration is switched on)
and gives the DOI. The DOI goes into `CITATION.cff` and `README.md` ("Citing") in a later commit that
changes only documentation; the tag is not moved for it.

## 4. Model tags are never moved or deleted

Tags named `model-*` belong to model releases. `germquant get-model` downloads the nucleus model from the
release of `model-germline_nuclei_combined-v1` and checks it against the checksum in
`src/germquant/models_registry.py`. So:

- never delete or move a `model-*` tag or its GitHub release;
- push a release tag alone, by name (`git push origin v0.2.0`); never `git push --tags`, and never
  `--force` on a tag;
- check `git ls-remote --tags origin` before and after every tag push (section 3).

## 5. After the tag

Copies that should produce release results move to the tag only now, not at the merge (README, "Updating
to a new release"): `git checkout v0.2.0`, then `uv pip install --no-deps -e .`, then
`python -c "import importlib.metadata as m; print(m.version('germquant'))"` must print 0.2.0 (the value
`pipeline_version` records), and `germquant --version` must name 0.2.0 and the tag's commit.
`germquant --version` reads the version from the code, so it says 0.2.0 even before the install is
refreshed.
