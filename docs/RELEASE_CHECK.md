# Release check

What has to pass before a release of germquant is tagged, and how the tag is made. Written for 0.2.0;
later releases follow the same steps. The check on real images (G4, section 2) needs the lab's reference
images, its reference result trees and a GPU, so only the lab can run it. Everything else runs anywhere.

Placeholders used below:

- `<engine>`: a checkout of this repository with a working `.venv` and the nucleus model in `models/`.
- `<golden-dir>`: the folder that holds the reference result trees, one sub-folder per commit
  (`<golden-dir>/<sha>/<tag>/`), as `scripts/make_goldens.py` writes them.
- `<rc>`: the release candidate, the merge commit of the release pull request on `main`; `<rc7>` is its
  first 7 characters.
- `<switch7>`: the first 7 characters of the merge commit of the spot-default switch, the first commit
  on `main` whose `config/config.yaml` has config hash 421f8fa2a6b5 (protocol entry 23).

## 1. Before the release pull request is merged

1. CI is green on all four jobs.
2. On the release branch: `ruff check src tests scripts` and `pytest -q -rs -m "not model"`.
3. No frozen path is touched: `python scripts/t5_scope_check.py --base origin/main` on the release branch.
4. The config hashes are those of the switch and of the unchanged dry-ice config:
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

G4 runs the reference images with `<rc>` and compares every table, label image and run manifest with the
reference results, cell for cell. The release changes no number, so any difference is a finding.

### Which images

The reference set is `tests/golden/real_manifest.json`. The four test gonads of the RAD-51 benchmark stay
out: they are sealed by the benchmark protocol (`docs/BENCHMARK_PROTOCOL.md`), G4 does not run them, and
nobody opens their outputs. That leaves two choices:

- the 8 training and validation RAD-51 gonads: about 3 hours on an RTX 5090 (Cellpose takes most of
  it);
- those 8 plus the 11 dry-ice runs (7 gonads and 4 variants): about 7 hours. This is the recommended
  check: the dry-ice runs use their own config, which the switch did not change, so they also show that
  nothing else moved.

The reference tree for the RAD-51 gonads is the re-baseline made at the switch's merge commit,
`<golden-dir>/<switch7>`. The older trees (`bc62476`, `8666f07`) hold the previous default, so the RAD-51
runs differ from them by design. Run the same images that `<golden-dir>/<switch7>` holds: the gate
compares the two trees image by image. If there is no re-baseline tree, stop here; the project lead
decides how to proceed, and the decision is written down before any run.

### 2.1 Make the candidate tree

PowerShell, in `<engine>`. `scripts/make_goldens.py --commit` makes a clean worktree of `<rc>` next to
`<engine>` (`germquant_wt_<rc7>`, with the models folder linked in) and runs the code from there with the
venv of `<engine>`. It can be stopped and started again: finished images are skipped.

```
git -C <engine> fetch origin
$env:PYTHONIOENCODING = "utf-8"
Remove-Item Env:PYTHONPATH, Env:CUDA_VISIBLE_DEVICES, Env:GERMQUANT_MODELS -ErrorAction SilentlyContinue
$tags = (.venv\Scripts\python.exe -c "import json; from germquant.validate.benchmark_split import PREREGISTERED_ROLES as R; print(' '.join(r['tag'] for r in json.load(open('tests/golden/real_manifest.json')) if R.get(r['tag']) != 'test'))").Split(" ")
.venv\Scripts\python.exe scripts\make_goldens.py tests\golden\real_manifest.json --out <golden-dir> --commit <rc7> --only @tags
```

`$tags` holds the 19 runs of the recommended check (every run whose benchmark role is not `test`). For the
3-hour check, write `R.get(r['tag']) in ('train', 'val')` in place of `R.get(r['tag']) != 'test'`.

Then check `<golden-dir>/<rc7>/golden_manifest.json`: every run has return code 0, `git_sha` `<rc7>`
(a `-dirty` suffix means the worktree was not clean), config hash 421f8fa2a6b5 for the RAD-51 runs,
0908054e5db8 for the dry-ice runs without flags; the two variants run with `--no-coloc` and `--no-spots`
carry their own hash (runtime overrides are hashed), which must equal the hash of the same tag in the
reference tree (`regression_diff.py` checks it, section 2.2). The `pipeline_version` column of these
tables comes from the install record of the venv of `<engine>` (for example 0.2.0.dev0), not from `<rc>`;
the comparison ignores that column, so this is expected.

### 2.2 Compare

Run the gate from the worktree, so that it tests the worktree's own code. Its pytest step takes most of
the time (about 13 minutes on the workstation).

```
$wt = "<path of germquant_wt_<rc7>, next to <engine>>"
git -C $wt status --short
$env:GERMQUANT_GOLDEN = "<golden-dir>/<switch7>"
$env:GERMQUANT_CANDIDATE = "<golden-dir>/<rc7>"
$env:CUDA_VISIBLE_DEVICES = "-1"
<engine>\.venv\Scripts\python.exe $wt\scripts\t5_gate.py --base <rc7>^1 --markdown <golden-dir>\g4_<rc7>.md --json <golden-dir>\g4_<rc7>.json
```

`git status --short` must print nothing. `--base <rc7>^1` makes the scope check compare the release with
`main` just before it. (On the merged commit the default base compares the commit with itself and checks
nothing; the base 22d70eb of earlier gates fails by construction, because later pull requests changed
frozen benchmark files on `main`.)

Then the dry-ice runs against the tree they were last checked on (skip this for the 3-hour check):

```
$dry = (<engine>\.venv\Scripts\python.exe -c "import json; from germquant.validate.benchmark_split import PREREGISTERED_ROLES as R; print(' '.join(r['tag'] for r in json.load(open('tests/golden/real_manifest.json')) if r['tag'] not in R))").Split(" ")
foreach ($t in $dry) {
  <engine>\.venv\Scripts\python.exe $wt\scripts\regression_diff.py "<golden-dir>/bc62476/$t" "<golden-dir>/<rc7>/$t" --strict-cols --strict-ids
  "$t exit $LASTEXITCODE"
}
```

Run it in `<engine>` (the one-liner reads the manifest there). Each line must end with `exit 0`.

Pass: the gate prints `t5_gate: PASS`, with ruff, pytest, scope, golden, filelist and workstation at
PASS (golden and filelist name 19 images, or 8 for the 3-hour check, and 0 failing comparisons), and
every dry-ice comparison exits 0. The gate's legacy step reads SKIP, because `GERMQUANT_GOLDEN_LEGACY` is
not set: that step compares the whole candidate tree with an older tree such as `8666f07`, which the
RAD-51 runs no longer match. Until the project lead defines the legacy step for the new default, the gate
runs without `--require-golden` (with it, that SKIP counts as a FAIL), and the per-image dry-ice
comparisons above take its place.

### 2.3 Record

Keep the gate's markdown and JSON and the comparison output next to the trees, outside the repository.
The pull request and the release notes say that G4 passed, on which commit, with which images and which
reference tree; they quote no counts.

If anything fails, do not tag. Fix it in a new pull request; its merge commit is the new `<rc>`, and G4
runs again.

## 3. The tag

- Tag the commit that G4 passed. The only change allowed between that commit and the tag is the release
  date: `date-released` in `CITATION.cff` and the heading of the 0.2.0 section in `CHANGELOG.md`, set to
  the tag day in one commit that changes nothing else. `git diff --name-only <rc> <tag-commit>` must
  print nothing, or only those two files.
- Any change under `src/`, `config/`, `constraints/`, `workflow/` or `packs/`, or in `pyproject.toml`,
  after the G4 commit means G4 again on the new commit.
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
to a new release"): `git checkout v0.2.0`, then `uv pip install --no-deps -e .` so that `pipeline_version`
reads 0.2.0, then `germquant --version`.
