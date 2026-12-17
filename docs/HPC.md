# Running germquant on a SLURM cluster (Apptainer, NVIDIA GPU)

The cluster route runs one image per job, on one GPU, inside an Apptainer image. You build the image yourself from
`apptainer.def`. It holds the pipeline at one commit and every Python package at a pinned version. The nucleus model
and your images stay outside the image and are bound in at run time. The project publishes no image file (see
"License" in README.md, the SpotMAX item).

Read "What was run" at the end first. One image was built, and one gonad was run with it on two GPUs. Nothing else
on this page has been tested.

## What you need

- A Linux cluster with SLURM and Apptainer (on many clusters: `module load apptainer`). Docker is not needed.
- x86-64 nodes. The image is built for x86-64 only.
- An NVIDIA GPU of compute capability 8.0 or newer. The image's PyTorch (2.11.0 for CUDA 12.8) is built for 8.0,
  8.6, 9.0 and 12.0, among others, and the build checks for these four. Only 9.0 and 12.0 have run the image.
- An NVIDIA driver for CUDA 12.8: 570.124.06 or newer (NVIDIA's release notes for CUDA 12.8 Update 1). Check with
  `nvidia-smi` on a GPU node.
- The nucleus model `germline_nuclei_combined` (1.2 GB). Keep it at `<models>/models/germline_nuclei_combined`.
  `germquant get-model` downloads it and checks its sha256; with `GERMQUANT_MODELS=<models>` set, it stores it in
  `<models>/models/`.
- For the build: a Linux computer with Apptainer, and internet access to Docker Hub, GitHub, PyPI and
  download.pytorch.org.

## 1. Build the image

In a clone of the repository, checked out at a release tag:

```bash
git clone <repository-url> germquant
cd germquant
git checkout v0.2.0
apptainer build --fakeroot \
    --build-arg GERMQUANT_COMMIT="$(git rev-parse HEAD)" \
    --build-arg GERMQUANT_REPO=<repository-url> \
    --build-arg GERMQUANT_RECIPE_COMMIT="$(git rev-parse HEAD)" \
    "germquant-$(git rev-parse --short=12 HEAD).sif" apptainer.def
sha256sum germquant-*.sif > germquant.sif.sha256
```

- `<repository-url>` is the https address of this repository on GitHub (README.md, "Citing").
- The build fetches the pipeline at that commit from the repository, never from your folder, so local edits never
  reach the image. It stops unless the commit is a full 40-character hash.
- The build ends with an import test (`apptainer test` repeats it).
- The one build so far ran under WSL2 Ubuntu 24.04 with Apptainer 1.6.0. A build on a cluster node has not been
  tried. Some clusters allow `apptainer build --fakeroot` on compute nodes, others do not.
- The `Dockerfile` follows the same steps for Docker. It has never been built.

## 2. Put the files on the cluster

Copy the image, its `.sha256` file, the model folder, your images and `scripts/slurm_run_one.sbatch` (or a clone of
the repository at the same tag) to the cluster's work or scratch file system (rsync or Globus). Check the image
there with `sha256sum -c germquant.sif.sha256` in its folder. One layout, where `$WORK` stands for a folder of yours
on that file system:

```
$WORK/images/germquant-<short-commit>.sif
$WORK/models/models/germline_nuclei_combined
$WORK/inputs/       your images
$WORK/recipes/      your recipe files, if any
$WORK/results/
```

## 3. Check the GPU

In a short interactive job on a GPU node:

```bash
apptainer exec --nv --bind "$WORK/models:/opt/germquant/models:ro" \
    "$WORK/images/germquant-<short-commit>.sif" germquant check-gpu
```

It should name the GPU and print a line that starts with "OK".

## 4. Run one image

`scripts/slurm_run_one.sbatch` runs one image on one GPU. First fill in its `#SBATCH` placeholders: `<ACCOUNT>`,
`<GPU_PARTITION>` and `<QOS>`. Some sites need a GPU-specific QoS: one cluster refused `normal` on its GPU partitions
and needed `gpu-normal` (December 2026). If your site has no QoS, switch that line off as the script says. Then:

```bash
export GERMQUANT_SIF=$WORK/images/germquant-<short-commit>.sif
export GERMQUANT_MODELS=$WORK/models
export GERMQUANT_WORK=$WORK
sbatch --export=ALL scripts/slurm_run_one.sbatch \
    "$WORK/inputs/<image>.nd2" /opt/germquant/config/config.yaml "$WORK/results/<image>_run1"
```

The three arguments:

- The image. It must lie under `$GERMQUANT_WORK`, which is bound at the same path inside the image.
- The recipe. `/opt/germquant/config/config.yaml` is the default recipe of the image's version. A `.yaml` file of
  your own must lie under `$GERMQUANT_WORK`. A word without a slash is a profile name (`config/profiles/<name>.yaml`
  inside the image), for example `rad51_foci`.
- The output folder. It must lie under `$GERMQUANT_WORK` and be new or empty.

The job log (`germquant-one_<job id>.out`, in the folder you submit from) records the node, the GPU and driver, the
Apptainer version, the image's sha256, the pipeline commit inside the image, the `check-gpu` result and the run time.
The job stops before the run when `check-gpu` fails, so it never runs Cellpose on the CPU while it holds a GPU.

Keep the log with the results. The image holds no `.git` folder, so the `git_sha` column of the tables does not name
the commit; the log does.

The script asks for 16 CPUs, 60 GB of memory and 2 hours. These are what the one recorded job requested, not
measured needs.

## 5. Check your own cluster before a large batch

Do this once for each cluster, GPU type and image:

1. Pick one image that you have already counted, with the same version and recipe, on a computer you trust. That
   run is the reference.
2. Run the same image on the cluster with `scripts/slurm_run_one.sbatch`, into a new output folder.
3. Compare the two output folders with `scripts/regression_diff.py`. Use any computer with germquant installed, or
   the copy inside the image, for example:

   ```bash
   apptainer exec --bind "$WORK:$WORK" "$WORK/images/germquant-<short-commit>.sif" \
       python /opt/germquant/scripts/regression_diff.py "$WORK/reference/<image>" "$WORK/results/<image>_run1"
   ```

`regression_diff.py` compares every table cell by cell and the label images, and checks that both runs used the same
`config_hash`. It ignores the columns that differ between any two runs: `git_sha`, `run_timestamp`,
`pipeline_version` and `file_path`. It exits 0 when everything matches, 1 when something differs and 2 when it finds
no reference images (a wrong reference folder). It demands exact equality, so read its report:

- A `row count` line for the nuclei or spots table, or a difference in the `n_spots` or `in_germline` column, means
  the counts differ. Do not pool such runs.
- Small differences in measured columns, such as `volume_um3`, can come from a different GPU. In the recorded
  cluster run every count matched, but some nucleus volumes differed slightly; this script reports such differences.

## Many images with Snakemake (not tested on a cluster)

`workflow/Snakefile` submits one SLURM job per image (Snakemake 8 or newer, with the SLURM executor plugin).
Snakemake runs on the login node, outside the image, and imports germquant there to list the files. So install the
same version there: `pip install -e ".[workflow]"` in the repository folder. Each job then runs the command
`germquant`, which must start the image: `scripts/germquant-apptainer` is a wrapper for that (put it first on PATH,
named `germquant`). The wrapper has not been tested.

`config/profiles/slurm/` and `config/profiles/alpine/` are untested examples of Snakemake profiles. The test suite
pins both folders, so copy one to a folder of your own, edit the copy (account, partition, QoS, GPU request) and pass
that folder to `--workflow-profile`. The `alpine` example asks for `--qos=normal`, which one cluster refused on its
GPU partitions (see step 4). Its comment points to `docs/HPC_ALPINE.md`, which now only points to this page.

For a germquant project, `germquant project export-commands STUDY --shards N` writes the job lines for a SLURM array
(docs/PROJECTS.md, "Shards and SLURM"). This has not been tried on a cluster either.

## Batches that span the move to 0.2.0

Version 0.2.0 changes the default spot settings, so runs with the default recipe, and with the recipes built on it,
count spots differently from earlier versions (CHANGELOG.md lists which recipes).

- Finish a batch that you started with an older version on that version (the same image file).
- Start runs with 0.2.0 in a new output folder (for Snakemake, a new `output_root`).

Snakemake's resume goes by the `_done/<idx>.done` markers alone. It does not notice a new version, a new image or a
new config, so a resumed batch would mix counts of both settings in one output tree, and `batch_summary.csv` does
not check that the `config_hash` agrees across images. The same holds when you swap the image in the middle of any
batch (the image holds the `config/` folder of its commit). Project mode (`--config project=DIR`) runs every job
again after a config change.

## On a Windows PC with WSL2

Run (a) below used the image on a Windows PC under WSL2 (Ubuntu 24.04). There `--nv` bound the wrong driver files
("GPU access blocked by the operating system"). Binding WSL's own driver folder instead worked:

```bash
apptainer exec --cleanenv --bind /usr/lib/wsl --env LD_LIBRARY_PATH=/usr/lib/wsl/lib \
    --bind "<models>:/opt/germquant/models:ro" germquant-<short-commit>.sif germquant check-gpu
```

On a Linux cluster use `--nv`.

## What was run

One check: one gonad (one full-size confocal z-stack from a lab imaging set), one run each.

- The image was built once, with the pipeline at commit ae2153b, from this `apptainer.def` as it stood before it
  was added to the repository (only its comments have changed since). The repository's own `apptainer.def` at
  ae2153b is an older file that wraps a Docker image. Commit ae2153b is before 0.2.0, so the image counted with
  the earlier default spot settings.
- The recipe was the lab's RAD-51 counting recipe: Cellpose nucleus segmentation on the GPU, germline, axis and
  SpotMAX spots.
- The reference was a native run of the same stack on the lab's Windows PC (no container).

| Run | Where | GPU | Run time |
|---|---|---|---|
| Reference | lab Windows PC, native install | RTX 5090 (compute capability 12.0) | 1445 s |
| (a) | the same PC, the image under WSL2 | the same RTX 5090 | 1882 s |
| (b) | a university SLURM cluster, the same image file | a MIG slice (2g.35gb) of an NVIDIA H200 NVL (compute capability 9.0) | 3199 s (the run itself) |

Results against the reference:

- (a): no difference found. The same number of nuclei, of germline nuclei and of spots, no nucleus with a different
  spot count, and the same nucleus volumes, centroids and axis positions.
- (b): the same number of nuclei, of germline nuclei and of spots, and no nucleus with a different spot count. Every
  spot lay within 0.1 um of a reference spot. Some nucleus volumes differed slightly.

The times come from one run each and are not a benchmark. Run (a) read its input from the Windows drive through WSL,
which may explain part of its extra time (not measured). Run (b) had 2 of the 7 compute slices of one card.

## Not tested

- An image of version 0.2.0. The check above used an image of commit ae2153b.
- A build on a cluster node, and any build from the `Dockerfile`.
- `scripts/slurm_run_one.sbatch` as shipped. It is the job file of run (b), with the site values made placeholders,
  the paths made arguments, and a stop when `check-gpu` fails.
- Any GPU other than the two above, and other MIG slice sizes.
- More than one image on a cluster, job arrays, Snakemake on a cluster (`workflow/Snakefile` with the profiles in
  `config/profiles/slurm/` or `config/profiles/alpine/`), `scripts/germquant-apptainer`, and
  `project export-commands --shards`.
- Input formats other than .nd2, and movies.
- Any other cluster.
