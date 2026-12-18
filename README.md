# germquant: nucleus segmentation and RAD-51 spot counting in C. elegans germlines

[![CI](https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting/actions/workflows/ci.yml/badge.svg)](https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting/actions/workflows/ci.yml)

This program takes a confocal image of a worm germline (a `.nd2` file), finds every nucleus in 3D,
decides which nuclei belong to the gonad, and counts the RAD-51 spots inside each one. The answers
come out as spreadsheet files (`.csv`) that open in Excel, plus a picture you can glance at to
confirm it worked and 3D mask files you can load into Imaris if you want to check the segmentation.

If the image also has a PGL-1 channel, the same run measures how much SYP signal sits in the
P granules around each nucleus (the colocalization stage). The full SYP-3 / PGL-1 heat shock
analysis for the ccw77 strain lives in `analysis/coloc/` and has its own README.

You do not need to know how to code to use the basic version. This guide assumes you have never
opened a terminal. Unfamiliar words are explained in "Words you might not know" near the end.

## Which computer, and how the commands are written

The program runs on three kinds of computer:

- Windows or Linux with an NVIDIA graphics card (RTX 30, 40 or 50 series). Fastest. It was developed
  and checked on a Windows computer with an RTX 5090; "the workstation" on this page means a computer
  of this kind.
- An Apple Silicon Mac (M1, M2, M3 or M4 chip): uses the Mac's own graphics chip for the slow part.
  It is slower than an NVIDIA computer, so use it for a few images at a time and send big batches
  to an NVIDIA computer or a cluster.
- Any other computer, without a usable graphics card: everything runs on the processor. The automated
  tests run this way; a full-size image has not been timed, and the nucleus step is expected to take
  many hours per image (see "No NVIDIA graphics card (CPU only)").

Each needs a one-time set-up, described near the end of this page ("Setting up a Windows computer",
"Setting up a Linux computer", "Setting up a Mac"). Setting one up should take roughly twenty minutes
plus download time (an estimate; no set-up has been timed).

The Mac version has been checked with automated tests but has no recorded run on a real Mac. The
Mac times on this page are estimates, not measurements. If you run it on a Mac, run the `check-gpu`
command from the set-up section, then one image, and report how long it took and whether anything on
this page was wrong as an issue at
https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting/issues.

Every command in this guide is shown twice, once for Windows and once for a Mac. They differ only in
how the program is called and how paths are written. On Linux, type the Mac line in a terminal; Linux
paths start with `/home/you/` instead of `/Users/you/`, and there is no point-and-click file.

The differences:

| | Windows | Mac (and Linux) |
|---|---|---|
| Where you type | PowerShell (a blue window) | Terminal (a white window) |
| The program | `.venv\Scripts\germquant.exe` | `.venv/bin/germquant` |
| Paths | `C:\Users\you\images\worm1.nd2` | `/Users/you/images/worm1.nd2` |
| Point-and-click file | `quantify.bat` (drag the image onto it) | `quantify.command` (double-click it, then drag the image into the window) |
| The key that runs a command | Enter | Return (the same key) |

Putting a path into a command: delete the placeholder, including its quotes, then drag the file or
folder from File Explorer or Finder into the window. Windows pastes the path with quotes around it
when it contains a space; keep them. A Mac pastes the path with a backslash before each space and
no quotes; leave it exactly as pasted and do not add quotes.

Wherever this page says `you` in a path, it means your own user name on that computer.

Some sections below, the list in "All the commands" near the end and the pages in `docs/` show a command
only once, as `germquant ...`, not once per machine. When you type one, put `.venv\Scripts\germquant.exe`
in place of `germquant` on Windows, or `.venv/bin/germquant` on a Mac or Linux, in the program's folder (step 2
of "Running from a terminal").

## The short version: one image, drag and drop

Copy the image to your own computer first (the Desktop or an images folder). The results folder is
created next to the image, which often fails on a shared network drive (most accounts may not write
there) and is slow over the network.

Windows:

1. In the program's folder, find the file `quantify.bat`.
2. Drag your `.nd2` image onto `quantify.bat` and let go.
3. A black window opens and starts working. Leave it open. One image takes about 15 to 25 minutes.
4. When it prints `*** DONE! Your results are in: ***` followed by the results folder and then
   `Press any key to continue`, it is finished. Press any key and the window closes. The results are
   in a new folder next to your image, named `yourimagename_results`.

Mac:

1. In the program's folder, find the file `quantify.command`. The very first time, macOS refuses to
   open it because the file came from the internet. On macOS 15 or newer: double-click it, click
   Done on the warning, open System Settings, Privacy & Security, scroll to the bottom, click Open
   Anyway next to the message about quantify.command, enter your password, then double-click the
   file again and click Open. On macOS 14: right-click the file, choose Open, then click Open. You
   only do this once.
2. Double-click `quantify.command`. A Terminal window opens and asks for the image. Drag your `.nd2`
   file from Finder into that window (its path appears), then press Return. (Dropping the image
   onto the file's icon does nothing on a Mac; the file has to be opened first.)
3. The window starts working. Leave it open. We expect roughly 30 to 60 minutes, but this has not
   been timed yet.
4. When it prints `*** DONE! Your results are in: ***` followed by the results folder and then
   `Press Return to finish`, it is finished. Press Return; Terminal then shows `[Process completed]`
   and leaves the window open, which is normal. Close it with Command-W. The results are in a new
   folder next to your image, named `yourimagename_results`.

That is the whole procedure for a single RAD-51 image. The rest of this page explains the results,
how to run many images, how to run other kinds of images and time-lapse movies, and what to do when
something goes wrong.

## What you need

- A set-up computer: Windows or Linux with an NVIDIA graphics card, or a Mac, set up as described
  near the end of this page. A computer without a graphics card works too, but slowly.
- A copy of the per-gonad `.nd2` file on that computer. A whole-slide overview scan is not an
  input, whatever its name. The program checks the file header first: when it finds one plane of
  20 megapixels or more where it expects a z-stack, the run stops at once and says so (the message
  starts with `REFUSED`; see "If something breaks"). Use the individual gonad files.
- Time. About 20 minutes per image with an RTX 5090, longer on a Mac or a slower card, and many
  hours on the processor alone. The computer does the
  work; you wait. Do not start Imaris or another heavy program on the same machine while it runs
  (they compete for the graphics memory).

## Running from a terminal

Use this when the point-and-click file does not work, when you want to choose where the results
go, when your image is not the standard DAPI / SYP / RAD-51 panel, or when you want to process a
whole folder or a time-lapse movie (see "Time-lapse movies"). "All the commands" near the end lists
every command the program has, one line each.

1. Open the terminal.
   - Windows: click the Start menu, type `PowerShell`, click "Windows PowerShell". A blue window
     opens.
   - Mac: press Command and Space, type `Terminal`, press Return. A white window opens.
   - Linux: open your desktop's terminal application.
2. Go to the program's folder: type `cd`, then a space, then drag the program's folder from File
   Explorer (or Finder) into the window, then press Enter. The line will look like one of these:

   Windows:
   ```
   cd "C:\Users\you\C_elegans_germline_masking_and_spot_counting"
   ```
   Mac:
   ```
   cd /Users/you/C_elegans_germline_masking_and_spot_counting
   ```
   The folder is the one the set-up cloned the code into (step 3 of the set-up for your computer).
   If the code came as a ZIP, the folder name ends in the version or `-main` unless someone renamed it.
3. Run one image. Copy the line for your machine, replace the two placeholder paths with yours
   (delete the placeholder and drag the file or folder in, as described at the top), press Enter.

   Windows:
   ```
   .venv\Scripts\germquant.exe run "C:\path\to\YOUR_IMAGE.nd2" --config config\config.yaml --out "C:\path\to\RESULTS_FOLDER"
   ```
   Mac:
   ```
   .venv/bin/germquant run /path/to/YOUR_IMAGE.nd2 --config config/config.yaml --out /path/to/RESULTS_FOLDER
   ```
   The first path is your image. The path after `--out` is any folder where you want the results
   saved (it is created if it does not exist).
4. Wait. When the blinking prompt comes back, it is finished.

### A whole folder at once

Windows:
```
.venv\Scripts\germquant.exe batch "C:\path\to\FOLDER_OF_IMAGES" --config config\config.yaml --out "C:\path\to\RESULTS_FOLDER"
```
Mac:
```
.venv/bin/germquant batch /path/to/FOLDER_OF_IMAGES --config config/config.yaml --out /path/to/RESULTS_FOLDER
```

This processes every `.nd2` under the folder, including sub-folders, one image at a time, and
skips whole-slide overview scans on its own (next paragraph). It writes one results sub-folder per
image and a `batch_summary.csv` listing them all with their nucleus counts and QC flags. Many
images can take hours; leave the window open. If it is interrupted, add `--resume` to the same
line: images whose results folder already holds a completion marker written with the same config,
the same stages, the same xy stride and the same nucleus model, and with no failed stage, are
skipped; the rest are processed, and the summary is rebuilt from every finished folder of the
study. Without `--resume` the batch reprocesses everything.

Overview scans are skipped in two ways. By name: a file whose name contains `10x` or `largeimage`
is left out without a message (the list is `io.exclude_patterns` in the config). And by the file
header, whatever the name: one plane of 20 megapixels or more is a stitched scan, not a z-stack
(the lab's camera frame has 7.4 megapixels). Each file skipped by its header is printed with its
reason before the first image, for example `skipped slide_overview.nd2: overview_scan: one plane
of 36992 x 39440 pixels (1459 megapixels), not a z-stack`, counted again after the `Done` line,
and named in the run manifest. No pixel of such a file is read, and it gets no results folder and
no row in `batch_summary.csv`. The header rule belongs to the recipes that analyse z-stacks. A
recipe for 2D images, such as `--profile generic_2d`, takes a large single plane as an image and
skips nothing by its header (`docs/PLANAR.md`, "Stitched overview scans", has the whole rule).

An `.nd2` that holds several stage positions is processed as its first position only, under the
file's own name, and the batch prints a warning that names the file. Split such a file into one
file per position first, and run those.

To drop particular gonads from a study (a fused carcass, a second germline limb), list their ids in
a JSON file and point `qc.exclusions_file` in the config at it. An entry matches whole name parts
only: `HS_male_07` drops `..._HS_male_07` but not `..._noHS_male_07` or `..._HS_male_070`. The
analysis-style file with `excluded_short_ids` and `excluded_batch` is accepted as is. Both `batch`
and the Snakemake workflow read it, and the excluded files are named in the run manifest. The run
manifest of a batch (`run_manifest.json` in the results folder) also names the files skipped by
their header, each with its reason, under `skipped_by_header`, and the files that hold several
stage positions under `multi_position`.

### Stacking the results of a batch

Windows:
```
.venv\Scripts\germquant.exe collect "C:\path\to\RESULTS_FOLDER"
```
Mac:
```
.venv/bin/germquant collect /path/to/RESULTS_FOLDER
```

writes one `batch_<table>.csv` per table next to `batch_summary.csv`: `batch_nuclei.csv`,
`batch_spots.csv`, `batch_granules.csv`, `batch_coloc.csv`, `batch_image_summary.csv`, plus the
tables of the optional stages (`batch_zones.csv`, `batch_partition.csv`, `batch_sc_tracks.csv`,
`batch_sc_per_nucleus.csv`, `batch_mask_audit.csv`, `batch_granule_tail.csv`) and of the signal check
(`batch_channel_crosstalk.csv`). Tables for stages
you did not run are still written, with a header row and no data. Run it whenever you like, for
example after reprocessing a few images.

### Staging pachytene by hand

Automatic pachytene staging was never reliable enough on these gonads, so it is drawn by hand once
per image and reused by every stage that needs it. `trace`, `restage` and the run or batch must all
be given the same `--profile` (or `--config`), because that file decides which traces file is
written and read; the `ccw77_partition` profile turns staging on and names the file.

Windows:
```
.venv\Scripts\germquant.exe trace "C:\path\to\RESULTS_FOLDER" --profile ccw77_partition
```
Mac:
```
.venv/bin/germquant trace /path/to/RESULTS_FOLDER --profile ccw77_partition
```

opens each finished image (DAPI grey, SYP red; scroll for single planes) and you click a line from
the pachytene start to its end, then press Enter. The line is saved in whole-image microns to the
traces file named by `staging.traces_file` in the profile. With staging on, the pipeline then
assigns every germline nucleus a zone (early, mid, late thirds of your line, or pre, post,
off_axis). After you redraw a line, recompute the zones without reprocessing the image:

Windows:
```
.venv\Scripts\germquant.exe restage "C:\path\to\RESULTS_FOLDER" --profile ccw77_partition
```
Mac:
```
.venv/bin/germquant restage /path/to/RESULTS_FOLDER --profile ccw77_partition
```

`trace` also takes optional image ids after the folder, `--traces PATH` (a different traces file,
relative to where you are), `--redo` (revisit traced images) and `--stride N` (display resolution,
default 2).

### Counting a second kind of focus (COSA-1 crossovers)

The spot counter is not tied to RAD-51. A profile can declare further instances of it, each on its
own channel role with its own table and nucleus column, for example COSA-1 crossover foci:

```
spots:
  instances:
    - name: crossover           # -> table spots_crossover, nuclei column n_spots_crossover
      role: crossover_foci      # a role you add to a channel map (do not edit the shipped maps)
      restrict_to_zone: late    # late-pachytene mean when the staging stage has run
      expected_from_germ_cell: true   # 6 per oocyte, 5 per spermatocyte, reported next to the mean
```

Detection parameters default to the `spots` block and can be overridden per instance. From config hash
421f8fa2a6b5 that block sets `effect_size_min` 0.0, `spot_radius_z_um` 0.6 and the cutoff floor, settings
adopted on RAD-51 only, and an instance inherits them; an instance that wants the previous values sets
them itself (`docs/BACKENDS.md`).

### Choosing what to measure (profiles)

Instead of `--config config/config.yaml` you can name a profile with `--profile`:

| Profile | What it runs |
|---|---|
| `rad51_foci` | nuclei, germline, gonad axis, RAD-51 foci (no PGL-1 or colocalization) |
| `spotmax_8666f07` | the previous default (config hash 84bdda5a5230 up to commit 68768d2; runs with this profile record config hash 973ea460c133, because the hash is taken over the file text) with every setting as it was: effect-size filter 3.0, z radius equal to the xy radius, no cutoff floor; the recipe the RAD-51 benchmark scored as "SpotMAX deployed" (see "Before you trust the numbers") |
| `segmentation_only` | nuclei, germline and gonad axis only, no spots or colocalization (for Imaris surfaces) |
| `n2_sc` | adds the SC tracer for fragmentation (see `docs/SC_TRACING.md`) |
| `ccw77_partition` | the SYP-3 / PGL-1 partition analysis: lamin envelopes, hand-traced staging, the Imaris-calibrated granule recipe, on top of `config/config_ccw77.yaml` |
| `generic` | samples that are not a worm germline (cultured cells, yeast, sections): nuclei with the stock Cellpose model and puncta per nucleus, every worm stage off (see `docs/GENERIC_PROFILE.md`) |
| `live_syp2` | live GFP::SYP-2 time-lapse series with no DNA stain: nuclei segmented on the GFP channel (`segmentation.nuclei.channel: central_element`), germline, axis and signal QC per timepoint, the fixed-image stains off; run with `--t all` (see "Time-lapse movies" below and `docs/TIMELAPSE.md`, which also has the training loop for a GFP nucleus model) |
| `bench_log_tuned`, `bench_spotmax_tuned` | benchmark development profiles, not validated recipes: the experimental `log` spot backend and SpotMAX with the spot parameters chosen on the RAD-51 benchmark's train and val gonads (`docs/BENCHMARK.md`, "Tuning on train and val"); everything else as `spotmax_8666f07` |

Windows:
```
.venv\Scripts\germquant.exe run "C:\path\to\YOUR_IMAGE.nd2" --profile rad51_foci --out "C:\path\to\RESULTS_FOLDER"
```
Mac:
```
.venv/bin/germquant run /path/to/YOUR_IMAGE.nd2 --profile rad51_foci --out /path/to/RESULTS_FOLDER
```

A profile is a short file in `config/profiles/` that switches stages on or off on top of a base
config. Every optional stage can also be switched off on the command line with `--no-<stage>`
(`--no-spots`, `--no-coloc`, `--no-granule`, `--no-axis`, `--no-germline`, `--no-envelope`,
`--no-staging`, `--no-partition`, and so on). The staging stage has to run before the partition
zones or a late-pachytene spot mean can exist. The `alpine` and `slurm` folders in
`config/profiles/` are untested example job settings for a SLURM cluster, not names for `--profile`.

### Samples that are not a worm germline

`--profile generic` runs the nucleus segmentation (stock Cellpose-SAM), the per-nucleus
measurements and the SpotMAX puncta count on any 3D stack with a nuclear stain and an optional
puncta channel, with every *C. elegans* stage (germline isolation, gonad axis, staging, envelope,
SC tracing, partitioning) switched off; `in_germline` then reads True for every nucleus. Its channel
map, `config/channel_maps/generic_nuclei_puncta.yaml`, resolves channels by descriptive name or by
position. `docs/GENERIC_PROFILE.md` says what each output column means outside the worm, how to
adapt the recipe in a study profile (your channel names, spot radius, filename pattern).

### Single-plane (2D) images

`--profile generic_2d` is the same recipe for images with one plane: an image whose header and stack have
one plane runs as a 2D image (objects segmented on the plane, `area_um2` instead of a volume, every spot at
z 0, label and spot images written as YX, the pixel size taken from the file's own xy calibration), and a 3D
stack runs as a 3D stack (without the z-column merge of spots, which `generic_2d` switches off, so its spot
counts can differ from those of `--profile generic`). The key behind it, `io.planar`, and `io.voxel_size_um`
for files without a pixel size, are described in `docs/PLANAR.md` ("Single-plane runs");
`germquant info IMAGE` says whether an image has a single plane. Single-plane time series are refused in this
release.

A 3D stack can also have its objects outlined on one projection or one plane while its spots are still counted
in 3D (`segmentation.nuclei.project`); the default recipes of the `cultured_cells` and `budding_yeast` packs
below work this way (`docs/PLANAR.md`, "Projected runs").

### Using nucleus masks you already have

If the nuclei (or cells) were already outlined in another program, such as Cellpose, Cell-ACDC or ilastik, a
recipe can read those masks instead of segmenting: `segmentation.nuclei.labels_from` names each image's masks
file, and everything after segmentation (measurements, spots, QC, tables) runs as usual. `docs/LABELS.md` shows
the setting, the file formats it reads and what it refuses (a time-lapse among them).

### System packs (new in 0.2)

A system pack bundles the recipes and pinned models for one kind of sample, picked by name:

    germquant pack list
    germquant pack show celegans_germline
    germquant pack check celegans_germline
    germquant run GONAD.nd2 --pack celegans_germline --out results/GONAD

`--pack celegans_germline` gives exactly the numbers and the config_hash of `--config config/config.yaml`;
the run manifest also records the pack and the device. `germquant pack show ID` prints a pack's card: its
recipes and their status, its models and how to cite it. `germquant pack fetch-models ID` puts a pack's models
in place (it reuses Cellpose's own cache when it can), and `germquant pack install PATH` installs a pack someone
gave you as a folder or zip. `docs/PACKS.md` explains packs, where they live, how
to install one and how to make one.

Two packs for other samples ship as provisional versions (0.1.0, not validated yet): `cultured_cells` (nuclei
and DNA repair foci) and `budding_yeast` (whole cells and spots). Each can fetch a real public example image:

    germquant pack fetch-models budding_yeast
    germquant pack fetch-example budding_yeast
    germquant run IMAGE --pack budding_yeast --out results/example

`pack fetch-example` saves the image in your own user folder, not the program's folder, and prints its path
(`IMAGE` above) and the `run` line for it.

`germquant assemble` stacks images kept as one TIFF per channel into the one OME-TIFF germquant reads
(`docs/PACKS.md`).

### Projects (new in 0.2)

A project is a folder that holds one study: the pack and recipe it uses, its images, any changes to the
recipe, the models trained for it and the results. A project made in napari and one run from a terminal or a
cluster are the same folder, and they write the same files.

Without typing commands: in napari, the Project dock of the germquant plugin (napari-germquant 0.2) makes a
project from a pack, adds the images, sets the channel roles and the recipe's parameters, runs the images and
shows which are done, stale or failed. It runs the engine's own commands, below, so its numbers are those of a
terminal run. The plugin has its own repository and install guide: https://github.com/ryan-eastman/napari-germquant

From a terminal (the same commands on Windows and on a Mac, typed as described under "Which computer, and how
the commands are written"):

    germquant project new STUDY --pack cultured_cells --images "D:/scope/2026-10-20/*.ome.tif"
    germquant project add STUDY MORE_IMAGES_FOLDER
    germquant project edit STUDY --role foci="Cy3 RAD-51" --dry-run
    germquant project run STUDY
    germquant project status STUDY
    germquant project collect STUDY

`project run` skips the images already done, and `--shard 1/3` (with 2/3 and 3/3) splits a project over three
jobs, for example a SLURM array; `project export-commands` prints these commands, or writes them into a script
with `--out FILE`. They are written for Linux, a Mac or SLURM unless you add `--shell ps1`, which writes them
for Windows PowerShell. A movie in a project runs every timepoint, as `run --t all` does, into
`results/<image_id>/t000/`, `t001/` and so on (see "Time-lapse movies").
`docs/PROJECTS.md` explains the project folder, recipe edits and channel roles, project models, the run logs,
status, Snakemake and moving a project to another computer.

Spot settings can be tuned on a project's own images. Once the images have run, click every spot of a few
nuclei in the napari plugin's Spot tuning dock, which saves them. Click all of them: in a nucleus you clicked,
a real spot you left out counts as a false detection when the program finds it. Then run
`germquant tune-spots --project STUDY`: it scores a range of thresholds against your clicks, saves the scores
in the project's `tuning/` folder and prints the line that applies the best one,
`germquant tune-spots --project STUDY --apply tuning/RUN_ID`. Applying it changes the project's recipe, so
every image then has to run again (`docs/TUNING.md`).

### Segmentation only (no spot counting)

Add `--no-spots` to the run or batch command. It skips the RAD-51 spot detection, so it is much
faster and cannot get stuck on a difficult image. You still get the nucleus table, the 3D nucleus
label image for Imaris, and the montage; the spots table is empty and no spots image is written.

Windows:
```
.venv\Scripts\germquant.exe run "C:\path\to\YOUR_IMAGE.nd2" --config config\config.yaml --out "C:\path\to\RESULTS_FOLDER" --no-spots
```
Mac:
```
.venv/bin/germquant run /path/to/YOUR_IMAGE.nd2 --config config/config.yaml --out /path/to/RESULTS_FOLDER --no-spots
```

`--no-coloc` skips the PGL-1 / SYP colocalization stage in the same way.

### Checking what is in an image

Windows:
```
.venv\Scripts\germquant.exe info "C:\path\to\YOUR_IMAGE.nd2"
```
Mac:
```
.venv/bin/germquant info /path/to/YOUR_IMAGE.nd2
```

prints the channel names and the voxel size without loading the pixels. Use it whenever you are not
sure which config to pick (next section). For a movie it also prints a `timepoints` line: how many
timepoints the file holds and, for an `.nd2`, how far apart they are. For an `.nd2` it also lists each
channel's exposure, laser power, emission filter and camera mode as the file's own description records
them. Check those against your own notes: the description can be wrong, for example by giving every
channel the same exposure.

### Other file formats

The pipeline was built and validated on Nikon `.nd2` stacks, and those need nothing extra. It can
also read TIFF and OME-TIFF (`.tif`, `.tiff`, `.ome.tif`), Zeiss `.czi`, Leica `.lif` and OME-Zarr
(`.zarr`, `.ome.zarr`) through the bioio readers, which are an optional install. The TIFF and OME-TIFF
readers, at pinned versions, come with the optional readers line of the set-up sections below. The
`.czi`, `.lif` and OME-Zarr plugins are in no pinned set: `uv pip install -e ".[readers]"` from the
repository folder installs all of them (or install just `bioio` plus the plugin for your format; the error
message names the one you need). Every format comes out as the
same stack (channel, z, y, x) with the voxel size in microns and the channel names as the file reports
them, so the channel map matches by those names, and a file without a readable voxel size is flagged
`voxel:UNREADABLE_assumed_isotropic_1um` exactly as an `.nd2` would be. One scene per file: a file with
several scenes or positions stops with a message asking you to split it into one scene per image. A
time-lapse (more than one time point) is read one timepoint at a time with `--t` (see "Time-lapse movies").
Without `--t` it stops with a message that the file is a time-lapse; where that message says `t=<index>`,
type `--t` and the timepoint number. The time stamps of these files are not read yet. `germquant info` and `germquant run` take
these files. `germquant batch` (and the Snakemake workflow) take a folder of them when the config lists their
suffixes in `io.input_suffixes`, as `config/profiles/generic_2d.yaml` does; in a study profile of your own:

```yaml
io:
  input_glob: "**/*"
  input_suffixes: [".ome.tif", ".tif"]
```

A suffix is the whole format suffix, so `.tif` does not pick up `x.ome.tif`. Each image's id, which names its
results folder, is the file name without that suffix (`x.ome.tif` is the image `x`). Two files of one folder with
one id in different formats (`x.nd2` and an export `x.tif`), or twice in one format (`x.tif` and `x.TIF`, where the
file system tells letter case apart), would share that folder, so the batch keeps the first by name (`x.nd2` before
`x.ome.tif` before `x.tif`) and prints the others as left out. germquant's own output images
(`<id>__nuclei_labels.tif` and the like) are never taken for inputs, and with `io.input_suffixes` set nothing under
an `--out` folder inside the input folder is either (results next to the images, `--out` the input folder itself,
are fine). Label images of other tools kept next to the images, such as Cellpose's `x_masks.tif` or the labels files
of docs/LABELS.md, match a listed suffix too and would be taken for images: leave them out with
`io.exclude_patterns`, which replaces config.yaml's list, so keep its entries, for example
`exclude_patterns: ["*largeimage*", "*10x*", "*_10x_*", "*_masks.tif"]`. Without `io.input_suffixes` a batch
processes the `.nd2` files of the folder, as it always has.

A sample sheet gives each image's design columns (genotype, sex, treatment, replicate and the others) when the
file names do not follow the naming convention: `germquant batch FOLDER ... --samples samples.csv` (also on
`germquant run` and `germquant collect`). docs/PROJECTS.md, "Sample sheet", describes the file. A movie cannot
take one in this release (`run --t` refuses it).

### Checking the graphics chip is being used

Windows:
```
.venv\Scripts\germquant.exe check-gpu
```
Mac:
```
.venv/bin/germquant check-gpu
```

On a computer with an NVIDIA card it names the card. On a Mac the output should contain the words "Apple
Silicon GPU via Metal" and a line starting with "OK". If it says "No accelerator", the nucleus
segmentation will run on the processor and take hours; see "If something breaks" (on a computer set up
with the CPU-only route, that message is expected).

## Which config file to use

The config file tells the program which channel is which and holds every tunable setting. Pick the
one that matches your image; everything else stays the same. (The files are written with forward
slashes here; on Windows `config/config.yaml` and `config\config.yaml` are the same file.)

| Config | Image type | What runs |
|---|---|---|
| `config/config.yaml` | N2-style DAPI / SYP / RAD-51, with or without a fourth PGL-1 channel | nuclei, germline isolation, RAD-51 spots; colocalization only if a PGL-1 channel is present |
| `config/config_ccw77.yaml` | ccw77 four-colour IF: DAPI / PGL-1::GFP (477) / SYP-3::mCherry (545) / LMN-1 (640) | nuclei, germline isolation, SYP-3 / PGL-1 colocalization with the lamin envelope; there is no RAD-51 channel so spot counting skips itself |
| `config/config_n2dryice.yaml` | the N2 dry-ice set (a fixation test, not the standard prep: regression use only) | as `config.yaml` |

The channel assignments themselves are in `config/channel_maps/`. Channels are matched by name
(the laser line, for example `405`, `477`, `545`, `640`) with a fixed-position fallback. If the
`info` command shows names that are not in the map, or the montage shows the wrong channel in the
wrong place, the map needs editing; ask whoever maintains the tool rather than guessing. Which
wavelength carries which protein changes between experiments (in the N2 panels 477 is SYP; in ccw77
477 is PGL-1 and 545 is SYP-3), so confirm it by eye on a new experiment before trusting any table.

## Your results: where they are and what they mean

Inside the results folder, every file starts with the image name followed by two underscores.

| File | What it is |
|---|---|
| `..._nuclei.csv` | The main result. One row per nucleus. `n_spots` is the RAD-51 count in that nucleus. `in_germline` is True for gonad nuclei and False for gut, debris and other tissue; ignore the False rows. `axis_position_norm` is the position along the gonad (0 = distal tip, 1 = proximal end) when the automatic axis fit succeeded. With a PGL-1 channel there are also `n_granules` and `granule_volume_um3` per nucleus. |
| `..._spots.csv` | One row per RAD-51 spot: 3D position, which nucleus it is in, brightness and effect size. For deeper analysis. |
| `..._granules.csv` | One row per PGL-1 granule (only with a PGL-1 channel). |
| `..._coloc.csv` | The SYP / PGL-1 colocalization metrics, one row per operand (only with a PGL-1 channel). See `docs/COLOCALIZATION.md` for what each column means. |
| `..._image_summary.csv` | One row of totals for the image: nucleus counts, mean spots per nucleus, the headline colocalization numbers, QC pass or fail and the flags behind it, and `segmentation_method`, which must say `cellpose` (see "If something breaks"). |
| `..._montage.png` | The picture to look at every time: each channel, the nucleus outlines and the detected spots side by side. If this looks wrong, the numbers are wrong. |
| `..._nuclei_labels.tif` | The 3D nucleus map, with the voxel size stored in the file. Load it into Imaris as Surfaces to check the segmentation. |
| `..._spots.tif` | The detected spots as a 3D image on the same grid. Load it into Imaris as a channel (Edit, Add Channels) or run Imaris Spots on it (diameter about 0.4 um) to get Spots objects next to your Surfaces. |
| `..._channel_crosstalk.csv` | The signal check: whether one channel leaks into another, in the nuclei, around them and in the cytoplasm. The same check adds each channel's background, noise and signal-to-noise to `..._image_summary.csv` (the `sig_` columns). See `docs/QC.md`. |
| `..._stages.json`, `..._done.json` | Which stages ran, were skipped or failed, with timings; and the marker that says the run finished (batch `--resume` looks for it). |
| `.parquet` copies | The same tables in a compact format for R or Python. |

Optional stages add their own tables next to these (`..._sc_per_nucleus.csv`, `..._zones.csv`,
`..._partition.csv`, `..._granule_tail.csv`, `..._mask_audit.csv`); they are written empty when the
stage is off, so a spreadsheet or script never finds a file missing.

To get the average number of RAD-51 spots per nucleus: open `..._nuclei.csv` in Excel or Numbers,
filter to `in_germline = True`, and average the `n_spots` column.

Every table also carries the image metadata parsed from the file name (date, genotype, treatment,
sex, replicate), the voxel size, the channel map that was used, and the version of the code, so a
result can always be traced back to how it was made.

### Before you trust the numbers

The default spot counter (`config/config.yaml`, config hash 421f8fa2a6b5) uses settings adopted in December
2026: no effect-size filter (`spots.effect_size_min` 0.0), a z radius of 0.6 um (`spots.spot_radius_z_um`)
and a floor under the automatic cutoff for hazy pictures (`spots.cutoff_floor_contrast` 1.0,
`spots.cutoff_fallback_contrast` 3.0; an image where the floor acted carries the flag
`spots:cutoff_floor_used`). Read its counts with these facts in mind (`docs/BENCHMARK_PROTOCOL.md`,
changelog entry 23):

- The effect size and the z radius did not pass the selection rule that the project's own tuning had
  frozen in advance: its verdict for SpotMAX was no change. The project lead adopted them by judgment of
  the pictures, after a second look at the benchmark's two validation gonads. Both values lie outside the
  search that the benchmark protocol registered for re-tuning SpotMAX, and `docs/SPOTMAX_VALIDATION.md`
  found the old effect-size minimum of 3 a knife-edge, with lower values over-counting on its gonads. No
  public evidence supports the new pair.
- The floor was designed after floods were seen on lab images, a kind of failure already known from a
  public row of the benchmark's test results (protocol section 3 and changelog entry 21).
- The change is post hoc and outside the RAD-51 benchmark protocol's decision rules: it came after the
  benchmark's test, and that protocol kept the previous default (protocol entry 23).
- There is no test result for the new default, and none can be computed on the benchmark's four test
  gonads: the protocol allows each method family two scorings there, and SpotMAX has used both. Any
  agreement on the benchmark's training or validation gonads, or on the images the settings were chosen
  on, is in-sample and not an accuracy estimate.
- Known weak spots in the lab's own checks: over-counting in crowded nuclei (heat-shocked males),
  under-counting on the pictures of one imaging session, and haze that leaves the automatic cutoff
  normal, which the floor does not catch.
- `docs/SPOTMAX_VALIDATION.md` and the benchmark's test results describe the previous default (config
  hash 84bdda5a5230), and that test is not independent of it either: its June calibration and its
  heat-shock check used the four gonads that later became test gonads. No public comparison with Imaris
  or hand counts exists for a strain other than N2, for either recipe. Before reporting absolute counts,
  count a few gonads in Imaris and compare.

The previous default: `--profile spotmax_8666f07` runs it in place of `config/config.yaml`, with the same
settings and the same per-stage hashes; its runs record config hash 973ea460c133, not 84bdda5a5230,
because the hash is taken over the file text. On the benchmark's eight training and validation gonads,
the previous default's settings, run on the CPU with the code of commit 68768d2 (0.2.0 changes its spot
code only in comments and docstrings) and the nuclei of the engine's reference outputs of commit
bc62476, gave the same spot tables, nucleus tables and label images as those outputs
(`docs/BENCHMARK.md`, "The previous default"); `--profile spotmax_8666f07` itself was not run on real
images. In the benchmark documents (`docs/BENCHMARK_PROTOCOL.md`, `docs/FINAL_SCORING.md`,
`docs/BENCHMARK.md`) "SpotMAX deployed" keeps meaning this recipe (the 8666f07 recipe, config hash
84bdda5a5230), and so does any earlier registered test that names "SpotMAX deployed". For `rad51_foci`
or `n2_sc` with the previous counter, save the matching overlay as a .yaml file (anywhere; the bare name
`spotmax_8666f07.yaml` is found in the checkout's `config/profiles/`) and pass it with `--config`:

`rad51_foci` with the previous counter:
```
extends: spotmax_8666f07.yaml
coloc:
  enabled: false
```

`n2_sc` with the previous counter:
```
extends: spotmax_8666f07.yaml
sc:
  trace:
    enabled: true
  min_fragment_length_um: 0.5
coloc:
  enabled: false
```

Default-config results made from commit 8666f07 up to 68768d2 carry `config_hash` 84bdda5a5230 in
their tables and manifests (d20d4321faad if made on a Mac, on Linux or in UTF-8 mode before the codec
pin, `tests/README.md`). Tell them apart from 0.2.0 runs by `config_hash` and `git_sha`, not by the
version string (`pipeline_version`): a copy updated to 0.2.0 keeps writing 0.2.0.dev0 until its install
is refreshed ("Updating to a new release").

The `in_germline` decision uses SYP signal and spatial connectivity, never the spot count; on 14
validation gonads the nuclei it kept held about 97 percent of the RAD-51 spots. It can admit sperm
masses and somatic nuclei that touch the gonad; for the ccw77 colocalization analysis that mattered,
and the audit and the fix are described in `analysis/coloc/README.md`.

Numbers from a Mac and from the workstation: the nucleus segmentation runs with slightly different
arithmetic on the two machines (the Mac uses 32-bit numbers on its graphics chip, the workstation
16-bit), so masks can differ a little. Before pooling results from both, run the same gonad on
each and compare the tables (`scripts/regression_diff.py` does this cell for cell). Everything after
segmentation is identical arithmetic on both.

## The colocalization stage

When the channel map resolves a PGL-1 channel, the run also segments the P granules, builds a thin
cytoplasmic shell around each germline nucleus (anchored to the lamin envelope when a lamin channel
is present), and measures how much SYP signal coincides with the granules inside that shell. The
headline columns are `shell_pearson`, `shell_manders_m1` and `shell_manders_m2` in
`..._image_summary.csv`; the per-operand detail is in `..._coloc.csv`. The reasoning behind the
region choice and the meaning of every column are in `docs/COLOCALIZATION.md`.

The stage-resolved analysis of SYP-3 partitioning into P granules under heat shock (partition
coefficient, hand-traced pachytene zones, controls, figures) lives in `analysis/coloc/`, and the
same analysis now runs inside the pipeline as the `ccw77_partition` profile. Whether the SYP channel
carried a live signal at all is recorded by the `partition_syp_snr` and `partition_measurable`
columns of `..._image_summary.csv` (`docs/PARTITION_QC.md`).

## Time-lapse movies (new in 0.2)

A movie (a time-lapse) is the same z-stack recorded again and again, for example in live GFP::SYP-2
imaging. germquant runs every timepoint of it as an ordinary image, measures how far the sample drifted
between timepoints, and follows each nucleus from one timepoint to the next. This section assumes you
have run a single image from a terminal.

Use a Nikon `.nd2` movie: its header gives the number of timepoints and the time each was taken, so
speeds come out per minute. The other formats ("Other file formats") can be read one timepoint at a time
as well, but their time stamps are not read yet, and the movie steps were built and tried on `.nd2`
movies. Copy the movie to your own computer first: every timepoint is read from it, which is slow over the
network, and a few later options read it again. A movie can be tens of gigabytes, so check the free space
first.

Run a movie from a terminal with `--t`, as below, or in a project (see "Projects"), which runs every
timepoint on its own. A project writes each movie to its `results/<image_id>/` folder; steps 4 to 6 below
take that folder as `MOVIE_RESULTS`. If you drop an `.nd2` movie onto `quantify.bat` or `quantify.command`,
run it without `--t`, or put it in a folder for `batch`, only its first timepoint is processed, as one
ordinary image, and nothing warns you.

Use the settings `--profile live_syp2`. A live worm has no DNA stain, so this profile finds the nuclei on
the GFP::SYP-2 channel: the channel whose name contains `EGFP`, `GFP`, `488` or `477`. If the movie also
has a brightfield channel (a name containing `Brightfield`, `BF`, `TD` or `Trans`), it is used to
cross-check the drift. For every timepoint the profile keeps germline isolation, the gonad axis and each
channel's background and signal-to-noise, which show the bleaching. It switches off the stages that need
RAD-51, PGL-1, lamin or a hand-drawn pachytene line. A movie with another marker or other channels needs
its own channel map; ask whoever maintains the tool. The same settings are in the C. elegans pack as
`--pack celegans_germline --recipe live_syp2`.

### How long it takes

Each timepoint takes about as long as one image, so a movie of 25 timepoints runs overnight on the
workstation, and longer on a Mac. That is why step 2 below checks one timepoint first. `register` and the
tracking commands need no graphics card and are quick by comparison.

### A first movie, step by step

Open the terminal and go to the program's folder (steps 1 and 2 of "Running from a terminal").
`MOVIE.nd2` stands for your movie and `MOVIE_RESULTS` for the folder of its results.

1. Check the file. Look for a line starting `timepoints :`: it gives the number of timepoints and, for an
   `.nd2`, the interval in seconds (without this line, the file holds a single timepoint). The hint on that
   line, `t=<index>`, means `--t` on the command line, as in steps 2 and 3. Also look for a channel name
   with GFP in it.

   Windows:
   ```
   .venv\Scripts\germquant.exe info "C:\path\to\MOVIE.nd2"
   ```
   Mac:
   ```
   .venv/bin/germquant info /path/to/MOVIE.nd2
   ```
2. A quick check of the first timepoint only, at a quarter of the resolution:

   Windows:
   ```
   .venv\Scripts\germquant.exe run "C:\path\to\MOVIE.nd2" --profile live_syp2 --out "C:\path\to\MOVIE_CHECK" --t 0 --xy-stride 4
   ```
   Mac:
   ```
   .venv/bin/germquant run /path/to/MOVIE.nd2 --profile live_syp2 --out /path/to/MOVIE_CHECK --t 0 --xy-stride 4
   ```
   writes a folder `t000` inside `MOVIE_CHECK` with the usual files of one image. Open its
   `..._montage.png` and check that the nuclei are outlined on the GFP channel. This run is only for that
   look; never use its numbers.
3. The whole movie. Timepoints are numbered from 0: `--t all` runs every one, `--t 7` only timepoint 7,
   `--t 0-24` a range.

   Windows:
   ```
   .venv\Scripts\germquant.exe run "C:\path\to\MOVIE.nd2" --profile live_syp2 --out "C:\path\to\MOVIE_RESULTS" --t all
   ```
   Mac:
   ```
   .venv/bin/germquant run /path/to/MOVIE.nd2 --profile live_syp2 --out /path/to/MOVIE_RESULTS --t all
   ```
   processes the timepoints one after another, each into its own folder (`t000`, `t001` and so on). A
   timepoint that fails is noted and the others carry on. The last lines say how many timepoints are done,
   how many failed and how many passed QC, and name each failed one; then open `..._series_summary.csv`
   (see "What a movie gives you"). If the run was interrupted or some timepoints failed, run the same line
   again with `--resume` added: timepoints already finished with the same settings and the same nucleus
   model are skipped.
4. Measure the drift:

   Windows:
   ```
   .venv\Scripts\germquant.exe register "C:\path\to\MOVIE_RESULTS"
   ```
   Mac:
   ```
   .venv/bin/germquant register /path/to/MOVIE_RESULTS
   ```
   writes `..._register_shifts.csv`, a table of how far the whole sample moved between timepoints, which
   the next step subtracts. It changes no image and no table of the timepoints. Then read what it prints:
   - The `quality` line: the second number (after the drift is taken out) should be well below the first.
     If it is not, run the same line again with `--taper 0.25 --reference t0` added. `--taper 0.25` fades
     out the edges of the field, and `--reference t0` measures every timepoint against the first one
     instead of the one before.
   - The number of capped steps: a step longer than 5 um is shortened to 5 um and counted as capped. If
     you moved the stage or refocused by hand during the movie, a real step can be longer; see "Per-gap
     caps and the acquisition record" in `docs/TIMELAPSE.md`.
   - With a brightfield channel, a cross-check line measures the drift on it as well and counts the steps
     where the two disagree; if it counts any, try the same `--taper 0.25 --reference t0` line. Without
     brightfield it says the cross-check was skipped, which is fine.

   If the germline slides along inside the worm, its front and back moving differently, run the first
   line of this step once more with only `--mode piecewise` added (it cannot take `--reference t0`), and
   add `--registration piecewise` to the line of step 5. (`register` is not `register-model`, which adds a
   trained model to the model registry.)
5. Follow the nuclei from timepoint to timepoint:

   Windows:
   ```
   .venv\Scripts\germquant.exe track-link "C:\path\to\MOVIE_RESULTS"
   ```
   Mac:
   ```
   .venv/bin/germquant track-link /path/to/MOVIE_RESULTS
   ```
   writes `..._track_points.csv` and `..._tracks.csv` (see "What a movie gives you" below) and prints how
   many tracks it made and how many are `full length` (followed through the whole movie). This default
   gives each nucleus the identity of the nucleus it overlaps most at the timepoint before. It needs
   nothing extra, but it cannot bridge a timepoint where a nucleus was missed.

   Optional: on simulated movies, where every nucleus's identity is known, `--backend laptrack_flow` made
   the fewest identity mistakes of the methods compared. It needs one more package, laptrack. The optional
   readers and tracker line of the set-up sections installs it; otherwise install it once in the program's
   folder:

   Windows:
   ```
   uv pip install -c constraints/desktop-2026-09.txt "laptrack==0.17.1"
   ```
   Mac:
   ```
   uv pip install -c constraints/mac-arm64-2026-09.txt "laptrack==0.17.1"
   ```
   Then run the `track-link` line of this step again with `--backend laptrack_flow` added; its two tables
   replace those of the default. If it prints a line starting `note: the local consensus`, the movement at
   the timepoints that line names may be larger than it searches, and its links there may be wrong: check
   those timepoints in the strips of step 6.
6. Look at the tracks:

   Windows:
   ```
   .venv\Scripts\germquant.exe track-strips "C:\path\to\MOVIE_RESULTS" --out "C:\path\to\MOVIE_STRIPS" --max-tracks 50
   ```
   Mac:
   ```
   .venv/bin/germquant track-strips /path/to/MOVIE_RESULTS --out /path/to/MOVIE_STRIPS --max-tracks 50
   ```
   writes one picture per followed nucleus (here the first 50 tracks by number), with one tile per
   timepoint and that nucleus in the middle of each tile. If the texture or the neighbours change suddenly
   between two tiles, the track jumped to another nucleus there. A dark tile with a dash is a timepoint
   where the track has no nucleus, and a slow dimming along the strip is bleaching. The number in each
   picture's name is the track's `time_track_id`. These pictures are to a movie what the montage is to one
   image. `--image file` gives sharper tiles but reads the movie again, so the movie must still be where it
   was in step 3.
7. Optional: stack the tables.

   Windows:
   ```
   .venv\Scripts\germquant.exe collect "C:\path\to\MOVIE_RESULTS"
   ```
   Mac:
   ```
   .venv/bin/germquant collect /path/to/MOVIE_RESULTS
   ```
   writes `batch_nuclei.csv` and the other batch tables with every timepoint in them (their image ids end
   in `_t000`, `_t001` and so on) and `batch_series_summary.csv`. The drift and track tables are already
   one file per movie and are not stacked.

### What a movie gives you

In `MOVIE_RESULTS`, `...` stands for the movie's name, as in "Your results":

| File or folder | What it is |
|---|---|
| `t000`, `t001`, ... | One ordinary results folder per timepoint, with the files described in "Your results"; the timepoint is part of every file name (`MOVIE_t007__nuclei.csv`). Each folder also keeps a small, coarse copy of the image (`..._ref_stride<k>.npy`) that the drift and strip steps read: do not delete these. |
| `..._series_summary.csv` | Open this first. One row per timepoint: when it was taken, the nucleus counts, QC pass or fail, and each channel's background and signal-to-noise (the `sig_` columns), which show the bleaching. |
| `..._series.json` | The record of the run: the timepoints asked for, finished and failed, and the settings. |
| `..._register_shifts.csv` | From `register`: one row per timepoint with the step and the total drift in um, whether the step was capped, and the quality before and after. `--mode piecewise` writes `..._register_piecewise.csv`, one row per piece of the germline per timepoint. |
| `..._track_points.csv` | From `track-link`: one row per nucleus per timepoint. `time_track_id` is the number that follows one nucleus through the movie (not `track_id`, which numbers SC fragments in other tables); `image_id` and `nucleus_id` find the same nucleus in that timepoint's `..._nuclei.csv`. |
| `..._tracks.csv` | From `track-link`: one row per followed nucleus. It gives how many timepoints the nucleus was seen in (`n_points`), whether it was followed through the whole movie (`is_full_length`), its speed (`speed_um_per_min`), its movement along the gonad (`axis_velocity_um_per_min`) and how its SYP signal changed (`intensity_slope_norm_per_min`). The SYP change is measured against the other nuclei of the same timepoint, so bleaching cancels out. |

`speed_um_per_min` and `axis_velocity_um_per_min` are measured after the drift is taken out. Drift measured
on the GFP channel includes the average movement of the germline itself, so these two columns are movement
relative to the rest of the germline (with `--registration piecewise`, relative to the germline nearby).
The movement along the gonad as the microscope saw it, drift included, is `axis_velocity_raw_um_per_min`.

### Checking the tracks by hand, and other trackers

The strips show where a track jumped. To measure how often that happens, follow a few nuclei yourself.
Pick them before anyone tunes the tracking settings, and while you compare settings look only at the
scores of half of them (step 3), or the test is no longer blind.

1. Let the program pick 16 nuclei at the first timepoint. This writes them, with their positions in um,
   to `MOVIE__validation_picks.csv` in `MOVIE_RESULTS`:

   Windows:
   ```
   .venv\Scripts\python.exe scripts\pick_validation_nuclei.py "C:\path\to\MOVIE_RESULTS"
   ```
   Mac:
   ```
   .venv/bin/python scripts/pick_validation_nuclei.py /path/to/MOVIE_RESULTS
   ```
2. Open the movie in Imaris, find each picked nucleus (check on one nucleus first that the positions
   match), follow it, and add one row to that file for every later timepoint: `hand_track_id`,
   `t_index`, `z_um`, `y_um`, `x_um`. Write germquant's timepoint numbers, which start at 0; Imaris
   counts from 1.
3. Score the tracks:

   Windows:
   ```
   .venv\Scripts\germquant.exe track-validate "C:\path\to\MOVIE_RESULTS" --points "C:\path\to\MOVIE_RESULTS\MOVIE__validation_picks.csv"
   ```
   Mac:
   ```
   .venv/bin/germquant track-validate /path/to/MOVIE_RESULTS --points /path/to/MOVIE_RESULTS/MOVIE__validation_picks.csv
   ```
   prints PASS or FAIL and writes `..._track_validation.csv`, one row per point you followed. The
   worksheet's details and the pass thresholds are in `docs/TIMELAPSE.md`, "Validating the linking".

   To compare tracking settings (the default against `--backend laptrack_flow`, rigid against
   piecewise), add `--set constraint` to this line: it scores only the half of the picks marked
   `constraint`. Score the setting you chose once with the plain line, which also judges the `holdout`
   half that nobody has looked at.

To track in another program instead, `track-export` writes the movie's nucleus labels as a Cell-ACDC
folder, and `track-import` turns a result from Cell-ACDC, TrackMate or Imaris into the same two track
tables (an Imaris table needs `--time-base 1`, since Imaris counts timepoints from 1). The tables hold
whichever of `track-link` and `track-import` ran last. `docs/TIMELAPSE.md`, "Tracking", shows both
commands.

### Before you trust movie numbers

- No tracking result has been checked against nuclei followed by hand yet. Every step is tested on small
  made-up movies, and the tracking methods were compared on simulated movies in which every nucleus's
  identity is known; that says which method does better, not how often it is right on a real movie. Look
  at the strips, and follow a few nuclei by hand (above), before you report speeds or tracks.
- No nucleus model trained on live GFP images ships yet. `live_syp2` uses the model trained on DAPI,
  which can split one nucleus's SYP signal into several objects, so treat the nucleus counts and outlines
  of each timepoint as approximate and check the montages. In these runs `volume_um3` follows the SYP
  signal, not the nuclear envelope, and the DNA columns are empty. `docs/TIMELAPSE.md` ("Segmenting
  without DAPI") shows how to train a model on your own movies.
- An `.nd2` that holds several stage positions is read as its first position only.
- A movie in a format other than `.nd2` has no time stamps yet, so its "per minute" columns are per
  timepoint.

Everything else is in `docs/TIMELAPSE.md`: the other registration and linking options, exchanging tracks
with Cell-ACDC, TrackMate and Imaris, the worksheet for nuclei followed by hand, and training a nucleus
model for live images.

## If something breaks

On either machine:

- A red error saying the `.venv` folder is missing: the program is not installed on this
  computer. See the set-up section for your machine.
- "file not found": the image path is wrong. Delete the placeholder and drag the `.nd2` into the
  window to paste it correctly (Windows adds quotes for you; a Mac adds backslashes; leave either
  as it is).
- "no such file or directory" (Mac) or "The term '.venv\Scripts\germquant.exe' is not recognized"
  (Windows) when typing a command: the window is not in the program's folder. Run the `cd` line
  from step 2 of "Running from a terminal" again.
- "Permission denied", "Read-only file system" or "Access is denied" right after the Results line:
  the image is on a folder you cannot write to (a network share, for example). Copy the image to your own computer
  and run it from there, or use the terminal route with `--out` pointing at a folder of yours.
- `REFUSED: ... looks like a stitched overview scan, not a z-stack`: the file header shows one
  plane of 20 megapixels or more where this recipe expects a z-stack, so the program takes the
  file for a whole-slide overview scan. It stopped before reading any pixel and wrote no results
  (a new results folder stays empty). Give it the z-stack files of the individual fields (on a
  worm slide, the gonads) instead. If the file is one large 2D image that you do want analysed,
  use a recipe for 2D images, for example `--profile generic_2d` (see "Single-plane (2D)
  images"). A batch skips such an `.nd2` and lists it instead of stopping ("A whole folder at
  once"); if a batch says `Every file under ... was skipped as an overview scan by its header`,
  the folder held no other image to process. A TIFF or another format is checked when its turn
  comes in a batch: that one image fails with this message and the batch goes on.
- A warning that a file `holds 13 stage positions (P = 13)` (or another number): the `.nd2` was
  saved with several stage positions in one file. The program reads one position per file, so
  only the first position is analysed, under the file's name, and the others are not. The run
  still finishes, and its numbers are those of the first position alone. Split the file into one
  file per position and run those. The run manifest notes such a file under `multi_position`.
- The window says `Cellpose failed on cuda (...); not retrying on the CPU` (on a Mac: `on mps`):
  the nucleus step failed on the graphics chip, for example because the graphics memory was full.
  The program used to start the same step again on the processor, which for a full-size image
  takes many hours to days. It no longer does: the image fails, and no result is written for it
  (no tables, no label images, no completion marker). A single run ends with the error. A batch
  marks the image as failed, with `EXCEPTION:Cellpose failed on ...` in its row of
  `batch_summary.csv`, and goes on with the next image. What to do: close Imaris and any other
  program that uses the graphics card, then run the image again. For a batch, run the same
  command again with `--resume`: it skips the finished images and redoes the failed ones. If the
  message goes on with `this is the computer's main memory, not the graphics memory`, the
  computer itself ran out of memory and the graphics card is not the problem: close other
  programs and run the image again; if it happens again, the image is too large for the nucleus
  step on this computer (the `info` command prints its size).
- The window says `Cellpose failed on cuda (...); retrying on the CPU.` (without "not"): the same
  failure on a small job, up to 2,000 Cellpose network tiles, the 256-pixel squares Cellpose cuts
  an image into (one 2D image of camera size is 169 tiles, a full-size z-stack about 94,000). The
  run does not stop: the nucleus step is done once more on the processor, which takes longer. If
  that fails as well, the standard config finishes the image with the rough backup method (see
  "It said DONE but the montage shows blocky ..." below). One more case gives this line: with
  `GERMQUANT_DEVICE` set to anything but `cpu` (`germquant project run` sets it when the project
  or the command names a device), the second attempt runs on the graphics chip again, whatever
  the size of the job.
- Using the processor on purpose: two settings change the rule above. `GERMQUANT_DEVICE=cpu` runs
  the nucleus step on the processor from the start, which takes many hours to days for a
  full-size image. `GERMQUANT_CPU_RETRY_MAX_TILES=unlimited` brings the long retry back (never
  after a main memory error). Each is typed on a line of its own in the terminal before the
  command, and holds for that window until it is closed: on Windows
  `$env:GERMQUANT_DEVICE = "cpu"`, on a Mac `export GERMQUANT_DEVICE=cpu`, and the other one in
  the same way. `docs/BACKENDS.md`, "The CPU retry of the built-in `cellpose`", has the details.
- It said DONE but the montage shows blocky, merged, fragmented or missing nuclei: the nucleus
  step did not run the trained model. Open `..._image_summary.csv` and look at the
  `segmentation_method` column; it must say `cellpose`. If it says `classical`, Cellpose could not
  run (it is not installed, or the graphics set-up failed) and a rough backup method was used; run
  `check-gpu` and run the image again. With Cellpose installed, a missing trained model stops the run
  instead, with an error that says where it looked; the `get-model` command from the set-up section
  fetches the model.
- It found 0 nuclei, or the montage shows the wrong channels: the image's channel names do not
  match the config. Run the `info` command on the file and compare with `config/channel_maps/`.
  Tell whoever maintains the tool.
- The window closed instantly: run the command from the terminal so the error stays on screen.
- The spot step takes much longer on one image than on the others, or the log says `FLOODED`: that
  image is probably flooded with signal or an artefact. The run keeps only the brightest candidate
  spots (`spots.max_spot_candidates`, 30000) so it still finishes, but the spot count of that image
  is a floor, not a measurement. If you only need the segmentation, rerun with `--no-spots`.
- A movie gave results for one timepoint only: it was dropped onto the point-and-click file, run without
  `--t`, or run with `batch`. Run it as in "Time-lapse movies".
- `REFUSED:` when running a movie: it was given something a movie cannot take in this release, and the
  message says which: a sample sheet (`--samples`), post-stages that are switched on (extra measurement
  steps another installed package adds, `--post-stages`), settings that read nucleus masks from files, or
  settings that run images as single planes. No timepoint has run yet; run it again without that.
- "--resume applies to a time series": on `run`, `--resume` works only together with `--t` (a movie). For
  a folder of single images, use `batch` with `--resume`.
- `track-link` stops with a long error whose last line says "the laptrack_flow backend needs the
  timelapse extra": install it once as shown in step 5 of "Time-lapse movies", or leave out `--backend` to
  use the default.
- `register` says "no reference volumes": the small image copies a movie run keeps are missing. Run the
  same `run ... --t all` line again with `--resume` added; it writes them back without redoing the
  segmentation (the movie must still be where it was).
- Anything else: copy the red text and send it to whoever maintains the tool, or open an issue at
  https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting/issues, together with what
  `--version` prints (`.venv\Scripts\germquant.exe --version` on Windows, `.venv/bin/germquant --version`
  on a Mac or Linux).

Windows:

- A blue box saying "Windows protected your PC" when you double-click `quantify.bat` (this happens
  when the code was downloaded as a ZIP): click "More info", then "Run anyway". If it keeps
  happening, use the terminal route instead of double-clicking.
- "out of memory" mentioning CUDA or the GPU: the graphics memory was full. Close other heavy
  programs, especially Imaris, and run it again. Only one image can run at a time on one graphics
  card. If the window also says `not retrying on the CPU`, the nucleus step of that image failed
  and it has no results: a full-size image is not redone on the processor, though a small job
  still is (both cases are described under "On either machine"). In a batch, run the same command
  again with `--resume` afterwards. To use the processor for a full-size image on purpose,
  `GERMQUANT_DEVICE=cpu` runs the nucleus step there from the start, and
  `GERMQUANT_CPU_RETRY_MAX_TILES=unlimited` brings the long retry back ("Using the processor on
  purpose" under "On either machine" says how to type them).

Mac:

- macOS refuses to open `quantify.command` ("cannot be opened", "not opened", or "Apple could not
  verify"): this is the once-only check described in step 1 of the short version. macOS 15 or
  newer: click Done, then System Settings, Privacy & Security, Open Anyway. macOS 14: right-click
  the file, Open.
- A message that `quantify.command` "could not be executed because you do not have appropriate
  access privileges" (or "Permission denied" from Terminal): in Terminal, in the program's folder,
  run `chmod +x quantify.command` once (step 7 of the Mac set-up).
- `check-gpu` says "No accelerator": torch was installed without Metal support, or the Mac has an
  Intel chip. Redo step 4 of the Mac set-up exactly as written (torch must come from the plain
  install, not the Windows `cu128` address). Intel Macs can still run everything, only much more
  slowly, on the processor.
- The window says "Cellpose failed on mps ..." (the message mentions "MPS backend out of
  memory"): the image did not fit in the graphics memory. What happens next depends on the size
  of the job (both cases are described under "On either machine"). For a full-size gonad the line
  goes on with "not retrying on the CPU": the run stops and the image gets no results, because
  the processor would need many hours to days for it (never timed on a Mac). Close other
  applications and run it again, or run that image on an NVIDIA computer. For a quick look only,
  `--xy-stride 2` runs at half resolution, but never use those numbers. For a small job, such as
  one 2D image, the line ends with "retrying on the CPU." and the run carries on using the
  processor. To use the processor for a full-size image on purpose, `GERMQUANT_DEVICE=cpu` runs
  the nucleus step there from the start, and `GERMQUANT_CPU_RETRY_MAX_TILES=unlimited` brings the
  long retry back ("Using the processor on purpose" under "On either machine" says how to type
  them).
- The first run stops with a message about "command line developer tools" or `xcrun`: click
  Install in the dialog that appears and run the command again when it has finished.
- A run that worked before is now very slow: check that `check-gpu` still says Metal; a macOS
  update can require reinstalling torch (step 4 of the Mac set-up).

## Running many images on a SLURM cluster

In the one recorded cluster run, one image took longer than on the desktop RTX 5090; the point of a
cluster is running a hundred images at once, one GPU job per image, while your own computer stays free.

The cluster route runs one image per GPU job inside an Apptainer image that you build yourself from
`apptainer.def` (self-contained; the project publishes no image file). `docs/HPC.md` has the build, a
one-image job script (`scripts/slurm_run_one.sbatch`), how to check your own cluster against a run you
trust (`scripts/regression_diff.py`), and what was and was not tested: one gonad was run through an
image of an earlier commit, once on each of two GPUs (an RTX 5090 under WSL2 and a MIG slice of an H200
NVL on a cluster), with the same counts as a native run. No image of 0.2.0 has been built. Snakemake
on a cluster, `scripts/slurm_run_one.sbatch` as shipped, the `Dockerfile` (never built) and the example
profiles in `config/profiles/alpine/` and `config/profiles/slurm/` are untested. Finish a batch started
before 0.2.0 on its old version, and start 0.2.0 runs in a new output folder.

The batch workflow is `workflow/Snakefile`. The `alpine` and `slurm` folders in `config/profiles/` are
its untested example job settings, passed to Snakemake with `--workflow-profile`, not to `--profile`;
copy one and change the account, partition and QoS names for your site.

A project runs there too: `project export-commands STUDY --shards N` writes the job lines for a SLURM array,
or Snakemake runs one job per image with `--config project=/path/to/STUDY` (`docs/PROJECTS.md`, "Shards and
SLURM" and "Snakemake"). For a movie, use a project or `run --t`: `batch` and the folder workflow process a
movie as its first timepoint only.

## Getting the nucleus model (every computer)

The trained nucleus model is a single file, 1.2 GB, named exactly `germline_nuclei_combined` with
no extension. It is not in the download; it is published as a release on the GitHub page of this
project, and the program can fetch and check it for you. In the terminal, in the program's folder,
after the install steps below:

Windows:
```
.venv\Scripts\germquant.exe get-model
```
Mac:
```
.venv/bin/germquant get-model
```

It downloads the file into `models/models/` inside the program's folder, checks it byte for byte,
and prints "verified and installed". Run it again any time; if the file is already there and
correct it says so and downloads nothing. If you were given the file some other way, put it at
`models/models/germline_nuclei_combined` yourself and run the same command to check it.

A model you trained yourself and added with `register-model` (a profile then names it in
`segmentation.nuclei.cellpose_model`) is checked the same way with `get-model NAME`, which never downloads
it. `docs/TRAINING.md` shows how to train one on your own images: export slices from finished runs
(`export-training`), correct them, then `train-nuclei` and `register-model`.

## Setting up a Windows computer (one time)

Requirements: 64-bit Windows, an NVIDIA GPU (RTX 30, 40 or 50 series), about 10 GB free disk.
Without an NVIDIA card, follow the same steps but take step 4 from "No NVIDIA graphics card (CPU
only)" below.

1. Install Python 3.11 from python.org and tick "Add Python to PATH" during the install.
2. Install the `uv` helper: in PowerShell, `pip install uv`.
3. Get this code with git. If `git --version` gives an error, install Git for Windows from
   git-scm.com first (the default choices are fine). Then, in PowerShell, in the folder where the
   program should live (your user folder, where PowerShell starts, is fine):
   ```
   git clone --branch v0.2.0 https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting
   ```
   This makes the folder `C_elegans_germline_masking_and_spot_counting` with release 0.2.0 in it. git
   says the copy is in "detached HEAD" state; that is normal for a release. A copy made with git lets
   every result record the exact code it came from (the `git_sha` column of every table). The ZIP of
   the release on the GitHub page also works, but a ZIP holds no git record: every table then says
   `git_sha` `unknown`, and only `pipeline_version` (0.2.0) tells which code made it.
4. In PowerShell, go into the folder (`cd C_elegans_germline_masking_and_spot_counting`, Enter), then
   run these one at a time. The second and third take several minutes and print a lot:
   ```
   uv venv --python 3.11
   uv pip install "torch==2.11.0" "torchvision==0.26.0" --index-url https://download.pytorch.org/whl/cu128
   uv pip install -c constraints/desktop-2026-09.txt --extra-index-url https://download.pytorch.org/whl/cu128 -e ".[gpu,sc]"
   uv pip install -c constraints/desktop-2026-09.txt --extra-index-url https://download.pytorch.org/whl/cu128 spotmax cellacdc
   ```
   The constraints file pins 20 packages (torch, Cellpose, SpotMAX, numpy, scikit-image and the
   others the numbers depend on most) at the versions of the workstation that made the reference
   results. The packages those bring in are not pinned and resolve to their current releases, so an
   install made later can differ in them.

   Optional: the TIFF and OME-TIFF readers and the `laptrack` tracker for time-lapse movies, with
   pinned versions. Skip this if you only read `.nd2` files, which never go through these readers:
   ```
   uv pip install -c constraints/desktop-2026-09.txt -c constraints/readers-2026-10.txt bioio bioio-base bioio-tifffile bioio-ome-tiff "laptrack==0.17.1" "zarr==3.1.6" "numcodecs==0.16.6" "kerchunk==0.2.10" "donfig==0.8.1.post1" "google-crc32c==1.9.0" "ujson==6.1.0"
   ```
5. Get the nucleus model: `.venv\Scripts\germquant.exe get-model` (see "Getting the nucleus model").
6. In the same window, confirm the GPU is seen: `.venv\Scripts\germquant.exe check-gpu` should
   name your card and print a line starting with "OK".
7. Test the whole thing by dragging a small `.nd2` onto `quantify.bat`.

### No NVIDIA graphics card (CPU only)

On a Windows or Linux computer without a usable NVIDIA card, step 4 is instead the install that the
automated tests use (`.github/workflows/ci.yml`, without their test tools), with torch built for the
processor:
```
uv venv --python 3.11
uv pip install "torch==2.11.0" "torchvision==0.26.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install -c constraints/ci-cpu-2026-10.txt -e ".[gpu,spots,sc,timelapse]" numba
```
For the optional readers line, put `constraints/ci-cpu-2026-10.txt` in place of
`constraints/desktop-2026-09.txt`. `check-gpu` then says "No accelerator", which is expected here.
The program runs, but the nucleus step runs on the processor and takes many hours to days for a
full-size image (not timed). Counts from a CPU run, or from an image retried on the processor, have
not been compared with GPU runs; do not pool them with GPU results without checking one gonad both
ways (`scripts/regression_diff.py` compares two results folders cell for cell).

## Setting up a Linux computer (one time)

Requirements: 64-bit Linux on an x86-64 processor, an NVIDIA GPU (RTX 30, 40 or 50 series) with a
driver recent enough for CUDA 12.8 (`nvidia-smi` prints the highest CUDA version the driver
supports), about 10 GB free disk. Without an NVIDIA card, take step 4 from "No NVIDIA graphics card
(CPU only)" above.

What has been run: the automated tests install the CPU-only route on Ubuntu 24.04 for every change.
The GPU lines below are the Windows lines with Linux paths and have not been run on a Linux desktop.
For a cluster, use the container instead (`docs/HPC.md`).

1. Install curl, git and two system libraries for OpenCV, as the container recipe (`apptainer.def`)
   does. On Ubuntu 24.04:
   ```
   sudo apt install curl git libgl1 libglib2.0-0t64
   ```
   Older Ubuntu and Debian releases call the GLib package `libglib2.0-0`; other distributions have
   the same packages under similar names.
2. Install the `uv` helper, then close the terminal and open it again:
   ```
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```
   Check with `uv --version`. If the computer has no Python 3.11, uv fetches one in step 4.
3. Get this code (the "detached HEAD" message is normal; step 3 of the Windows set-up says why git is
   better than a ZIP):
   ```
   git clone --branch v0.2.0 https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting
   cd C_elegans_germline_masking_and_spot_counting
   ```
4. Run these one at a time. The second and third take several minutes and print a lot:
   ```
   uv venv --python 3.11
   uv pip install "torch==2.11.0" "torchvision==0.26.0" --index-url https://download.pytorch.org/whl/cu128
   uv pip install -c constraints/desktop-2026-09.txt --extra-index-url https://download.pytorch.org/whl/cu128 -e ".[gpu,sc]"
   uv pip install -c constraints/desktop-2026-09.txt --extra-index-url https://download.pytorch.org/whl/cu128 spotmax cellacdc
   ```
   The optional readers and tracker line is the one in step 4 of the Windows set-up, unchanged. What
   the constraints file pins, and what it does not, is said there too.
5. Get the nucleus model: `.venv/bin/germquant get-model` (see "Getting the nucleus model").
6. Confirm the GPU is seen: `.venv/bin/germquant check-gpu` should name your card and print a line
   starting with "OK".
7. Test the whole thing on one small `.nd2` with the `run` line of "Running from a terminal" (the Mac
   line). There is no point-and-click file on Linux.

## Setting up a Mac (one time)

Requirements: a Mac with an Apple chip (Apple menu, About This Mac, says "Chip: Apple M..."),
macOS 14 or newer, 16 GB of memory or more, about 8 GB free disk. Everything below is typed in
Terminal (Command and Space, type `Terminal`, Return). Remember that no run on a real Mac has
been recorded yet; if a step does not match what you see, open an issue at
https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting/issues and say what happened.

1. Install Python 3.11: download the macOS installer from python.org and run it, or, if you use
   Homebrew, `brew install python@3.11`. Check with `python3.11 --version`.
2. Install the `uv` helper. If you have Homebrew: `brew install uv`. Otherwise paste this line into
   Terminal, then close Terminal and open it again:
   ```
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```
   Check with `uv --version`.
3. Get this code with git, in your home folder (where Terminal starts):
   ```
   git clone --branch v0.2.0 https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting
   ```
   If a dialog offers to install the "command line developer tools", click Install, wait for it to
   finish and run the line again. The "detached HEAD" message is normal; step 3 of the Windows set-up
   says why git is better than a ZIP of the release.
4. Go into the folder (`cd C_elegans_germline_masking_and_spot_counting`, Return), then run these
   one at a time. The second and third take several minutes and print a lot:
   ```
   uv venv --python 3.11
   uv pip install -c constraints/mac-arm64-2026-09.txt -e ".[gpu,sc]"
   uv pip install -c constraints/mac-arm64-2026-09.txt spotmax cellacdc
   ```
   Do not use the `download.pytorch.org/whl/cu128` line from the Windows instructions: that is
   an NVIDIA build and there is no NVIDIA on a Mac. The plain install above brings the Mac
   version of torch, which drives the graphics chip through Metal. The constraints file pins the
   same versions as on Windows, without the NVIDIA-only CuPy (what it pins, and what it does not, is
   said in step 4 there).

   Optional, as on Windows: the TIFF and OME-TIFF readers and the `laptrack` tracker:
   ```
   uv pip install -c constraints/mac-arm64-2026-09.txt -c constraints/readers-2026-10.txt bioio bioio-base bioio-tifffile bioio-ome-tiff "laptrack==0.17.1" "zarr==3.1.6" "numcodecs==0.16.6" "kerchunk==0.2.10" "donfig==0.8.1.post1" "google-crc32c==1.9.0" "ujson==6.1.0"
   ```
5. Get the nucleus model, in the same window: `.venv/bin/germquant get-model` (see "Getting the
   nucleus model").
6. In the same window (if you closed it, open Terminal and repeat the `cd` from step 4), confirm
   the graphics chip is seen:
   ```
   .venv/bin/germquant check-gpu
   ```
   The output should contain "Apple Silicon GPU via Metal" and a line starting with "OK". If it
   says "No accelerator", see "If something breaks".
7. Make the point-and-click file runnable, once:
   ```
   chmod +x quantify.command
   ```
8. Test the whole thing: double-click `quantify.command` (first time: the once-only macOS check
   described in the short version), drag a small `.nd2` into the Terminal window, press Return.

What to expect on a Mac: the nucleus segmentation is the slow part and should take several times
longer than on the workstation; everything else runs at about the same speed. The RAD-51 spot
counting runs on the processor on every machine. The technical details (device choice, the
`GERMQUANT_DEVICE` setting, what has and has not been tested on a Mac) are in `docs/MAC_METAL.md`.

## Updating to a new release

Releases are tagged on GitHub (`v0.2.0` and later); `CHANGELOG.md` says what changed in each,
including any change in the numbers. Move to a new release only once it is tagged, and finish a
running batch or study first: the results of one study should come from one version. In the
program's folder (`v0.2.1` stands for the new tag):

Windows:
```
git fetch --tags origin
git checkout v0.2.1
uv pip install --no-deps -e .
.venv\Scripts\germquant.exe --version
```
Mac or Linux: the same lines, with `.venv/bin/germquant --version` as the last one.

The third line updates the program's record of its own version, so the tables carry the new
`pipeline_version`; it installs nothing else. If `git diff --stat v0.2.0 v0.2.1 -- constraints` lists
any file, or the release's `CHANGELOG.md` section says the dependencies changed, the packages changed
too: run the `uv pip install` lines of step 4 of your set-up again instead (`v0.2.0` stands for the
release you are on). The last line prints the code's version and the git commit; both should match
the release. It reads the version from the code, so it shows the new version even if the third line
was skipped. The version the tables record comes from the program's record:
`.venv\Scripts\python.exe -c "import importlib.metadata as m; print(m.version('germquant'))"` (Mac or
Linux: `.venv/bin/python`) must print the release's version too. If git refuses because files in the
program's folder were changed, ask whoever maintains the tool before going on. To go back, check out
the old tag the same way.

## Words you might not know

- `.nd2`: the raw image file the Nikon confocal saves. It holds all channels and all z planes.
- Header: the part of an image file that describes it: how many planes, channels and pixels it
  holds. The program reads it before it loads any pixel. A megapixel is a million pixels; one
  plane from the lab's camera (2720 x 2720 pixels) has 7.4.
- Overview scan (stitched scan): a picture of the whole slide at low magnification (10x in this
  lab), stitched from many camera fields into one very large plane. It is not an input (see "What
  you need").
- Stage position: one place on the slide that the microscope visited. Several positions can be
  saved in one `.nd2`; the program reads only the first, so such a file has to be split.
- Terminal, PowerShell, "the window": where you type commands. Scrolling text is normal.
- `cd`: the command that moves the window into a folder, so that the short names in the commands
  (`.venv`, `config`) are found. Type `cd`, a space, then drag the folder in.
- Path: a file's full address, for example `C:\Users\you\images\worm1.nd2` on Windows or
  `/Users/you/images/worm1.nd2` on a Mac. Drag a file into the window to paste its path.
- Finder: the Mac's file browser (the smiling face in the Dock). File Explorer: the Windows one.
- `.csv`: a spreadsheet file; double-click opens it in Excel (or Numbers on a Mac).
- Segmentation: the computer outlining each nucleus in 3D.
- Label image: a 3D image in which every voxel holds the number of the nucleus it belongs to (0 is
  background). This is what Imaris turns into Surfaces.
- RAD-51 focus (plural foci), spot: the dots being counted; they mark DNA double-strand breaks
  during meiosis.
- Germline isolation: deciding which segmented nuclei are part of the gonad and which are gut,
  debris or other tissue.
- Voxel: one 3D pixel. Here 0.2 um in z and about 0.11 um in x and y; the program reads this from
  each file rather than assuming it.
- GPU, graphics chip, Metal, CUDA: the part of the computer that does the nucleus segmentation
  quickly. NVIDIA cards are driven through CUDA (Windows, cluster), Apple chips through Metal.
- Time-lapse, movie, series: the same z-stack recorded again and again, for example every 5 minutes;
  one file holds every recording.
- Timepoint: one of those recordings. germquant numbers them from 0 and names their results folders
  `t000`, `t001` and so on.
- Drift, registration: how far the worm or the microscope stage moved between timepoints, and the
  program measuring it. Here registration writes a table of shifts; it never moves or changes the images.
- Track: one nucleus followed from timepoint to timepoint. Its number is `time_track_id`. Linking is the
  program joining each nucleus to the same nucleus at the next timepoint.
- Profile, recipe: a short settings file that says which steps run and with which values. Profiles are in
  `config/profiles/`; the settings files inside a system pack are called recipes.

## All the commands

Every command is typed after the program, in the program's folder: `.venv\Scripts\germquant.exe NAME` on
Windows, `.venv/bin/germquant NAME` on a Mac. Add `--help` after any command to see all its options;
`--version` on its own prints the version of the code, its git commit and the Python it runs on. The last
column names the section of this page, or the page in `docs/`, that explains the command.

### Everyday use

| Command | What it is for | Explained in |
|---|---|---|
| `info` | Print an image's channels, voxel size and timepoints without loading the pixels | "Checking what is in an image" |
| `run` | Process one image; with `--t`, the chosen timepoints of a movie | "Running from a terminal", "Time-lapse movies" |
| `batch` | Process every image under a folder (a movie: its first timepoint only) | "A whole folder at once" |
| `collect` | Stack the per-image tables of a results folder into `batch_<table>.csv` files | "Stacking the results of a batch" |
| `check-gpu` | Confirm the NVIDIA card or the Mac's graphics chip is visible | "Checking the graphics chip is being used" |
| `get-model` | Download and check the nucleus model (1.2 GB), or check one you registered | "Getting the nucleus model" |

### Staging by hand

| Command | What it is for | Explained in |
|---|---|---|
| `trace` | Draw the pachytene line on each finished image in a pop-up window | "Staging pachytene by hand" |
| `restage` | Recompute the pachytene zones from the saved lines, without reprocessing | "Staging pachytene by hand" |

### Movies

| Command | What it is for | Explained in |
|---|---|---|
| `register` | Measure a finished movie's drift as a table of shifts; changes no image | "Time-lapse movies" |
| `track-link` | Follow each nucleus across timepoints; writes the track points and tracks tables | "Time-lapse movies" |
| `track-strips` | One picture per track, one tile per timepoint, to check identities by eye | "Time-lapse movies" |
| `track-validate` | Score the tracks against nuclei followed by hand; prints PASS or FAIL | "Time-lapse movies", `docs/TIMELAPSE.md` |
| `track-export` | Write a movie's nucleus labels as a Cell-ACDC folder, to track there | `docs/TIMELAPSE.md` |
| `track-import` | Bring tracks made in TrackMate, Imaris or Cell-ACDC into the same tables | `docs/TIMELAPSE.md` |

### Packs

| Command | What it is for | Explained in |
|---|---|---|
| `pack list` | List the system packs this program finds, with their recipes | "System packs", `docs/PACKS.md` |
| `pack show` | Print a pack's card: its recipes and their status, models, citation | "System packs", `docs/PACKS.md` |
| `pack check` | Say whether a recipe can run on this computer, with every fix when not | "System packs", `docs/PACKS.md` |
| `pack fetch-models` | Put the models a recipe needs in place, checking every file | "System packs", `docs/PACKS.md` |
| `pack fetch-example` | Download a pack's public example image, checked, as one OME-TIFF | "System packs", `docs/PACKS.md` |
| `pack install` | Install a pack folder or zip that someone gave you | `docs/PACKS.md` |
| `pack derive` | Turn a model trained in a project into a pack of your own | `docs/PACKS.md`, "Derived packs" |
| `pack verify` | For pack makers: check a pack's manifest and checksum file | `docs/PACKS.md` |
| `pack build-sums` | For pack makers: rewrite a pack folder's checksum file | `docs/PACKS.md` |
| `pack lint` | For pack makers: check a pack against the pack rules | `docs/PACKS.md` |
| `pack golden` | For pack makers: run a recipe's reference test on the pack's synthetic example | `docs/PACKS.md` |
| `assemble` | Stack one TIFF per channel into the one OME-TIFF germquant reads | `docs/PACKS.md`, "Images with one file per channel" |

### Project folders

| Command | What it is for | Explained in |
|---|---|---|
| `project new` | Make a project folder for one study from a pack, with its images | "Projects", `docs/PROJECTS.md` |
| `project add` | Add more image files, folders or patterns to a project | "Projects", `docs/PROJECTS.md` |
| `project edit` | Change a project's recipe settings, channel roles, stages or run settings | "Projects", `docs/PROJECTS.md` |
| `project run` | Run the project's images that are not done yet (a movie: every timepoint) | "Projects", `docs/PROJECTS.md` |
| `project status` | Show each image as done, stale (with the reason), failed or missing | "Projects", `docs/PROJECTS.md` |
| `project collect` | Stack the project's tables into `results/batch_<table>.csv` | "Projects", `docs/PROJECTS.md` |
| `project export-commands` | Print, or write to a file, the commands that run the project, for a cluster | "Projects", `docs/PROJECTS.md` |
| `project use-model` | Name a model trained in the project in the project's recipe | `docs/PROJECTS.md`, `docs/TRAINING.md` |
| `project rounds` | List the project's training rounds, or start a new one | `docs/PROJECTS.md`, `docs/TRAINING.md` |
| `project unlock` | Remove a stuck project lock, given the host and process id holding it | `docs/PROJECTS.md` |

### Training and tuning

| Command | What it is for | Explained in |
|---|---|---|
| `export-training` | Write image and label slices from finished runs, for correcting by hand | `docs/TRAINING.md` |
| `import-labels` | Add labels drawn in another program (Cellpose GUI, Cell-ACDC, ilastik) as training pairs | `docs/TRAINING.md` |
| `train-nuclei` | Train a Cellpose nucleus model on corrected pairs; writes a card with hold-out scores | `docs/TRAINING.md` |
| `train-curve` | Train on growing subsets of the pairs to see how much data helps (slow) | `docs/TRAINING.md` |
| `register-model` | Add a trained model to the registry so a profile can name it (not `register`) | "Getting the nucleus model", `docs/TRAINING.md` |
| `tune-spots` | Choose a project's spot settings from spots you clicked, then apply them | "Projects", `docs/TUNING.md` |
| `prep-training` | Older route: export DAPI slices from `.nd2` files to annotate from scratch | `docs/ANNOTATION.md` |
| `finetune` | Older route: fine-tune Cellpose through its own command line; writes no model card | `docs/ANNOTATION.md` |

The older route (`prep-training`, `finetune`) is kept as it was; the current one is `export-training`, then
`train-nuclei` and `register-model`.

### Benchmark and developer tools

| Command | What it is for | Explained in |
|---|---|---|
| `validate` | Compare a pipeline table or label image with hand-scored truth | `docs/ANNOTATION.md`, section 5 |
| `imaris-truth` | Read Imaris Spots, Surfaces and nucleus masks from an `.ims` into truth files | `docs/IMARIS_TRUTH.md` |
| `train-spots` | Experimental, benchmark only: train the net3d RAD-51 spot detector | `docs/BENCHMARK.md`, "net3d" |
| `train-nuclei3d` | Experimental, benchmark only: train the nuclei3d 3D nucleus model | `docs/BENCHMARK.md`, "nuclei3d" |

## For developers

Pipeline: read `.nd2`, segment nuclei (Cellpose, fine-tuned germline model), isolate the germline,
fit the gonad axis, count spots (SpotMAX), optionally segment P granules and compute SYP / PGL-1
colocalization, and the optional stages (lamin envelope, mask audit, hand-trace staging, SC tracer,
partition coefficient, lit fraction, extra spot instances); write tidy CSV and Parquet tables with
provenance and render a QC montage. The stage list and switches are in `src/germquant/stages.py`;
the code is a Python package under `src/germquant/` (`cli.py`, `pipeline.py`, `device.py`,
`models_registry.py`, and one sub-package or module per stage: `io`, `segment`, `germline`, `envelope`,
`axis`, `staging`, `spots`, `sc`, `granule`, `coloc`, `partition`, `measure`, `qc`, `render`,
`validate`, plus `timelapse` for the movie loop, drift registration and tracking); `schema.py` declares
every output column (append-only). The roadmap that produced this layout is
`docs/ROADMAP_modular_pipeline.md`.

Driving it from code: `germquant.api` is the stable surface for GUIs, notebooks and other packages
(`api.run(image, config=..., profile=..., out=..., overrides=...)` is the function `germquant run`
itself calls, so both write the same files; the module docstring states the stability promise).
Readers: `io/read.py` dispatches on the file name, `.nd2` to the reader the pipeline always used and
every other format to `io/bioio_reader.py` (bioio, the `readers` extra); both return the same `Stack`.

Documents: `docs/ARCHITECTURE.md` (design), `docs/RUNBOOK.md` (full-resolution GPU run and spot
calibration), `docs/SPOTMAX_VALIDATION.md` (how the spot counts were validated against Imaris and
what is still unvalidated), `docs/BENCHMARK_PROTOCOL.md` (the pre-registered RAD-51 benchmark: the
train/val/test split of the 12 N2 gonads in `tests/golden/rad51_split.json`, what the Imaris truth is
and is not, the metrics, the win conditions, the competitors and the stop rule),
`docs/COLOCALIZATION.md` (the coloc stage), `docs/PARTITION_QC.md` (the
partition measurability columns and flag), `docs/SC_TRACING.md` (the SC
tracer), `docs/MAC_METAL.md` (Apple Silicon), `docs/ANNOTATION.md` (the older route of annotating nuclei and
fine-tuning the Cellpose model with `prep-training` and `finetune`; `docs/TRAINING.md` is the current one),
`docs/BACKENDS.md` (pluggable nucleus segmentation and spot detection
backends: the contracts, `segmentation.nuclei.backend` and `spots.backend`, the experimental `log`
baseline), `docs/GENERIC_PROFILE.md` (the generic profile for samples that are not a worm germline),
`docs/QC.md` (the per-channel acquisition record read from the .nd2 description, exposure, laser power,
emission filter and camera mode, and the `acquisition.expected` check that flags a session imaged with
the wrong settings), `docs/HPC.md` (SLURM clusters and the Apptainer container),
`docs/RELEASE_CHECK.md` (the checks a release passes before it is tagged), `docs/PAPER_REPRODUCE.md`
(which commit and settings made each reported number), `docs/BENCHMARK.md` (the benchmark harness:
`germquant.benchmark`, `scripts/benchmark_spots.py` and `scripts/benchmark_nuclei3d.py`, scoring the spot
detector and the 3D nucleus segmentation against the Imaris expert truth gonad by gonad),
`docs/TIMELAPSE.md` (time series: reading one timepoint of an .nd2 or OME-TIFF series with `t=<index>`,
what the header reports about the time axis, how a timepoint run is named and recorded, the series loop
`run --t` with its series record and tables, drift registration with `register` (rigid and piecewise),
tracking with `track-export`, `track-link`, `track-import` and `track-strips`, validating the linking against
hand-followed nuclei with `track-validate`, the `live_syp2` profile, the `segmentation.nuclei.channel` key,
and the training loop for a nucleus model without DAPI: `export-training`, `train-nuclei`,
`register-model`), `docs/TRAINING.md` (the training loop on any system:
`export-training` by run geometry, `import-labels`, `train-nuclei` with its model card, `train-curve`),
`docs/PACKS.md` (system packs), `docs/PROJECTS.md` (projects, the sample sheet and Snakemake), `docs/PLANAR.md`
(single-plane images and projected runs), `docs/LABELS.md` (labels from files), `docs/TUNING.md` (spot tuning
from truth points), `docs/POST_STAGES.md` (post-stages: a measurement step that another package adds after each
image),
`analysis/coloc/README.md` (the SYP-3 / PGL-1 analysis layer).

Configuration: `config/config.yaml` holds every tunable value with a comment saying why it is set
the way it is; the `spots` block holds the default detection parameters (the cross-validated ones of
`docs/SPOTMAX_VALIDATION.md` are `--profile spotmax_8666f07`). Channel maps are in
`config/channel_maps/`, profiles in `config/profiles/`. Lengths and volumes are always in microns;
the voxel size is read from each file and threaded through every 3D operation. The config text is
hashed into every output, so the shipped config files are not edited casually: new switches are
read with code defaults and profiles overlay them. The trained model is a GitHub release asset
registered in `src/germquant/models_registry.py` (tag, checksum, size); a new model version is a new
release and a new entry there.

Validation and cross-validation tools are in `scripts/` (`cv_*.py`, `validate_*.py`,
`calibrate_spots.py`, `regression_diff.py`, `make_goldens.py`) with the Imaris readers in
`germquant.validate`. Unit tests: `pytest` from the repository root; they run on CPU and need no GPU
or data, and `tests/test_golden.py` guards the numbers against the frozen references
(`tests/README.md` explains the markers, the opt-in real-data comparison and how the same suite runs
on GitHub Actions, `.github/workflows/ci.yml`). Pinned environments:
`constraints/desktop-2026-09.txt` (workstation), `constraints/mac-arm64-2026-09.txt` (Apple
Silicon), `constraints/ci-cpu-2026-10.txt` (continuous integration, CPU),
`constraints/ci-mac-arm64-2026-10.txt` (continuous integration, Apple Silicon) and
`constraints/readers-2026-10.txt` (the TIFF and OME-TIFF readers). Of these, only the two
continuous-integration files pin laptrack, the `timelapse` extra that `track-link` needs for its
`laptrack` and `laptrack_flow` backends.

Other CLI commands: every command, the benchmark and developer ones included, is listed in "All the
commands" above. `run` and `batch` also take `--post-stages FILE`, the measurement steps another installed
package adds after each image (none ships with germquant, and a movie refuses them; `docs/POST_STAGES.md`).
`python -m germquant.packs ...`, `python -m germquant.project ...` and `python -m germquant.post_stages list |
write` do pack, project and post-stage work without loading torch (`docs/PACKS.md`, `docs/PROJECTS.md`, "The
light entry", `docs/POST_STAGES.md`). Run the program with `--help` for the options.

## Citing

If germquant contributes to a publication, please cite it. The citation metadata lives in
`CITATION.cff` at the repository root (GitHub shows it under "Cite this repository" and can export
BibTeX or APA from it). In prose:

> Eastman, R. (2026). germquant: nucleus segmentation and RAD-51 spot counting in C. elegans
> germlines (version 0.2.0) [Computer software]. Colorado State University.
> https://github.com/ryan-eastman/C_elegans_germline_masking_and_spot_counting

There is no archived release DOI yet; when a tagged release is deposited, the DOI goes into the
`doi` field of `CITATION.cff` and here. Please also cite the tools that do the heavy lifting inside
the pipeline, in the form each project asks for in its own documentation: Cellpose and Cellpose-SAM
(nucleus segmentation), SpotMAX and Cell-ACDC (spot detection) and scikit-image. `CITATION.cff` lists the
Cellpose-SAM and SpotMAX papers under `references`.

Each release and what changed in it is in `CHANGELOG.md`. To find which commit and settings made a number
reported in a paper, see `docs/PAPER_REPRODUCE.md`.

## License

germquant is released under the MIT License (see `LICENSE`; copyright 2026 Ryan Eastman). That
covers everything in this repository: the package, the scripts, the configs and the documentation.

The tools it depends on are installed from PyPI, not bundled here, and keep their own licences:

- Cellpose: BSD-3-Clause. The nucleus model distributed as a GitHub release asset
  (`germquant get-model`) is a fine-tune of the Cellpose-SAM weights, and Cellpose's own training
  data is distributed under a non-commercial (CC BY-NC) licence; a model card for the fine-tuned
  model should say so, and commercial use of the model needs that question settled first.
- SpotMAX: its package metadata declares BSD-3-Clause, but the LICENSE file shipped inside the
  package is GPL-3.0. Until its authors clarify, treat SpotMAX as GPL-3.0. This matters only when
  SpotMAX is bundled into an image that is redistributed (the `Dockerfile` and `apptainer.def`
  install it), not for a pip install next to germquant.
- Cell-ACDC: BSD-3-Clause.
- numpy, scipy, scikit-image, pandas, tifffile and the rest of the scientific stack: BSD-style
  licences.
