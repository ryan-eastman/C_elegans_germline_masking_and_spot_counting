# UNTESTED: this Dockerfile has never been built. It is the Docker form of apptainer.def, which was built and run
# (docs/HPC.md, "What was run"), and it follows the same steps. When you change one of the two files, change the
# other the same way. The supported route for clusters is apptainer.def (docs/HPC.md).
#
# Build (no build context: the pipeline is fetched from the public repository at one commit; run in a clone checked
# out at a release tag):
#   docker build --build-arg GERMQUANT_COMMIT="$(git rev-parse HEAD)" \
#                --build-arg GERMQUANT_REPO=<https address of the public repository> \
#                --build-arg GERMQUANT_RECIPE_COMMIT="$(git rev-parse HEAD)" \
#                -t germquant:<short-commit> - < Dockerfile
# GERMQUANT_COMMIT is the pipeline commit to install: for a comparison, the commit of the reference run.
# GERMQUANT_RECIPE_COMMIT is the commit of this file; it may differ and goes into its own label.
# Run on a workstation GPU (NVIDIA Container Toolkit installed):
#   docker run --rm --gpus all --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -v "<models-dir>:/opt/germquant/models:ro" -v "<data-dir>:<data-dir>" germquant:<short-commit> check-gpu
# The model is never inside the image; bind the folder that holds models/germline_nuclei_combined.

# Ubuntu 24.04, pinned by digest so every build starts from the same files.
# Digest of the multi-platform index of tag 24.04, read 2026-12-03 from
# https://hub.docker.com/v2/repositories/library/ubuntu/tags/24.04 (move it on purpose, never by accident).
# 24.04: the base of the Apptainer image that was built and run. Not 26.04: montage text rendering failed on
# Ubuntu 26.04 runners in the napari-germquant CI (cause not found).
# glibc 2.39 is new enough for the manylinux_2_28 torch wheel; Apptainer's GPU page runs an Ubuntu 24.04
# container on a RHEL 8 host (https://apptainer.org/docs/user/1.5/gpu.html).
# No nvidia/cuda base: the torch wheel brings its own CUDA 12.8.1 libraries from pip (wheel metadata,
# https://download.pytorch.org/whl/cu128/torch-2.11.0%2Bcu128-cp311-cp311-manylinux_2_28_x86_64.whl.metadata)
# and the driver always comes from the host, so a CUDA base would add a second, unused CUDA copy.
FROM ubuntu@sha256:168a88cc61bdd95c8f871e3903d4e0a525e340c2b28a70dadd6d1503ecc7c391

# Build-time only (ARG, not ENV): apt must not stop for questions.
ARG DEBIAN_FRONTEND=noninteractive

# NVIDIA_*: the NVIDIA Container Toolkit mounts the driver's compute and utility (nvidia-smi) parts; the nvidia/cuda
#   images set the same two values (https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/docker-specialized.html).
#   Apptainer ignores them; there, --nv does this job.
# LANG, LC_ALL: one locale on every host; image values win over host values in Apptainer
#   (https://apptainer.org/docs/user/1.5/environment_and_metadata.html).
# PYTHONUNBUFFERED: log lines reach the job's output file at once.
# QT_QPA_PLATFORM=offscreen: no display on cluster nodes; the validated environment has no Qt binding, so this is defensive.
# GERMQUANT_CONFIG_ROOT: the non-editable install finds config/, profiles and packs here (src/germquant/config.py).
# GERMQUANT_MODELS: the model folder inside the container; bind the host model folder onto it.
# PATH: the image's virtual environment comes first.
ENV NVIDIA_VISIBLE_DEVICES=all \
    NVIDIA_DRIVER_CAPABILITIES=compute,utility \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    PYTHONUNBUFFERED=1 \
    QT_QPA_PLATFORM=offscreen \
    GERMQUANT_CONFIG_ROOT=/opt/germquant \
    GERMQUANT_MODELS=/opt/germquant/models \
    PATH=/opt/venv/bin:$PATH

# Only what the build and the run need, in one layer with the package lists removed:
#   ca-certificates and curl fetch uv; git fetches the pipeline at one commit;
#   libgl1 and the GLib runtime are kept from the previous recipe for OpenCV
#   (UNVERIFIED: whether opencv-python-headless still needs them; test by removing them once).
#   On Ubuntu 24.04 the GLib package is libglib2.0-0t64; a search of noble finds no package named libglib2.0-0
#   (https://packages.ubuntu.com/search?keywords=libglib2.0-0&searchon=names&suite=noble&section=all).
#   The Ubuntu packages are not pinned by version; a byte-identical rebuild would need Ubuntu's snapshot archive.
# A non-root user for docker run (Apptainer always runs as the calling user and ignores it); UID 10001 so it does not
#   collide with a user the base image may ship.
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl git libgl1 libglib2.0-0t64 \
 && rm -rf /var/lib/apt/lists/* \
 && useradd --uid 10001 --create-home --home-dir /home/germquant --shell /bin/sh germquant

# uv, pinned by version and by the sha256 that GitHub lists for the release asset (read 2026-12-03,
# https://github.com/astral-sh/uv/releases/tag/0.13.9). 0.13.9 (2026-11-17) is the newest release more than two weeks old.
ARG UV_VERSION=0.13.9
ARG UV_SHA256=a7fbaff2b9a271d85c1bdb540941090fd1ce011797b4abeb48e4dcd39c2471d5
# Python 3.11.15, the version of the validated workstation environment, as uv's managed build. The full key pins the
#   baseline x86-64 build: uv also lists x86_64_v2, v3 and v4 builds, and a build tuned for a newer CPU could crash on
#   older cluster nodes. uv 0.13.9 maps this key to python-build-standalone 20260807 and checks the download against
#   the sha256 in its own list (crates/uv-python-managed/download-metadata.json at tag 0.13.9). The test -d below
#   stops the build unless exactly the baseline build was installed.
ARG PYTHON_KEY=cpython-3.11.15-linux-x86_64-gnu
# uv settings for the build only (https://docs.astral.sh/uv/reference/environment/):
#   UV_COMPILE_BYTECODE: a read-only image cannot cache .pyc files at run time, so compile once here
#     (https://docs.astral.sh/uv/guides/integration/docker/);
#   UV_NO_CACHE: no download cache left in the layers; UV_NO_CONFIG: no uv.toml from anywhere changes the build;
#   UV_PYTHON_DOWNLOADS=manual: only "uv python install" may download a Python (https://docs.astral.sh/uv/concepts/python-versions/);
#   UV_MANAGED_PYTHON: never pick up a system Python; UV_PYTHON_BIN_DIR: keep uv's python3.11 shortcut out of /root.
ARG UV_PYTHON_INSTALL_DIR=/opt/uv-python
ARG UV_PYTHON_BIN_DIR=/opt/uv-python/bin
ARG UV_COMPILE_BYTECODE=1
ARG UV_NO_CACHE=1
ARG UV_NO_CONFIG=1
ARG UV_PYTHON_DOWNLOADS=manual
ARG UV_MANAGED_PYTHON=1
RUN curl --proto '=https' --tlsv1.2 -fsSL -o /tmp/uv.tar.gz \
        "https://github.com/astral-sh/uv/releases/download/${UV_VERSION}/uv-x86_64-unknown-linux-gnu.tar.gz" \
 && echo "${UV_SHA256}  /tmp/uv.tar.gz" | sha256sum -c - \
 && tar -xzf /tmp/uv.tar.gz -C /tmp \
 && install -m 0755 /tmp/uv-x86_64-unknown-linux-gnu/uv /usr/local/bin/uv \
 && rm -rf /tmp/uv.tar.gz /tmp/uv-x86_64-unknown-linux-gnu \
 && uv python install "${PYTHON_KEY}" \
 && { test -d "${UV_PYTHON_INSTALL_DIR}/${PYTHON_KEY}" \
      || { ls -l "${UV_PYTHON_INSTALL_DIR}"; echo "uv did not install the baseline build ${PYTHON_KEY}" >&2; exit 1; }; } \
 && uv venv --python "${PYTHON_KEY}" /opt/venv \
 && /opt/venv/bin/python -c "import sys; assert sys.version_info[:3] == (3, 11, 15), sys.version; print('python', sys.version)"

# PyTorch 2.11.0 for CUDA 12.8, the workstation's pins (constraints/desktop-2026-09.txt). Own layer: it is about 4 GB of
# downloads and does not change when the pipeline commit changes.
# - Built for compute capability 7.5, 8.0, 8.6, 9.0, 10.0 and 12.0, machine code only, no PTX
#   (https://raw.githubusercontent.com/pytorch/pytorch/v2.11.0/.ci/manywheel/build_cuda.sh). A100 (8.0) and RTX 5090 or
#   RTX PRO 6000 (12.0) run native code; L40 (8.9) runs the 8.6 code, as code for 8.x runs on any later 8.x
#   (https://docs.nvidia.com/cuda/cuda-compiler-driver-nvcc/index.html, section 5.1).
# - Its CUDA 12.8.1 libraries need a host driver 570.124.06 or newer
#   (https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html, Table 4). Run nvidia-smi on the GPU host first.
# - Only the PyTorch index is used in this step, the documented source of these builds. Its listed sha256 (2026-12-03):
#   torch c9a7ca4c74fae10a58e6175b4b2cea953f9322bb6562bbf339ad6a05f52190ad,
#   torchvision 8f2629d056570c929b0a1d5473d9cb0320b90bda1764bda353553a72cc6b2069.
# - The check prints the compiled GPU targets and stops the build if 8.0, 8.6, 9.0 or 12.0 is missing
#   (UNVERIFIED: torch._C._cuda_getArchFlags is a private call; if it is absent the targets are only printed as unknown).
RUN uv pip install --python /opt/venv/bin/python --index-url https://download.pytorch.org/whl/cu128 \
        "torch==2.11.0+cu128" "torchvision==0.26.0+cu128" \
 && /opt/venv/bin/python -c "import importlib.metadata as m, torch; f = getattr(torch._C, '_cuda_getArchFlags', None); a = set(f().split()) if f else set(); print('torch', torch.__version__, 'cuda', torch.version.cuda, 'targets', sorted(a) or 'unknown'); assert m.version('torch') == '2.11.0+cu128'; assert m.version('torchvision') == '0.26.0+cu128', m.version('torchvision'); assert torch.version.cuda == '12.8'; assert not a or {'sm_80', 'sm_86', 'sm_90', 'sm_120'} <= a, a"

# The pipeline, from the repository at exactly one commit. No COPY from a local folder, so no uncommitted edits and no
# __pycache__ or egg-info folders reach the image. The whole source tree stays (about 25 MB) for config/, packs/ and
# constraints/; .git is removed. A fetch by full commit hash works on GitHub (UNVERIFIED for other hosts).
# BUILD_COMMIT holds the hash as a file, readable whatever happens to labels and variables in a conversion.
# /opt/germquant/models is the empty mount point for the model folder.
ARG GERMQUANT_REPO
ARG GERMQUANT_COMMIT
RUN set -eu \
 && case "${GERMQUANT_COMMIT:-}" in *[!0-9a-f]*|"") echo "set --build-arg GERMQUANT_COMMIT=<40-character commit hash>" >&2; exit 1 ;; esac \
 && if [ "${#GERMQUANT_COMMIT}" -ne 40 ]; then echo "GERMQUANT_COMMIT must have 40 characters" >&2; exit 1; fi \
 && if [ -z "${GERMQUANT_REPO:-}" ]; then echo "set --build-arg GERMQUANT_REPO=<repository-url>" >&2; exit 1; fi \
 && git init -q /opt/germquant \
 && git -C /opt/germquant fetch -q --depth 1 "${GERMQUANT_REPO}" "${GERMQUANT_COMMIT}" \
 && git -C /opt/germquant checkout -q --detach FETCH_HEAD \
 && test "$(git -C /opt/germquant rev-parse HEAD)" = "${GERMQUANT_COMMIT}" \
 && rm -rf /opt/germquant/.git \
 && printf '%s\n' "${GERMQUANT_COMMIT}" > /opt/germquant/BUILD_COMMIT \
 && mkdir -p /opt/germquant/models

# germquant and everything it runs, in one resolution, in the image's own venv:
# - extras gpu (Cellpose), spots (SpotMAX, Cell-ACDC), sc (skan) and timelapse (laptrack). Not the workflow extra:
#   Snakemake runs on the host, never in the image, and is not part of the validated environment.
# - numba named explicitly, as CI does: SpotMAX imports it at load time without declaring it (.github/workflows/ci.yml).
# - cupy-cuda12x because the validated environment has it (the pipeline does not use it, src/germquant/device.py).
# - the TIFF and OME-TIFF readers, as in the previous recipe.
# - pins, all from the same pipeline commit or from this recipe:
#   1. constraints/desktop-2026-09.txt, with its torch line written without the local label (torch==2.11.0) into a
#      Linux copy. "torch==2.11.0+cu128" can only be met by the wheel already installed from the PyTorch index; the
#      plain pin matches that build too (a pin without a local label matches any local label, PEP 440), exactly as
#      CI does with its torch==2.11.0 against the 2.11.0+cpu build (constraints/ci-cpu-2026-10.txt). The check
#      after the install stops the build if torch or torchvision was swapped.
#   2. constraints/readers-2026-10.txt.
#   3. image-pins.txt: packages the workstation environment lacks or that only the CI file pins.
#      laptrack 0.17.1: constraints/ci-cpu-2026-10.txt and the workstation venv.
#      zarr 3.1.6, numcodecs 0.16.6, kerchunk 0.2.10, donfig 0.8.1.post1, google-crc32c 1.9.0, ujson 6.1.0: pulled in
#      by tifffile[zarr] through the readers; the newest releases for Python 3.11 that were at least about a month old
#      on 2026-12-03 (PyPI metadata; zarr 3.2 and later need Python 3.12). UNVERIFIED until the first build resolves them.
#   4. image-workstation-pins.txt: every other package of the validated workstation environment at its version there
#      (read 2026-12-03 from the venv's package metadata, Python 3.11.15, 121 packages; 38 are pinned by the files above).
#      Left out: germquant itself, pip, the CUDA wheels (nvidia-*, cuda-toolkit, cuda-pathfinder: the Linux torch wheel
#      brings its own CUDA 12.8.1 set by design), colorama (Windows only) and the test tools (pytest, iniconfig, pluggy,
#      pygments). Every pin has a Linux CPython 3.11 x86-64 wheel or a pure Python wheel on PyPI (checked 2026-12-03),
#      and none conflicts with torch's Linux requirements (setuptools<82, sympy>=1.13.3, networkx>=2.5.1).
#      When the validated environment changes, regenerate this list from it, here and in apptainer.def.
#   The image-only pins live in the recipe, not under constraints/, because a change there reruns the full golden
#   check (G4).
# - the checks import what a run imports, torch first as the CLI does (src/germquant/cli.py), then list the built-in
#   packs (gate G13). The same checks passed in the one Apptainer build; under Docker they have never run.
#   HOME points at a throwaway folder so first-import files of Cell-ACDC or SpotMAX do not land in the image.
# - IMAGE_FREEZE.txt records every installed version; IMAGE_PIP_CHECK.txt records dependency conflicts. The check is
#   recorded, not fatal: the validated environment was never checked this way, so a conflict is a finding to read.
RUN set -eu \
 && cd /opt/germquant \
 && sed -e 's/^torch==2\.11\.0+cu128$/torch==2.11.0/' constraints/desktop-2026-09.txt > /opt/germquant/image-desktop-linux.txt \
 && { grep -qx 'torch==2.11.0' /opt/germquant/image-desktop-linux.txt \
      || { echo "constraints/desktop-2026-09.txt has no line torch==2.11.0+cu128: update the recipe" >&2; exit 1; }; } \
 && printf '%s\n' "laptrack==0.17.1" "zarr==3.1.6" "numcodecs==0.16.6" "kerchunk==0.2.10" \
        "donfig==0.8.1.post1" "google-crc32c==1.9.0" "ujson==6.1.0" > /opt/germquant/image-pins.txt \
 && printf '%s\n' "# validated workstation environment, other packages (Python 3.11.15, read 2026-12-03)" \
        "annotated-types==0.7.0" "boto3==1.43.31" "botocore==1.43.31" "certifi==2026.5.20" \
        "charset-normalizer==3.4.7" "click==8.4.1" "cloudpickle==3.1.2" "contourpy==1.3.3" \
        "cycler==0.12.1" "et-xmlfile==2.0.0" "fastremap==1.20.0" "filelock==3.29.0" \
        "fill-voids==2.1.2" "flexcache==0.3" "flexparser==0.4" "fonttools==4.63.0" \
        "h5py==3.16.0" "idna==3.18" "imageio==2.37.3" "importlib-metadata==9.0.0" \
        "jinja2==3.1.6" "jmespath==1.1.0" "joblib==1.5.3" "kiwisolver==1.5.0" \
        "lazy-loader==0.5" "llvmlite==0.47.0" "locket==1.0.0" "markupsafe==3.0.3" \
        "microscpsf-py==0.2" "mpmath==1.3.0" "msgpack==1.2.3" "narwhals==2.22.1" \
        "natsort==8.4.0" "networkx==3.6.1" "openpyxl==3.1.5" "packaging==26.2" \
        "partd==1.4.2" "pillow==12.2.0" "platformdirs==4.12.4" "pooch==1.9.0" \
        "psutil==7.2.2" "pydantic-extra-types==2.11.1" "pyparsing==3.3.2" "python-dateutil==2.9.0.post0" \
        "requests==2.34.2" "resource-backed-dask-array==0.1.0" "roifile==2026.2.10" "s3transfer==0.19.0" \
        "segment-anything==1.0" "setuptools==79.0.1" "setuptools-scm==10.0.5" "six==1.17.0" \
        "sortedcontainers==2.4.0" "sympy==1.14.0" "tblib==3.2.2" "threadpoolctl==3.6.0" \
        "toolz==1.1.0" "tornado==6.5.10" "tqdm==4.68.2" "typing-extensions==4.15.0" \
        "typing-inspection==0.4.2" "tzdata==2026.2" "urllib3==2.7.0" "vcs-versioning==1.1.1" \
        "zict==3.0.0" "zipp==4.1.0" > /opt/germquant/image-workstation-pins.txt \
 && uv pip install --python /opt/venv/bin/python \
        -c image-desktop-linux.txt -c constraints/readers-2026-10.txt -c image-pins.txt -c image-workstation-pins.txt \
        ".[gpu,spots,sc,timelapse]" numba cupy-cuda12x bioio bioio-base bioio-tifffile bioio-ome-tiff \
 && rm -rf /opt/germquant/build /opt/germquant/src/*.egg-info \
 && mkdir -p /tmp/buildhome \
 && HOME=/tmp/buildhome /opt/venv/bin/python -c "import importlib.metadata as m, torch, germquant.cli, germquant.pipeline; from cellpose import models; import spotmax.pipe, spotmax.filters; from cellacdc.trackers.CellACDC import CellACDC_tracker; from laptrack import LapTrack; import skan, bioio, bioio_tifffile, bioio_ome_tiff; assert m.version('torch') == '2.11.0+cu128', m.version('torch'); assert m.version('torchvision') == '0.26.0+cu128', m.version('torchvision'); print('imports ok')" \
 && HOME=/tmp/buildhome /opt/venv/bin/python -m germquant.packs list \
 && HOME=/tmp/buildhome /opt/venv/bin/python -c "import germquant.packs as P, sys; sys.exit(0 if P.list_packs() else 1)" \
 && rm -rf /tmp/buildhome \
 && uv pip freeze --python /opt/venv/bin/python > /opt/germquant/IMAGE_FREEZE.txt \
 && { uv pip check --python /opt/venv/bin/python > /opt/germquant/IMAGE_PIP_CHECK.txt 2>&1 || true; } \
 && cat /opt/germquant/IMAGE_PIP_CHECK.txt

# The build commit three ways: label (docker inspect), variable (inside the container), file (/opt/germquant/BUILD_COMMIT).
# The recipe commit is the commit of this Dockerfile, which may differ from the pipeline commit.
# UNVERIFIED: whether these labels survive a conversion to SIF; the variable and the file do (Docker ENV is kept,
# https://apptainer.org/docs/user/1.5/environment_and_metadata.html).
ARG GERMQUANT_RECIPE_COMMIT=unrecorded
LABEL org.opencontainers.image.title="germquant" \
      org.opencontainers.image.revision="${GERMQUANT_COMMIT}" \
      org.opencontainers.image.source="${GERMQUANT_REPO}" \
      germquant.recipe.commit="${GERMQUANT_RECIPE_COMMIT}" \
      germquant.python="3.11.15" \
      germquant.torch="2.11.0+cu128" \
      germquant.uv="${UV_VERSION}"
ENV GERMQUANT_BUILD_COMMIT=${GERMQUANT_COMMIT}

# Smoke step (gate G13; never run with this file): the test pack runs on its OME-TIFF example through the readers,
# mounted through $GERMQUANT_PACKS (run from a checkout of the repository; no GPU needed):
#   docker run --rm -v "$PWD/tests/fixtures/packs:/packs:ro" -e GERMQUANT_PACKS=/packs germquant:<short-commit> \
#       run /packs/test_pack/example/test_pack_synthetic.ome.tif --pack test_pack --out /tmp/smoke
#   docker run --rm germquant:<short-commit> pack list

# Run as the non-root user; its home is the working folder, which holds no config/ folder that could shadow the image's.
USER germquant
WORKDIR /home/germquant
ENTRYPOINT ["germquant"]
CMD ["--help"]
