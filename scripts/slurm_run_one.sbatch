#!/bin/bash
#SBATCH --job-name=germquant-one
#SBATCH --account=<ACCOUNT>
#SBATCH --partition=<GPU_PARTITION>
#SBATCH --qos=<QOS>
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#
# One germquant run of one image on one GPU, inside the Apptainer image built from apptainer.def (docs/HPC.md).
#
# Run once, on one cluster, one stack: this is the job file of that run (a MIG slice of an NVIDIA H200 NVL), with the
# site values made placeholders, the paths made arguments, and a stop when check-gpu fails. In this form it has not
# been run. The CPU, memory and time lines are what that job requested, not measured needs.
#
# Before the first use, fill in the #SBATCH lines above:
#   <ACCOUNT>        your allocation.
#   <GPU_PARTITION>  a partition with NVIDIA GPUs of compute capability 8.0 or newer.
#   <QOS>            some sites need a GPU-specific QoS (one cluster refused "normal" on its GPU partitions and
#                    needed "gpu-normal", 2026-12). If your site has none, switch the line off: "##SBATCH --qos=...".
#   --gres=gpu:1     some sites ask for --gpus=1 or a typed request such as --gres=gpu:<type>:1 instead.
#
# Usage (the three variables must be set; sbatch passes them on to the job):
#   export GERMQUANT_SIF=/path/to/germquant-<short-commit>.sif
#   export GERMQUANT_MODELS=/path/to/models     # holds models/germline_nuclei_combined
#   export GERMQUANT_WORK=/path/to/work         # holds the input images, your recipes and the output folders
#   sbatch --export=ALL slurm_run_one.sbatch IMAGE RECIPE OUTDIR
# IMAGE   an absolute path under GERMQUANT_WORK, which is bound at the same path inside the image.
# RECIPE  /opt/germquant/config/config.yaml (the default recipe of the image's version), a .yaml file of your own under
#         GERMQUANT_WORK, or a profile name without a slash (config/profiles/<name>.yaml inside the image).
# OUTDIR  an absolute path under GERMQUANT_WORK; new or empty (use a new folder for every run).
# The job log (<job-name>_<job id>.out, in the folder you submit from) records the node, the GPU, the image's sha256,
# the pipeline commit inside the image and the run time. Keep it with the results.
set -u

: "${GERMQUANT_SIF:?set GERMQUANT_SIF to the image file (.sif)}"
: "${GERMQUANT_MODELS:?set GERMQUANT_MODELS to the folder that holds models/germline_nuclei_combined}"
: "${GERMQUANT_WORK:?set GERMQUANT_WORK to the folder that holds the inputs, the recipes and the outputs}"
if [ "$#" -ne 3 ]; then
    echo "usage: sbatch --export=ALL slurm_run_one.sbatch IMAGE RECIPE OUTDIR" >&2
    exit 2
fi
IMAGE=$1
RECIPE=$2
OUT=$3
WORK=${GERMQUANT_WORK%/}

fail() { echo "$*" >&2; exit 2; }
under_work() { case "$1" in "$WORK"/*) return 0 ;; *) return 1 ;; esac; }

case "$WORK" in /*) ;; *) fail "GERMQUANT_WORK must be an absolute path: $GERMQUANT_WORK" ;; esac
[ -f "$GERMQUANT_SIF" ] || fail "no image file at GERMQUANT_SIF=$GERMQUANT_SIF"
[ -d "$GERMQUANT_MODELS" ] || fail "no model folder at GERMQUANT_MODELS=$GERMQUANT_MODELS"
if [ ! -f "$GERMQUANT_MODELS/models/germline_nuclei_combined" ]; then
    echo "warning: no $GERMQUANT_MODELS/models/germline_nuclei_combined (the worm nucleus model)" >&2
fi
under_work "$IMAGE" || fail "IMAGE must lie under GERMQUANT_WORK ($WORK): $IMAGE"
[ -f "$IMAGE" ] || fail "no input image at $IMAGE"
under_work "$OUT" || fail "OUTDIR must lie under GERMQUANT_WORK ($WORK): $OUT"
if [ -d "$OUT" ] && [ -n "$(ls -A "$OUT")" ]; then
    fail "OUTDIR is not empty: use a new folder for every run: $OUT"
fi
case "$RECIPE" in
    *.yaml | *.yml)
        case "$RECIPE" in
            /opt/germquant/*) ;;
            *) under_work "$RECIPE" || fail "a recipe file must lie under GERMQUANT_WORK ($WORK): $RECIPE" ;;
        esac
        CFG=(--config "$RECIPE") ;;
    */*) fail "RECIPE: give a .yaml file or a profile name: $RECIPE" ;;
    *) CFG=(--profile "$RECIPE") ;;
esac

# A writable home for the job, best on node-local disk. Cell-ACDC and SpotMAX write small files there on first import.
JOB_HOME="${TMPDIR:-/tmp}/germquant_home_${SLURM_JOB_ID:-$$}"
mkdir -p "$OUT" "$JOB_HOME"

echo "job ${SLURM_JOB_ID:-none}  node $(hostname)  partition ${SLURM_JOB_PARTITION:-?}"
echo "cpus ${SLURM_CPUS_PER_TASK:-?}  gpus ${CUDA_VISIBLE_DEVICES:-none}"
date -u +"start %FT%TZ"
uname -r
nvidia-smi --query-gpu=driver_version,name,compute_cap,memory.total --format=csv
apptainer --version
sha256sum "$GERMQUANT_SIF"
echo "image $IMAGE"
echo "recipe ${CFG[*]}"
echo "output $OUT"

# --cleanenv keeps host variables out of the image; CUDA_VISIBLE_DEVICES is passed on, when SLURM set it, so the job
# uses the GPU that SLURM gave it (an empty value would hide every GPU). The model folder is bound read-only where the
# image looks for it.
GPU_ENV=()
if [ -n "${CUDA_VISIBLE_DEVICES:-}" ]; then
    GPU_ENV=(--env "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES")
fi
A=(apptainer exec --nv --cleanenv ${GPU_ENV[@]+"${GPU_ENV[@]}"} --home "$JOB_HOME"
   --bind "$WORK:$WORK" --bind "$GERMQUANT_MODELS:/opt/germquant/models:ro" "$GERMQUANT_SIF")
echo "--- inside the image"
"${A[@]}" cat /opt/germquant/BUILD_COMMIT
"${A[@]}" germquant --version
"${A[@]}" nvidia-smi -L
if ! "${A[@]}" germquant check-gpu; then
    echo "check-gpu failed: no usable GPU inside the image; stopping before a run on the CPU" >&2
    rm -rf "$JOB_HOME"
    exit 3
fi

echo "--- run"
S=$(date +%s)
"${A[@]}" germquant run "$IMAGE" "${CFG[@]}" --out "$OUT" > "$OUT/run.log" 2>&1
RC=$?
echo "run exit $RC after $(( $(date +%s) - S )) s"
tail -5 "$OUT/run.log"
echo "files written into the job's home folder:"
find "$JOB_HOME" -type f | head -20
rm -rf "$JOB_HOME"
date -u +"end %FT%TZ"
exit $RC
