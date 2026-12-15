#!/bin/bash
# Makes tiled example images of the cells of variants (like make_variant_cell_images in
# workflow/rules/qc.smk), cropped from the nd2 files with the viewer's code instead of raw_pt.tif.
#
#   interactively, on a compute node from qlogin:
#       viewer/run_variant_images.sh [run_dir] R275P E161K [options]
#   or as a batch job:
#       qsub -cwd -o logs/variant_images.out -j y viewer/run_variant_images.sh [run_dir] R275P [options]
#
# Options: --num-cells 25 (cells per image)  --radius 100 (crop side length; ~200 fits iPSC cells)
#          --center cell|nucleus|bbox (crop centre; nucleus needs segmentation/<well>_grid/nuclei.csv)
#          --fit (only cells that fit whole in the crop)  --column aaChanges  --wells well1 well2
#          --cycles PT  --seed 12345  --out-dir output/variant_images/  --list (print variants and cell counts)
#          --single (one raw 16-bit TIFF per cell per channel, with the um/px calibration)
#          --singleandseq (as --single, plus every sequencing cycle/channel over the same area)  --seq-cycles 00 01
#          --cell-ids <id | well:id | cells.csv> ... (these cells instead of a random sample)
# Variants go before the options: --wells, --cycles and --cell-ids take several values.
# See python -m viewer.variant_images --help.
#$ -l mfree=8G
#$ -l h_rt=4:0:0
#$ -pe serial 1

source /net/fowler/vol1/shared/miniconda3/etc/profile.d/conda.sh
# the shared env run_viewer.sh uses; VIEWER_ENV=<env path> to use another
env_dir="${VIEWER_ENV:-/net/fowler/vol1/shared/miniconda3/envs/starcall-viewer}"
conda activate "$env_dir"

# the repo directory (holding viewer/), from this script's location, or for qsub (which runs a copy
# of the script) the working directory or its parent, if submitted from inside viewer/
repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)"
test -d "$repo_dir/viewer" || repo_dir="$(pwd)"
test -d "$repo_dir/viewer" || repo_dir="$(cd .. && pwd)"

# the run directory is the first argument if it is a directory, otherwise the current directory
run_dir="$(pwd)"
if test $# -gt 0 && test -d "$1"; then
    run_dir="$(cd "$1" && pwd)"
    shift
fi

cd "$repo_dir" && exec env PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 "$env_dir/bin/python" -m viewer.variant_images "$run_dir" "$@"
