#!/usr/bin/env bash
# ============================================================
# Run Elevation scoring in its Python 2.7 container
# ------------------------------------------------------------
# Usage: bash docker/run_elevation.sh
# Edit the two paths below if either repository moved.
# ============================================================
set -e
ELEVATION_DIR="C:/Users/Shalaine/Elevation"
PROJECT_DIR="C:/Users/Shalaine/Documents/Repos/bme615"

# Patch 6 (see docs/Elevation_Setup_Guide.docx).
# Elevation's CFD side-model needs a Doench 2016 supplementary file that is
# no longer downloadable, so request MIT and CCTOP instead. Both are built
# into Elevation and need no external data. Safe to re-run: once patched,
# the pattern no longer matches.

# Patch the Elevation predictor to use MIT and CCTOP models instead of CFD
sed -i "s|models=\['linear-raw-stacker', 'CFD'\]|models=['linear-raw-stacker', 'CCTOP', 'HsuZhang']|" \
    "${ELEVATION_DIR}/elevation/cmds/predict.py"

# Run the Elevation scoring script inside the Docker container
MSYS_NO_PATHCONV=1 docker run --rm \
  -v "${ELEVATION_DIR}:/elevation" \
  -v "${PROJECT_DIR}:/project" \
  -e PYTHONPATH=/elevation \
  elevation \
  python /project/docker/elevation_score.py \
         /project/data/raw/guide_comparison.csv \
         /project/data/derived/elevation_scores.csv

echo "done"
