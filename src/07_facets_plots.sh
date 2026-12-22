#!/bin/bash
#SBATCH --job-name=facets_plots
#SBATCH --partition=pshort_el8
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Extra FACETS figures for the report (src/07_facets_plots.R), using R from the facets-suite container.
# Needs the FACETS fit from src/06_facets.sh. Run from the project folder:  sbatch src/07_facets_plots.sh
set -euo pipefail

CONTAINER=/data/courses/cancergenomics/2026/containers/facets-suite-dev.img

mkdir -p figures
apptainer exec --bind /data $CONTAINER Rscript src/07_facets_plots.R
