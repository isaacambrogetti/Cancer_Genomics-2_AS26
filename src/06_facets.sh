#!/bin/bash
#SBATCH --job-name=facets
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --reservation=class-407009-2026-12-03
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:10:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Copy number, purity/ploidy and clonality with FACETS (facets-suite)
# tumor AD2881 vs adjacent normal AD2882, from precomputed snp-pileup counts
set -euo pipefail

DATA=/data/courses/cancergenomics/2026
CONTAINER=$DATA/containers/facets-suite-dev.img
PILEUP=$DATA/facets/AD2881__AD2882.snp_pileup.gz
OUTDIR=results/facets

mkdir -p $OUTDIR

# Two-pass run: a coarse segmentation (purity-cval) to fit purity/ploidy,
# then a finer one (cval) to call segments with that fit.
# --normal-depth lowered from 35 (exome default) to 20: WGS normal is ~32x median.
apptainer exec --bind /data $CONTAINER run-facets-wrapper.R \
    --counts-file $PILEUP \
    --sample-id AD2881__AD2882 \
    --directory $OUTDIR \
    --genome hg38 \
    --purity-cval 500 \
    --cval 150 \
    --normal-depth 20 \
    --seed 100 \
    --everything \
    --verbose
