#!/bin/bash
#SBATCH --job-name=delly_somatic
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --reservation=class-407009-2026-11-26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=03:25:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Somatic SV calling with Delly (tumor AD2881 vs adjacent normal AD2882)
set -euo pipefail

DATA=/data/courses/cancergenomics/2026
CONTAINER=$DATA/containers/delly.sif
TUMOR=$DATA/bam/AD2881.recal.bam
NORMAL=$DATA/bam/AD2882.recal.bam
REF=$DATA/references/Homo_sapiens_assembly38.fasta
OUTDIR=results/delly

mkdir -p $OUTDIR

# 1) SV discovery on both samples (tumor first, then normal)
apptainer exec --bind /data $CONTAINER delly sr \
    -g $REF \
    -h $SLURM_CPUS_PER_TASK \
    -o $OUTDIR/delly_raw.bcf \
    $TUMOR $NORMAL

# 2) Keep somatic SVs only (sample names = SM tags in the BAMs)
printf "AD2881\ttumor\nAD2882\tcontrol\n" > $OUTDIR/samples.tsv

apptainer exec --bind /data $CONTAINER delly filter \
    -f somatic \
    -s $OUTDIR/samples.tsv \
    -o $OUTDIR/delly_somatic.bcf \
    $OUTDIR/delly_raw.bcf
