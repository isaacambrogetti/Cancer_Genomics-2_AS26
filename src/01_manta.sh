#!/bin/bash
#SBATCH --job-name=manta_somatic
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --reservation=class-407009-2026-11-26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Somatic SV calling with Manta (tumor AD2881 vs adjacent normal AD2882)
set -euo pipefail

DATA=/data/courses/cancergenomics/2026
CONTAINER=$DATA/containers/manta_1.6.0.sif
TUMOR=$DATA/bam/AD2881.recal.bam
NORMAL=$DATA/bam/AD2882.recal.bam
REF=$DATA/references/Homo_sapiens_assembly38.fasta
RUNDIR=results/manta

mkdir -p results

apptainer exec --bind /data $CONTAINER configManta.py \
    --normalBam $NORMAL \
    --tumorBam $TUMOR \
    --referenceFasta $REF \
    --runDir $RUNDIR

apptainer exec --bind /data $CONTAINER python2 $RUNDIR/runWorkflow.py -m local -j $SLURM_CPUS_PER_TASK -g 48
