#!/bin/bash
#SBATCH --job-name=subset_bams
#SBATCH --partition=pshort_el8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=10G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Small tumor/normal BAMs for IGV: only reads within +-5 kb of each breakpoint
# of the SVs that PASSed in at least one caller (results/merged/somatic_SV_merged_pass.tsv).
# Run from the project folder:  sbatch src/04_subset_bams.sh
set -euo pipefail

DATA=/data/courses/cancergenomics/2026
CONTAINER=/containers/apptainer/samtools-1.19.sif
SV=results/merged/somatic_SV_merged_pass.tsv
OUTDIR=results/igv
FLANK=5000

mkdir -p $OUTDIR

# BED with both breakpoints of every event (chrom1/pos1 = cols 1-2, chrom2/pos2 = cols 3-4)
awk -F'\t' -v OFS='\t' -v f=$FLANK 'NR>1 {
        for (i = 1; i <= 3; i += 2) { s = $(i+1) - f; if (s < 0) s = 0; print $i, s, $(i+1) + f }
    }' $SV | sort -k1,1 -k2,2n > $OUTDIR/sv_regions.bed

# extract those regions from each BAM (-M: overlapping regions don't duplicate reads) and index
for S in AD2881 AD2882; do   # tumor, normal
    apptainer exec --bind /data $CONTAINER samtools view -b -M -L $OUTDIR/sv_regions.bed \
        -o $OUTDIR/${S}.sv_regions.bam $DATA/bam/${S}.recal.bam
    apptainer exec --bind /data $CONTAINER samtools index $OUTDIR/${S}.sv_regions.bam
done
