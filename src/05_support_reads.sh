#!/bin/bash
#SBATCH --job-name=support_reads
#SBATCH --partition=pshort_el8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=10G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# For every SV detected by BOTH callers, collect the reads that directly link its two breakpoints:
#   pair  = discordant pair, read near one breakpoint and mate within +-W of the other
#   split = split read, a supplementary piece (SA tag) within +-W of the other breakpoint
# Only MAPQ >= 20. Writes one small BAM per event and sample (results/igv/support/) + summary.tsv.
# Run from the project folder:  sbatch src/05_support_reads.sh
set -euo pipefail

CONTAINER=/containers/apptainer/samtools-1.19.sif
SV=results/merged/somatic_SV_merged.tsv
OUT=results/igv/support
W=1000
MINQ=20
samtools() { apptainer exec --bind /data $CONTAINER samtools "$@"; }

mkdir -p $OUT
printf "event\tsample\tpairs\tsplit_reads\tpair_strands(bp1/mate)\n" > $OUT/summary.tsv

# reads in the window around (c, p) that link to (oc, op); prints: name  type  strands
links() {  # bam c p oc op
    samtools view -q $MINQ "$1" "$2:$(( $3 > W ? $3 - W : 1 ))-$(( $3 + W ))" |
    awk -F'\t' -v oc="$4" -v op="$5" -v w=$W '
        !and($2, 256) && !and($2, 2048) {
            rs = and($2, 16) ? "-" : "+"; ms = and($2, 32) ? "-" : "+"
            mc = ($7 == "=") ? $3 : $7
            if (mc == oc && $8 >= op - w && $8 <= op + w) print $1 "\tpair\t" rs "/" ms
            for (i = 12; i <= NF; i++) if ($i ~ /^SA:Z:/) {
                n = split(substr($i, 6), sa, ";")
                for (j = 1; j <= n; j++) if (split(sa[j], f, ",") >= 3 && f[1] == oc && f[2] >= op - w && f[2] <= op + w)
                    print $1 "\tsplit\t" rs "/" f[3]
            }
        }'
}

# events detected by both callers (neither filter column is NA)
awk -F'\t' 'NR > 1 && $6 != "NA" && $7 != "NA" {print $1, $2, $3, $4, $5}' $SV |
while read -r c1 p1 c2 p2 type; do
    ev=${type}_${c1}_${p1}
    for S in AD2881 AD2882; do   # tumor, normal
        bam=results/igv/$S.sv_regions.bam
        { links $bam $c1 $p1 $c2 $p2 | sed 's/$/\tbp1/'
          links $bam $c2 $p2 $c1 $p1 | sed 's/$/\tbp2/'; } > $OUT/$ev.$S.links.tsv

        pairs=$(awk '$2 == "pair"' $OUT/$ev.$S.links.tsv | cut -f1 | sort -u | wc -l)
        splits=$(awk '$2 == "split"' $OUT/$ev.$S.links.tsv | cut -f1 | sort -u | wc -l)
        strands=$(awk '$2 == "pair" && $4 == "bp1" {print $3}' $OUT/$ev.$S.links.tsv | sort | uniq -c |
                  awk '{printf "%s%s:%s", (NR > 1 ? "," : ""), $2, $1}')
        printf "%s\t%s\t%s\t%s\t%s\n" $ev $S $pairs $splits "${strands:--}" >> $OUT/summary.tsv

        cut -f1 $OUT/$ev.$S.links.tsv | sort -u > $OUT/$ev.$S.reads.txt
        if [ -s $OUT/$ev.$S.reads.txt ]; then
            samtools view -b -N $OUT/$ev.$S.reads.txt -o $OUT/$ev.$S.bam $bam
            samtools index $OUT/$ev.$S.bam
        fi
        rm $OUT/$ev.$S.links.tsv
    done
done

column -t $OUT/summary.tsv
