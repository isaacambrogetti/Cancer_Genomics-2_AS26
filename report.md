# Somatic structural variants, copy number and clonality: AD2881 (tumor) vs AD2882 (adjacent normal)

Cancer Genomics practical, WGS, reference GRCh38.

| Sample | Role | Note |
|---|---|---|
| AD2881 | tumor | |
| AD2882 | control | adjacent tissue, so it may itself contain tumor cells |

All heavy steps ran on the cluster through Slurm, with every tool taken from an apptainer container (`apptainer exec --bind /data <image> <tool>`), so no module has to be loaded and the tool versions are fixed. Scripts are in `src/`, results in `results/`, figures in `figures/`.

| Step | Script | Output |
|---|---|---|
| 1. SV calling, Manta | `src/01_manta.sh` | `results/manta/` |
| 2. SV calling, Delly | `src/02_delly.sh` | `results/delly/` |
| 3. Merge and compare callers | `src/03_merge_sv.py` | `results/merged/` |
| 4. Subset BAMs for IGV | `src/04_subset_bams.sh` | `results/igv/*.sv_regions.bam` |
| 5. Reads that support each SV | `src/05_support_reads.sh` | `results/igv/support/` |
| 6. Copy number, purity, ploidy, clonality (FACETS) | `src/06_facets.sh` | `results/facets/` |
| 7. Extra FACETS figures | `src/07_facets_plots.sh` → `src/07_facets_plots.R` | `figures/facets_*.png` |

### How to run everything

All commands run from the project folder. Batch jobs go through `sbatch`; the merge script is short and runs interactively on a compute node with `srun`, because `apptainer` is not available on the login node.

```bash
sbatch src/01_manta.sh
sbatch src/02_delly.sh
srun --cpus-per-task=1 --mem-per-cpu=10GB --time=01:00:00 --partition=pshort_el8 python3 src/03_merge_sv.py # needs 01 and 02
sbatch src/04_subset_bams.sh
sbatch src/05_support_reads.sh
sbatch src/06_facets.sh         # independent from previous steps
sbatch src/07_facets_plots.sh
```

---

## 1. Structural variant calling

Two callers are used because they find SVs in different ways, and agreement between two independent methods is stronger evidence than either alone:
- **Manta** assembles each candidate breakpoint into a contig from discordant pairs and split reads, so its breakpoints are usually base-pair exact.
- **Delly** clusters discordant pairs and split reads and refines the breakpoint by split-read alignment; where there are no split reads, its breakpoint is only known to within a few hundred bp.

Both run in tumor/normal mode: a SV counts as somatic only if it has support in the tumor and none (or almost none) in the normal.

### 1.1 Manta (`src/01_manta.sh`)

```bash
apptainer exec --bind /data $CONTAINER configManta.py \
    --normalBam $NORMAL \
    --tumorBam $TUMOR \
    --referenceFasta $REF \
    --runDir $RUNDIR

apptainer exec --bind /data $CONTAINER python2 $RUNDIR/runWorkflow.py -m local -j $SLURM_CPUS_PER_TASK -g 48
```

**Why it is done like this**
- Manta works in two steps. `configManta.py` only writes a run folder (`results/manta/`) with a workflow script; `runWorkflow.py` then does the actual calling.
- `--normalBam` / `--tumorBam` switch Manta to somatic mode: it writes `somaticSV.vcf.gz` (tumor only), next to `diploidSV.vcf.gz` (germline) and `candidateSV.vcf.gz` (every unfiltered candidate).
- No `--exome` flag: this is WGS, so Manta's depth filters (`MaxDepth`) assume a uniform genome-wide coverage.

### 1.2 Delly (`src/02_delly.sh`)

```bash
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
```

### 1.3 Raw numbers

| | Manta | Delly |
|---|---|---|
| raw candidates | 125,378 (`candidateSV.vcf.gz`) | 89,605 (`delly_raw.bcf`) |
| somatic records | 82 (`somaticSV.vcf.gz`) | 10 (`delly_somatic.bcf`) |
| somatic events | 48 (a translocation is 2 Manta records, see 2.1) | 10 |

Counted with:
```bash
zcat results/manta/results/variants/somaticSV.vcf.gz | grep -vc '^#'
apptainer exec --bind /data $container bcftools view results/delly/delly_somatic.bcf | grep -vc '^#'
```

---

## 2. Merging the two callers (`src/03_merge_sv.py`)

```python
#!/usr/bin/env python3
"""Merge somatic SV calls from Manta and Delly (one row per event).

Outputs (in --outdir):
  somatic_SV_merged.tsv       all events
  somatic_SV_merged_pass.tsv  events PASS in at least one tool
  somatic_SV_merged_pass.vcf  same events as VCF for IGV (tool verdicts in INFO MANTA_FILTER/DELLY_FILTER)

Columns: chrom1 pos1 chrom2 pos2 svtype manta_filter delly_filter
  svtype       : DEL / DUP / INV / INS / BND (Delly's type is used when Manta only says BND)
  manta_filter : PASS, the failed filter(s) e.g. "MaxDepth,MinSomaticScore", or NA if not called
  delly_filter : same for Delly

Matching: Manta's two BND mate records are collapsed into one event; a Manta and a Delly
event are the same if both breakpoints are within --tol bp and the junction orientation agrees.

Run on a compute node (apptainer is not on the login node):
  srun --cpus-per-task=1 --mem-per-cpu=10GB --time=01:00:00 --partition=pshort_el8 \\
      python src/03_merge_sv.py
"""
import argparse
import gzip
import os
import re
import subprocess

# Junction orientation = Delly's CT tag, e.g. "3to5": 3' end of breakpoint 1 joined to 5' end of breakpoint 2.
# Used to keep coherence between tools which might identify in different orientations the same SV.
FLIP = {"3to5": "5to3", "5to3": "3to5", "3to3": "3to3", "5to5": "5to5", "NtoN": "NtoN"}
# Manta has no CT tag: orientation implied by the SV type (NtoN = unknown, matches anything)
CT_OF_TYPE = {"DEL": "3to5", "DUP": "5to3", "INS": "NtoN"}


def read_vcf(lines):
    """Return the ##contig header lines and the records (as dicts) of a VCF."""
    contigs, recs = [], []
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith("##contig"):
            contigs.append(line)
        elif not line.startswith("#"):
            f = line.split("\t")
            info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
            recs.append(dict(chrom=f[0], pos=int(f[1]), id=f[2], alt=f[4],
                             filter=f[6].replace(";", ","), info=info))
    return contigs, recs


def parse_bnd_alt(alt):
    """Manta BND ALT -> (partner chrom, partner pos, orientation).

    e.g. N[chr2:100[  ->  ('chr2', 100, '3to5')
      bracket after the base  -> our 3' end is joined, before it -> our 5' end
      '[' -> partner's 5' end is joined, ']' -> partner's 3' end
    """
    m = re.search(r"([\[\]])(.+):(\d+)[\[\]]", alt)
    ct = ("5" if alt[0] in "[]" else "3") + "to" + ("5" if m.group(1) == "[" else "3")
    return m.group(2), int(m.group(3)), ct


def to_event(r, rank, tool):
    """One VCF record -> one event, with the lower breakpoint first."""
    info, svtype = r["info"], r["info"]["SVTYPE"]
    c1, p1 = r["chrom"], r["pos"]
    if svtype != "BND":                 # DEL/DUP/INV/INS: both breakpoints on the same chromosome
        c2, p2 = c1, int(info["END"])
        ct = info.get("CT") or CT_OF_TYPE.get(svtype, "NtoN")
    elif tool == "delly":               # Delly BND: partner breakpoint in CHR2/POS2
        c2, p2, ct = info["CHR2"], int(info["POS2"]), info["CT"]
    else:                               # Manta BND: partner breakpoint written in ALT
        c2, p2, ct = parse_bnd_alt(r["alt"])

    if (rank[c2], p2) < (rank[c1], p1):  # put the lower breakpoint first
        c1, p1, c2, p2, ct = c2, p2, c1, p1, FLIP[ct]

    event = dict(chrom1=c1, pos1=p1, chrom2=c2, pos2=p2, ct=ct, svtype=svtype,
                 manta_filter="NA", delly_filter="NA")
    event[tool + "_filter"] = r["filter"]
    return event


def same_event(m, d, tol):
    return (m["chrom1"] == d["chrom1"] and m["chrom2"] == d["chrom2"]
            and abs(m["pos1"] - d["pos1"]) <= tol and abs(m["pos2"] - d["pos2"]) <= tol
            and (m["ct"] == d["ct"] or "NtoN" in (m["ct"], d["ct"])))


def merge(manta, delly, tol):
    """Pair each Delly event with the closest unused matching Manta event; keep the rest as they are."""
    used, merged = set(), []
    for d in delly:
        hits = [i for i, m in enumerate(manta) if i not in used and same_event(m, d, tol)]
        if not hits:
            merged.append(d)
            continue
        best = min(hits, key=lambda i: abs(manta[i]["pos1"] - d["pos1"]) + abs(manta[i]["pos2"] - d["pos2"]))
        used.add(best)
        m = manta[best]
        svtype = d["svtype"] if m["svtype"] == "BND" else m["svtype"]  # Manta writes INV as BND
        merged.append({**m, "svtype": svtype, "delly_filter": d["delly_filter"]})
    merged += [m for i, m in enumerate(manta) if i not in used]
    return merged


def write_tsv(events, path):
    cols = ["chrom1", "pos1", "chrom2", "pos2", "svtype", "manta_filter", "delly_filter"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for e in events:
            fh.write("\t".join(str(e[c]) for c in cols) + "\n")


def write_vcf(events, contigs, path):
    """Minimal sites-only VCF; FILTER=PASS if any tool passed, else the failed filters."""
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.writelines(c + "\n" for c in contigs)
        fh.write('##FILTER=<ID=PASS,Description="PASS in at least one of Manta/Delly">\n'
                 '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
                 '##INFO=<ID=END,Number=1,Type=Integer,Description="End position (non-BND)">\n'
                 '##INFO=<ID=CHR2,Number=1,Type=String,Description="Contig of second breakpoint">\n'
                 '##INFO=<ID=POS2,Number=1,Type=Integer,Description="Position of second breakpoint">\n'
                 '##INFO=<ID=MANTA_FILTER,Number=.,Type=String,Description="Manta FILTER (NA = not called)">\n'
                 '##INFO=<ID=DELLY_FILTER,Number=.,Type=String,Description="Delly FILTER (NA = not called)">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i, e in enumerate(events, 1):
            mf, df = e["manta_filter"], e["delly_filter"]
            filt = "PASS" if "PASS" in (mf, df) else ";".join(f for f in (mf, df) if f != "NA")
            info = f"SVTYPE={e['svtype']}"
            if e["svtype"] == "BND":    # breakend notation, as seen from breakpoint 1
                p = f"{e['chrom2']}:{e['pos2']}"
                alt = {"3to5": f"N[{p}[", "3to3": f"N]{p}]", "5to3": f"]{p}]N", "5to5": f"[{p}[N"}[e["ct"]]
            else:
                alt = f"<{e['svtype']}>"
                info += f";END={e['pos2']}"
            info += f";CHR2={e['chrom2']};POS2={e['pos2']};MANTA_FILTER={mf};DELLY_FILTER={df}"
            fh.write(f"{e['chrom1']}\t{e['pos1']}\tSV{i:03d}\tN\t{alt}\t.\t{filt}\t{info}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manta", default="results/manta/results/variants/somaticSV.vcf.gz")
    ap.add_argument("--delly", default="results/delly/delly_somatic.bcf")
    ap.add_argument("--outdir", default="results/merged")
    ap.add_argument("--container", default="/containers/apptainer/bcftools:1.21--h8b25389_0",
                    help="apptainer image providing bcftools")
    ap.add_argument("--tol", type=int, default=500, help="max distance per breakpoint to call a match (bp)")
    a = ap.parse_args()

    # Manta VCF (gzipped text); its contig order is used to sort everything
    with gzip.open(a.manta, "rt") as fh:
        contigs, manta_recs = read_vcf(fh)
    rank = {re.search(r"ID=([^,>]+)", c).group(1): i for i, c in enumerate(contigs)}

    manta, mates = [], set()
    for r in manta_recs:
        if r["id"] in mates:    # second record of a BND pair: already added with its mate
            continue
        mates.add(r["info"].get("MATEID"))
        manta.append(to_event(r, rank, "manta"))

    # Delly BCF (binary): convert to text with bcftools
    cmd = ["apptainer", "exec", "--bind", "/data", a.container, "bcftools", "view", a.delly]
    _, delly_recs = read_vcf(subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines())
    delly = [to_event(r, rank, "delly") for r in delly_recs]

    events = merge(manta, delly, a.tol)
    events.sort(key=lambda e: (rank[e["chrom1"]], e["pos1"], e["pos2"]))
    passed = [e for e in events if "PASS" in (e["manta_filter"], e["delly_filter"])]

    os.makedirs(a.outdir, exist_ok=True)
    out = os.path.join(a.outdir, "somatic_SV_merged")
    write_tsv(events, out + ".tsv")
    write_tsv(passed, out + "_pass.tsv")
    write_vcf(passed, contigs, out + "_pass.vcf")

    both = sum(e["manta_filter"] != "NA" and e["delly_filter"] != "NA" for e in events)
    print(f"Manta: {len(manta)}  Delly: {len(delly)}  merged: {len(events)}  in both: {both}  passed: {len(passed)}")
    print(f"wrote {out}.tsv, {out}_pass.tsv, {out}_pass.vcf")


if __name__ == "__main__":
    main()
```

### 2.1 What the code does, and why

The goal is one row per event, with each caller's FILTER verdict side by side, so that the two callers can be compared directly.

1. **Reading the files** (`read_vcf`, `main`). Delly's BCF is binary, so the script runs `bcftools view` to turn it into text first. VCF records are turned into small dictionaries; `INFO` becomes a dictionary like `{"SVTYPE": "BND", "CT": "3to5"}`.
2. **One record → one event** (`to_event`). Every event is stored as two breakpoints (`chrom1:pos1`, `chrom2:pos2`) plus the junction orientation `ct`:
   - DEL/DUP/INV/INS: both breakpoints on the same chromosome, `pos2 = END`.
   - Delly BND: the partner breakpoint is in `INFO/CHR2` and `INFO/POS2`, orientation in `INFO/CT`.
   - Manta BND: the partner breakpoint is written inside the ALT field, in VCF bracket notation (`parse_bnd_alt`, explained below).
3. **Manta mates are collapsed.** Manta writes each translocation twice, once from each end (two records that point at each other through `MATEID`). The script keeps the first and skips its mate; that is why Manta's 82 records become 48 events.
4. **Matching** (`same_event`, `merge`). A Manta and a Delly event are the same if
   - both are on the same chromosomes,
   - **both breakpoints are within 500 bp** (`--tol`), and
   - the junction orientation agrees (`NtoN`, "unknown", matches anything).

   500 bp is chosen because Delly calls without split reads only know their breakpoints to within a few hundred bp (about one insert size; the median insert here is 248 bp, MAD 48, from the Delly log), while two genuinely different SVs within 500 bp of each other at *both* ends are very unlikely. The orientation check stops, for example, a deletion and a tandem duplication at the same place from being merged. If several Manta events match, the closest one is taken, and each Manta event is used at most once.
5. **SV type.** Manta writes inversions as BND pairs, while Delly labels them INV. When the two are merged, Delly's more specific type is kept.
6. **Output.** All events (`somatic_SV_merged.tsv`), events with PASS in at least one caller (`_pass.tsv`) and the same as a minimal VCF (`_pass.vcf`) that IGV can load as a track.


---

## 3. Visual validation in IGV

### 3.1 Small BAMs around the breakpoints (`src/04_subset_bams.sh`)

```bash
# Small tumor/normal BAMs for IGV: only reads within +-5 kb of each breakpoint
# of the SVs that PASSed in at least one caller (results/merged/somatic_SV_merged_pass.tsv).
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
```

This is done because whole-genome BAMs are far too large to load into IGV on a laptop, so only the reads near the 17 events that PASS in at least one caller are kept.
- **±5 kb** around each breakpoint: wide enough to see the coverage level on both sides of a breakpoint and the discordant pairs (inserts are about 250 bp), small enough that the BAMs stay a few MB.
- The `awk` line writes two BED lines per event, one for each breakpoint (columns 1–2 and 3–4 of the TSV); start positions are clipped at 0 near chromosome ends. The BED is sorted so the regions are read in genome order.
- `samtools view -M` uses a multi-region iterator: when two windows overlap, each read is written once instead of twice.
- Both BAMs are indexed, because IGV needs the `.bai` to jump to a region.

### 3.2 Reads that link the two breakpoints (`src/05_support_reads.sh`)

```bash
# For every SV detected by BOTH callers, collect the reads that directly link its two breakpoints:
#   pair  = discordant pair, read near one breakpoint and mate within +-W of the other
#   split = split read, a supplementary piece (SA tag) within +-W of the other breakpoint
# Only MAPQ >= 20. Writes one small BAM per event and sample (results/igv/support/) + summary.tsv.
set -euo pipefail

CONTAINER=/containers/apptainer/samtools-1.19.sif
SV=results/merged/somatic_SV_merged.tsv
OUT=results/igv/support
W=1000
MINQ=20
samtools() { apptainer exec --bind /data $CONTAINER samtools "$@"; }

mkdir -p $OUT
printf "event\tsample\tpairs\tsplit_reads\tpair_strands(bp1/mate)\n" > $OUT/summary.tsv

# Reads within +-W of breakpoint (c, p) that link to the other breakpoint (oc, op).
# Prints one line per link:  read_name  pair|split  read_strand/partner_strand
# (-F 0x900: primary alignments only, no secondary/supplementary)
links() {  # bam c p oc op
    samtools view -q $MINQ -F 0x900 "$1" "$2:$(( $3 > W ? $3 - W : 1 ))-$(( $3 + W ))" |
    awk -F'\t' -v oc="$4" -v op="$5" -v w=$W '
        function near(c, p) { return c == oc && p >= op - w && p <= op + w }
        {
            strand      = and($2, 16) ? "-" : "+"
            mate_strand = and($2, 32) ? "-" : "+"
            mate_chrom  = ($7 == "=") ? $3 : $7
            if (near(mate_chrom, $8)) print $1 "\tpair\t" strand "/" mate_strand

            # SA:Z:chrom,pos,strand,CIGAR,MAPQ,NM;...  = the other pieces of a split read
            for (i = 12; i <= NF; i++) if ($i ~ /^SA:Z:/) {
                n = split(substr($i, 6), sa, ";")
                for (j = 1; j <= n; j++) {
                    split(sa[j], f, ",")
                    if (near(f[1], f[2])) print $1 "\tsplit\t" strand "/" f[3]
                }
            }
        }'
}

# events detected by both callers (neither filter column is NA)
awk -F'\t' 'NR > 1 && $6 != "NA" && $7 != "NA" {print $1, $2, $3, $4, $5}' $SV |
while read -r c1 p1 c2 p2 type; do
    ev=${type}_${c1}_${p1}
    for S in AD2881 AD2882; do   # tumor, normal
        bam=results/igv/$S.sv_regions.bam
        tsv=$OUT/$ev.$S.links.tsv
        { links $bam $c1 $p1 $c2 $p2 | sed 's/$/\tbp1/'     # look from both breakpoints
          links $bam $c2 $p2 $c1 $p1 | sed 's/$/\tbp2/'; } > $tsv

        # number of distinct reads of each type
        read pairs splits <<< "$(awk '!seen[$1, $2]++ {n[$2]++} END {print n["pair"]+0, n["split"]+0}' $tsv)"
        # strand combinations of the pairs seen from bp1, e.g. "+/-:12,-/+:3"
        strands=$(awk '$2 == "pair" && $4 == "bp1" {print $3}' $tsv | sort | uniq -c |
                  awk '{printf "%s%s:%s", (NR > 1 ? "," : ""), $2, $1}')
        printf "%s\t%s\t%s\t%s\t%s\n" $ev $S $pairs $splits "${strands:--}" >> $OUT/summary.tsv

        # BAM with only the supporting reads, for IGV
        cut -f1 $tsv | sort -u > $OUT/$ev.$S.reads.txt
        if [ -s $OUT/$ev.$S.reads.txt ]; then
            samtools view -b -N $OUT/$ev.$S.reads.txt -o $OUT/$ev.$S.bam $bam
            samtools index $OUT/$ev.$S.bam
        fi
        rm $tsv
    done
done

column -t $OUT/summary.tsv
```

In IGV, a breakpoint region holds hundreds of normal reads, and the few that support the SV are hard to see. This script keeps only the reads that physically connect the two breakpoints, and writes them to a small BAM per event and sample, which IGV can show as its own track.
- Two kinds of evidence are collected (`links`):
  - **pair**: the read is near one breakpoint and its mate is near the other (columns 7–8 of the SAM record, `RNEXT`/`PNEXT`);
  - **split**: the read is split by the aligner, and its other piece (the `SA:Z` tag) is near the other breakpoint.
- **W = ±1 kb** around the partner breakpoint: a mate can land up to one insert size beyond the junction, and pair-only calls are imprecise by a few hundred bp.
- **MAPQ ≥ 20** (`-q 20`): drops reads that could align equally well elsewhere, i.e. most of the noise in repeats.
- **`-F 0x900`**: only the primary alignment of each read, so a split read is counted once (its supplementary piece is found through the SA tag instead).
- The search is done **from both breakpoints** (`bp1`, `bp2`), because a read's primary alignment can be on either side.
- Reads are counted by **distinct name**, so a pair seen from both sides is counted once.
- The **strand** column (read/mate) summarises the junction orientation: a deletion gives `+/-` pairs, an inversion gives `+/+` at one junction and `-/-` at the other, a translocation gives one fixed combination.
- Only the 6 events detected by both callers were checked (the `awk` filter on columns 6 and 7).

---

## 4. Copy number, purity, ploidy and clonality (FACETS)

### 4.1 Input and orientation check
The course provided the SNP read counts (`/data/courses/cancergenomics/2026/facets/AD2881__AD2882.snp_pileup.gz`, made with `snp-pileup` at common SNP positions). The file is named tumor first, but FACETS assumes that column 1 is the normal and column 2 the tumor, so I checked with AI the column order before running.

Across the genome, the sites heterozygous in column 1 lose their 50/50 balance in column 2. On chr17p, about 1.5% of those sites fall outside 0.25–0.75, against about 0.7% in the background. The reverse doesn't happen. So column 1 is AD2882 (normal) and column 2 is AD2881 (tumor), as FACETS expects.

### 4.2 Run (`src/06_facets.sh`)

```bash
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
```

`run-facets-wrapper.R` is the command-line front end of facets-suite. It is not in the project: it lives inside the container at `/usr/bin/run-facets-wrapper.R` (a copy is kept in `src/run-facets-wrapper.R` for reference). It reads the counts, runs the `facets` R package and writes the fit, plots and summary tables.

**How FACETS works, in short.** At every SNP it measures two things in the tumor relative to the normal:
- the **log-ratio** of depth (logR): more copies give more reads;
- the **allelic imbalance** (logOR) at SNPs heterozygous in the normal: if the two parental copies are unequal (a gain of one allele, or LOH), the tumor allele fractions move away from 50%.

It cuts the genome into segments where both are constant, then finds the purity and ploidy for which every segment's logR and logOR are best explained by whole numbers of copies (total and minor allele) in a fraction of cells.

**Why these parameters**
- **Two passes.** `--purity-cval 500` is a coarse segmentation (high penalty = few, long segments) used only to fit purity and ploidy: long segments give stable estimates and are not thrown off by noise. `--cval 150` is a finer segmentation, called with that fit, to find smaller events such as the 1.35 Mb 12p gain.
- **`--normal-depth 20`.** The default minimum normal depth is 35, which suits exomes. The normal here is about 32x median coverage, so at 35 most SNPs would have been thrown away.
- **`--seed 100`.** FACETS samples SNPs at random so the seed makes the result reproducible.
- **`--genome hg38`** matches the reference of the BAMs; it sets centromere positions and the gene annotation.
- **`--everything`** also writes the gene-level and arm-level tables and the QC file.

The job ran in 40 minutes and peaked at 26 GB of memory. Of 9.7 M SNPs, 1.3 M were heterozygous in the normal.

### 4.3 Extra figures (`src/07_facets_plots.sh`, `src/07_facets_plots.R`)

The FACETS genome plot squeezes 3 Gb into one panel, so the two most interesting results are hard to see in it. A short R script reads the fit (`AD2881__AD2882_hisens.rds`, which holds the SNP table `snps` and the segment table `segs`) and draws them with ggplot2. The R script is launched by a small Slurm script that runs it with the R of the facets-suite container, which already has `facets` and `ggplot2` installed:

```bash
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
```

```r
#!/usr/bin/env Rscript
# Extra FACETS figures for the report, from the fine-pass (hisens) fit:
#   figures/facets_sv_boundaries.png  copy number on chr8, chr9, chr12 with the SV breakpoints that end on a boundary
#   figures/facets_clonality.png      cell fraction of every copy-number gain >= 1 Mb (clonal vs subclonal)
# Launched by src/07_facets_plots.sh (run from the project folder:  sbatch src/07_facets_plots.sh)
suppressPackageStartupMessages(library(ggplot2))

fit    <- readRDS("results/facets/AD2881__AD2882/AD2881__AD2882_hisens.rds")
segs   <- fit$segs
purity <- fit$purity

# ---- 1. Copy number around the SVs that land on copy-number boundaries ----
# window shown per chromosome (Mb) and the SV breakpoints from results/merged/somatic_SV_merged.tsv
win <- data.frame(chrom = c(8, 9, 12), from = c(20, 55, 0), to = c(90, 140, 40))
sv  <- data.frame(chrom = c(8, 12, 9),
                  pos   = c(49041532, 16754820, 65285735) / 1e6,
                  label = c("chr8-chr12 BND", "chr8-chr12 BND", "chr9 BND (Manta)"))

in_win <- function(d, x) { w <- win[match(d$chrom, win$chrom), ]; !is.na(w$from) & x >= w$from & x <= w$to }

snps <- fit$snps[fit$snps$chrom %in% win$chrom, c("chrom", "maploc", "cnlr")]
snps <- snps[seq(1, nrow(snps), by = 10), ]                 # every 10th SNP is enough to see the level
snps$mb <- snps$maploc / 1e6
snps <- snps[in_win(snps, snps$mb), ]

s <- segs[segs$chrom %in% win$chrom, ]
s$from <- pmax(s$start / 1e6, win$from[match(s$chrom, win$chrom)])
s$to   <- pmin(s$end / 1e6,   win$to[match(s$chrom, win$chrom)])
s <- s[s$to > s$from, ]

# two panels stacked: log-ratio (points + segment medians) and integer copy number
lr <- "copy-number log-ratio"; cn <- "integer copy number"
cn_long <- rbind(data.frame(chrom = s$chrom, from = s$from, to = s$to, y = s$tcn.em, allele = "total"),
                 data.frame(chrom = s$chrom, from = s$from, to = s$to, y = s$lcn.em, allele = "minor"))
cn_long$panel <- cn
lab <- function(x) paste0("chr", x)

p1 <- ggplot() +
  geom_point(data = transform(snps, panel = lr), aes(mb, cnlr), size = 0.1, alpha = 0.15, colour = "grey40") +
  geom_segment(data = transform(s, panel = lr), aes(x = from, xend = to, y = cnlr.median, yend = cnlr.median),
               colour = "red", size = 1) +
  geom_segment(data = cn_long, aes(x = from, xend = to, y = y, yend = y, colour = allele), size = 1.5) +
  geom_vline(data = sv, aes(xintercept = pos), linetype = "dashed", colour = "blue") +
  geom_text(data = transform(sv, panel = cn), aes(x = pos, y = 4.6, label = label),
            colour = "blue", size = 3, hjust = -0.05) +
  scale_colour_manual(values = c(total = "black", minor = "red")) +
  facet_grid(panel ~ chrom, scales = "free", labeller = labeller(chrom = lab)) +
  coord_cartesian(clip = "off") +
  labs(x = "position (Mb)", y = NULL, colour = "copy number",
       title = "Copy number around the SVs that land on copy-number boundaries",
       subtitle = sprintf("FACETS fine pass, purity %.2f, ploidy %.2f; blue dashed = SV breakpoint", purity, fit$ploidy)) +
  theme_bw() + theme(legend.position = "bottom")
ggsave("figures/facets_sv_boundaries.png", p1, width = 11, height = 6, dpi = 150)

# ---- 2. Clonality: cell fraction of each copy-number gain ----
g <- segs[segs$chrom < 23 & segs$tcn.em > 2 & !is.na(segs$lcn.em) & segs$end - segs$start >= 1e6, ]
g$region <- sprintf("chr%d:%.1f-%.1f Mb  (%d/%d)", g$chrom, g$start / 1e6, g$end / 1e6, g$tcn.em, g$lcn.em)
g$region <- factor(g$region, levels = rev(g$region))           # genome order, top to bottom
g$group  <- ifelse(g$cf.em >= purity - 0.02, "clonal (all tumor cells)", "subclonal")

p2 <- ggplot(g, aes(cf.em, region, colour = group)) +
  geom_vline(xintercept = purity, linetype = "dashed") +
  geom_point(aes(size = (end - start) / 1e6)) +
  scale_x_continuous(limits = c(0, 0.32),
                     sec.axis = sec_axis(~ . / purity, name = "share of tumor cells (cell fraction / purity)",
                                         labels = scales::percent)) +
  scale_colour_manual(values = c("clonal (all tumor cells)" = "firebrick", subclonal = "steelblue")) +
  labs(x = "cell fraction (share of all cells in the sample)", y = NULL, size = "length (Mb)", colour = NULL,
       title = "Copy-number gains: one clonal group and one subclonal group",
       subtitle = "segments >= 1 Mb, label = total/minor copies; dashed line = purity 0.30 (every tumor cell)") +
  theme_bw()
ggsave("figures/facets_clonality.png", p2, width = 9, height = 5, dpi = 150)

cat("wrote figures/facets_sv_boundaries.png, figures/facets_clonality.png\n")
```

**Why it is done like this:** only every 10th SNP is drawn (1 M points would only make a grey block); the windows are chosen to show the gains with some flanking diploid sequence; the clonality plot keeps gains ≥ 1 Mb with a known minor copy number, which removes small centromeric and acrocentric segments that are artefacts (see 5.7).

---

## 5. Results

### 5.1 Merged SV calls

```
Manta: 48  Delly: 10  merged: 52  in both: 6  passed: 17
```

Merged result (`results/merged/somatic_SV_merged.tsv`): **52 events**, of which 33 are BND, 11 DEL, 6 DUP and 2 INV.

| Category | Events |
|---|---|
| detected by both callers | 6 |
| PASS in both callers | 1 |
| PASS in at least one caller (`somatic_SV_merged_pass.tsv`) | 17 |

The categories are taken from the TSV with `awk` (column 6 = Manta filter, 7 = Delly filter, `NA` = not called):
```bash
# detected by both callers: neither filter column is NA
awk -F'\t' 'NR==1 || ($6!="NA" && $7!="NA")' results/merged/somatic_SV_merged.tsv
# PASS in both
awk -F'\t' 'NR==1 || ($6=="PASS" && $7=="PASS")' results/merged/somatic_SV_merged.tsv
```

Events detected by both callers:

| chrom1 | pos1 | chrom2 | pos2 | type | Manta | Delly |
|---|---|---|---|---|---|---|
| chr1 | 25,283,660 | chr1 | 25,409,849 | INV | PASS | PASS |
| chr1 | 227,894,537 | chr1 | 227,990,144 | DEL | MaxDepth | PASS |
| chr3 | 87,558,390 | chr19 | 4,512,571 | BND | PASS | LowQual |
| chr8 | 49,041,532 | chr12 | 16,754,820 | BND | PASS | LowQual |
| chr9 | 83,888,013 | chr9 | 85,841,926 | INV | MinSomaticScore | PASS |
| chr21 | 10,452,432 | chr22 | 10,754,723 | BND | MaxDepth | PASS |

Every event seen by both callers passes in at least one of them; the non-PASS verdicts mean:
- `MaxDepth` (Manta): depth around the breakpoint is far above the genome average, typical of collapsed repeats;
- `MinSomaticScore` (Manta): too little confidence that the event is absent from the normal;
- `LowQual` (Delly): too few reads for a confident genotype.

### 5.2 Reads supporting the SVs and IGV

| Event                                    | Tumor pairs | Tumor split | Normal pairs | Normal split | Pair orientation (tumor) |
| ---------------------------------------- | ----------- | ----------- | ------------ | ------------ | ------------------------ |
| INV chr1:25,283,660                      | 8           | 0           | 0            | 0            | −/− ×7                   |
| DEL chr1:227,894,537                     | 2           | 4           | 0            | 0            | +/− ×2                   |
| BND chr3:87,558,390 to chr19:4,512,571   | 4           | 6           | 0            | 0            | −/− ×4                   |
| BND chr8:49,041,532 to chr12:16,754,820  | 5           | 4           | 0            | 0            | −/+ ×5                   |
| INV chr9:83,888,013                      | 15          | 0           | **3**        | 0            | +/+ ×10, −/− ×4          |
| BND chr21:10,452,432 to chr22:10,754,723 | 14          | 0           | 0            | 0            | +/+ ×11, −/− ×3          |

In every screenshot below:
- the top tracks are the support-read BAMs for the tumor, coloured by pair;
- below them are the full ±5 kb tumor (AD2881) and normal (AD2882) BAMs;
- RefSeq genes are at the bottom.

#### INV chr1:25,283,660 to 25,409,849 (PASS in both callers)
![INV chr1](figures/igv_INV_chr1_25283660.png)

**Evidence**
- 8 tumor pairs link the *RSRP1* side to the *RHCE* side, with 0 in the normal.
- The pairs all have the same −/− orientation, which is what one junction of an inversion produces.
- There are no split reads, so the breakpoint is known only to within a few hundred bp.
- The coverage is flat on both sides, as expected for a balanced event at low purity.

**Genes**
- *RSRP1* (arginine/serine-rich protein, spliceosome assembly)
- *RHCE* (Rh blood group antigens)

Neither gene is a known cancer gene.

**Verdict:** probably real, balanced, functionally unremarkable.

#### BND chr8:49,041,532 to chr12:16,754,820 (Manta PASS, Delly LowQual)
![BND chr8-chr12](figures/igv_BND_chr8_chr12.png)

**Evidence**
- 5 pairs plus 4 split reads in the tumor, 0 in the normal.
- The clipped sequence lines up exactly at the chr8 junction.

**Genes:** both ends are intergenic.

**Copy number: this is the most interesting event, see 5.4.**
- The chr12 breakpoint falls exactly on the FACETS boundary where the focal 12p gain starts (chr12:16.75 Mb, present in about 0.30 of cells, i.e. clonal).
- The chr8 breakpoint lies inside the 8q gain (chr8:47.1–49.6 Mb, 4 copies).

**Verdict:** real, copy-number-associated. Probably an **unbalanced translocation** that brought gained 8q material and the 12p amplicon together.

### 5.3 FACETS: purity, ploidy and copy number


| Measure                        | Value                                            |
| ------------------------------ | ------------------------------------------------ |
| **Purity**                     | **0.30** (only 30% of the cells are tumor cells) |
| **Ploidy**                     | **2.1** (near-diploid, no genome doubling)       |
| Genome with copy-number change | 17%                                              |
| Genome with LOH                | practically none                                 |

  

![FACETS hisens](figures/facets_hisens.png)

  

**What the genome plot shows.** The panels are aligned, so an event is real when it shows up at the same position in several of them:
- **Top (depth log-ratio):** the red segment line rises slightly on 3q, 5p, 8q, 9q, 12p and 17p. These regions have more reads than the rest of the genome, i.e. extra copies. The steps are tiny because 70% of the cells are normal and dilute the signal.
- **Second (allele imbalance):** at the same places the two red lines move slightly apart. This means the two parental copies are no longer in balance, so one of them has been gained.
- **Third (integer copy number):** FACETS turns this into whole numbers. Total copy number (black) goes from 2 to 3 in those regions, and to 4 on part of 8q, while the minor allele (red) stays at 1 (2 on 8q). Nothing drops below 1, so no chromosome region has lost a parental copy (no LOH).
- **CF bar:** beige means the change is in all tumor cells, blue means it is in only part of them.

In short: the tumor has gained a few chromosome arms and lost nothing.

  

![FACETS around SV breakpoints](figures/facets_sv_boundaries.png)

  

**What the zoom shows.** Here the blue dashed lines are SV breakpoints.
- **chr12:** the log-ratio (top) and the copy number (bottom) jump up together exactly at the chr8–chr12 breakpoint. The DNA break seen in IGV and the copy-number change found by FACETS fall at the same place, so the break is probably what created the gain.
- **chr9:** the same happens at the start of the 9q gain, 15 kb from a breakpoint found only by Manta.
- **chr8:** the other end of the translocation lies inside the 8q gain, not at its edge.

  

![FACETS clonality](figures/facets_clonality.png)

  
**Clonality.** Each dot is a gain. The dots on the dashed line (17p and the focal 12p gain) are in every tumor cell, so they happened early. All the others are in only about 45–75% of the tumor cells, so they belong to a later subclone. These estimates rest on very small shifts in the log-ratio and should be taken as rough.

---

## 6. Critical assessment: why no meaningful SV was found

After calling, merging and checking by eye, **this analysis does not find any structural variant that could plausibly be driving this cancer.** The few credible events hit no cancer genes, and even the best one is close to the detection limit. Several reasons, partly about the data and partly about the tools, explain this:

1. **The data are not sensitive enough.** With only 30% tumor cells, a heterozygous SV present in every tumor cell is carried by about 15% of the DNA molecules. At ~30–35x coverage that leaves about 5 supporting reads, and only 2–3 for a subclonal event. This is exactly where the callers' thresholds sit (`LowQual`, `MinSomaticScore`). Real events are lost, and the ones that survive are borderline. Detecting SVs reliably in a sample like this would need much higher depth (60–100x) or a purer tumor sample.
2. **The two callers disagree.** Manta reports 48 somatic events, Delly 10, and only 6 overlap. When two tools using similar read evidence agree this little, most calls are near the noise level. Requiring agreement removes almost everything, and accepting a single caller lets artefacts in.
3. **Short reads struggle in repeats.** Several calls sit in repetitive or duplicated DNA (*RHCE*/*RHD*, the chr21–chr22 centromeric regions, *KIF27*). There, a mis-mapped read looks exactly like an SV read. Manta's `MaxDepth` flag catches some of these, but not all. Long-read sequencing would resolve them.
4. **The normal may not be fully normal.** The control is adjacent tissue. If it holds some tumor cells, true somatic SVs get a few reads in the normal and are filtered out as germline (the chr9 inversion has 15 tumor vs 3 normal reads). A blood sample would make a cleaner control.
5. **The cancer is probably not driven by SVs.** The copy-number profile is quiet: mostly whole-arm gains, no losses, no LOH, no genome doubling. Gains of whole arms usually come from chromosomes mis-segregating during cell division, not from rearrangements. The driver is more likely a point mutation or small indel, which this analysis does not look at. SNV/indel calling would be the natural next step.

---

## 7. Conclusion

- The sample has **low purity (30%)** and a **near-diploid, quiet genome**. Its only changes are single-copy gains of 3q, 5p, 8q, 9q, 12p and 17p, some in all tumor cells and some in a subclone.
- **Structural variant calling gave no meaningful result.** The callers agree on very few events. The most convincing one, a chr8–chr12 translocation at the start of a 12p gain, touches no cancer gene.
- Given the low purity, the modest depth and the possibly contaminated normal, small or subclonal SVs could not have been detected even if present. The copy-number profile suggests that this tumor is not driven by structural rearrangements.