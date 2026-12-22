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

Both run in tumor/normal mode: an SV counts as somatic only if it has support in the tumor and none (or almost none) in the normal.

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

**Why it is done like this**
- `delly sr` is the short-read caller of recent Delly versions (it used to be called `delly call`). Tumor and normal are called together, so each SV is genotyped in both samples. That is what lets the next step decide whether it is somatic.
- `delly filter -f somatic` keeps calls with support in the tumor and none in the control. `samples.tsv` says which sample is which.
- No exclude file (`-x`) was given. Delly offers one that masks centromeres, telomeres and other repeat-rich regions. Without it, some calls fall in those regions (see the chr21–chr22 artefact in 3.6); they are removed by inspection instead.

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

Delly's somatic filter is much stricter than Manta's.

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
The course provided the SNP read counts (`/data/courses/cancergenomics/2026/facets/AD2881__AD2882.snp_pileup.gz`, made with `snp-pileup` at common SNP positions). The file is named tumor first, but FACETS assumes that column 1 is the normal and column 2 the tumor, so I checked the column order before running.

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
- **`--seed 100`.** FACETS samples SNPs at random (one per 250 bp window, `snp_nbhd`), so a fixed seed makes the result reproducible.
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

The 11 events that PASS in only one tool and were not called by the other:

| Event | Size | Caller |
|---|---|---|
| BND chr1:30,680,250 to chr9:129,514,661 | | Manta |
| DUP chr1:56,719,767 | 87 bp | Manta |
| DEL chr2:60,558,713 | 55 bp | Manta |
| DEL chr2:117,982,086 | 112 bp | Delly |
| DUP chr2:240,037,850 | 54 bp | Manta |
| BND chr7:92,552,093 to chr16:64,162,393 | | Manta |
| BND chr9:42,001 to chr12_GL877875v1_alt | | Manta |
| BND chr9:65,285,735 to chr9:65,735,690 | | Manta |
| DEL chr9:109,523,765 | 641 bp | Delly |
| DEL chr18:75,858,051 | 326 bp | Delly |
| BND chr21:9,246,344 to chr4_GL000008v2_random | | Delly |

### 5.2 Reads supporting the SVs and IGV

| Event | Tumor pairs | Tumor split | Normal pairs | Normal split | Pair orientation (tumor) |
|---|---|---|---|---|---|
| INV chr1:25,283,660 | 8 | 0 | 0 | 0 | −/− ×7 |
| DEL chr1:227,894,537 | 2 | 4 | 0 | 0 | +/− ×2 |
| BND chr3:87,558,390 to chr19:4,512,571 | 4 | 6 | 0 | 0 | −/− ×4 |
| BND chr8:49,041,532 to chr12:16,754,820 | 5 | 4 | 0 | 0 | −/+ ×5 |
| INV chr9:83,888,013 | 15 | 0 | **3** | 0 | +/+ ×10, −/− ×4 |
| BND chr21:10,452,432 to chr22:10,754,723 | 14 | 0 | 0 | 0 | +/+ ×11, −/− ×3 |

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

**Caution:** *RHCE* sits next to its paralog *RHD* in an inverted segmental duplication. Reads in this region can map to the wrong copy, and that mismapping can look like an inversion. Clean absence in the normal argues for a real somatic event. A fully confirmed inversion would also show the reciprocal junction, with +/+ pairs; only −/− pairs are seen here.

**Verdict:** probable real, balanced, functionally unremarkable.

#### BND chr3:87,558,390 to chr19:4,512,571 (Manta PASS, Delly LowQual)
![BND chr3-chr19](figures/igv_BND_chr3_chr19.png)

**Evidence**
- 4 pairs plus 6 split reads in the tumor, 0 in the normal.
- The soft-clipped parts of the split reads (multicoloured blocks) all stop at the same base on both chromosomes. This is the strongest read-level evidence of all six events.

**Genes:** the chr19 end lies in *PLIN4* (perilipin 4, a lipid-droplet coat protein). The chr3 end is intergenic.

**Copy number:** FACETS puts a segment boundary at chr3:87,558,600, about 200 bp from the breakpoint, but both sides are diploid. There is no copy-number change.

**Verdict:** real somatic translocation (Delly's LowQual is a low-read-count call). Probably a passenger.

#### BND chr8:49,041,532 to chr12:16,754,820 (Manta PASS, Delly LowQual): the key finding
![BND chr8-chr12](figures/igv_BND_chr8_chr12.png)

**Evidence**
- 5 pairs plus 4 split reads in the tumor, 0 in the normal.
- The clipped sequence lines up exactly at the chr8 junction.

**Genes:** both ends are intergenic.

**Copy number: this is the most interesting event, see 5.4.**
- The chr12 breakpoint falls exactly on the FACETS boundary where the focal 12p gain starts (chr12:16.75 Mb, present in about 0.30 of cells, i.e. clonal).
- The chr8 breakpoint lies inside the 8q gain (chr8:47.1–49.6 Mb, 4 copies).

**Verdict:** real, copy-number-associated. Probably an **unbalanced translocation** that brought gained 8q material and the 12p amplicon together.

#### DEL chr1:227,894,537 to 227,990,144 (Manta MaxDepth, Delly PASS)
![DEL chr1](figures/igv_DEL_chr1_227894537.png)

**Evidence**
- 2 pairs plus 4 split reads in the tumor.
- But the normal BAM also contains a read soft-clipped at the same position.
- Tumor coverage shows no drop. A 96 kb heterozygous deletion at purity 0.3 would lower coverage by only about 15%, so this is not strong evidence either way.
- FACETS calls the region diploid. Manta flagged it for excess depth.

**Verdict:** weak; possibly an artefact or a germline/low-level event. Not worth following up.

#### INV chr9:83,888,013 to 85,841,926 (Manta MinSomaticScore, Delly PASS)
![INV chr9](figures/igv_INV_chr9_83888013.png)

**Evidence**
- This has the most support of any event: 15 pairs in the tumor, in both +/+ and −/−, so both junctions of a real inversion are present.
- **It also has 3 supporting pairs in the normal.** That is exactly why Manta gave it a low somatic score.
- The *LOC389765* side is full of mismatches in both samples, which points to a repetitive or paralogous region.

**Genes:** *KIF27* (kinesin) and the *LOC389765* pseudogene.

There are two explanations:
- a germline (or mosaic) polymorphic inversion, or
- a somatic inversion that also shows up in the adjacent normal because tumor cells contaminate it.

The tumor/normal read ratio (15 vs 3, about 5:1) at similar depth leans towards the second. A germline heterozygous inversion would give about 1:1.

**Verdict:** unresolved. Worth discussing as a possible sign of tumor-in-normal contamination.

#### BND chr21:10,452,432 to chr22:10,754,723 (Manta MaxDepth, Delly PASS)
![BND chr21-chr22](figures/igv_BND_chr21_chr22.png)

**Evidence**
- 14 pairs, 0 split reads.
- Both ends are pericentromeric, next to the acrocentric centromeres of chr21 and chr22, in *BAGE2* pseudogene and satellite sequence.
- The mates on chr22 are drawn translucent, which in IGV means low mapping quality.
- Manta flagged it for excess depth, typical of collapsed repeats.

**Verdict:** mapping artefact between the near-identical acrocentric short-arm regions. Delly's exclude file (see 1.2) would have masked it.

### 5.3 FACETS global fit

| Measure | Value |
|---|---|
| **Purity** | **0.30** |
| **Ploidy** | **2.1** |
| Genome doubled | no |
| Fraction of genome with copy-number change | 0.17 |
| Fraction with LOH | 0.0003 |
| Alternative fits | none (`diplogr_flag = FALSE`, `n_alternative_diplogr = 0`) |

![FACETS hisens](figures/facets_hisens.png)

How to read the plot:
- **Panel 1, copy-number log-ratio** (tumor/normal depth): gains show only as small upward steps on 3q, 5p, 8q, 9q, 12p and 17p. With 70% normal cells diluting the tumor, a one-copy gain moves the log-ratio by only about +0.1.
- **Panel 2, allelic log-odds-ratio:** the two lines stay close together almost everywhere, which means no LOH.
- **Panels 3–4, integer copy number:** black is total copy number, red is the minor allele.
- **The CF bars** show the fraction of cells carrying each event. Beige means clonal, i.e. at the purity value; blue means subclonal.

The coarse-pass plot is `figures/facets_purity.png`.

### 5.4 SV breakpoints on copy-number boundaries

![FACETS around SV breakpoints](figures/facets_sv_boundaries.png)

- **chr12 (right):** the log-ratio jumps exactly at the chr8–chr12 translocation breakpoint (16.75 Mb). From there the copy number forms a staircase: 5 copies for 0.5 Mb, 4 copies to 18.6 Mb, 3 copies to 34.3 Mb, then back to 2. The minor allele stays at 1, so all the extra copies come from one parental chromosome. A translocation that starts exactly where the gain starts is the expected signature of an **unbalanced translocation**: the derivative chromosome carries extra 12p material joined to chr8.
- **chr8 (left):** the chr8 end of the same translocation (49.04 Mb) lies inside the 4-copy (4/2) part of 8q, in a piece with a higher cell fraction (47.1–49.6 Mb, 0.23) than the rest of 8q (0.15–0.19).
- **chr9 (middle):** the Manta-only BND at 65.29 Mb sits 15 kb from the start of the 9q gain (65.27 Mb), so it is probably the break that produced it. The copy-number change supports a call that only one caller found.

Read evidence (IGV) and copy number (FACETS) are measured from different data, so when both point at the same position they confirm each other.

### 5.5 Clonality: how many tumor cell populations?

![FACETS clonality](figures/facets_clonality.png)

Each dot is a copy-number gain. The bottom axis is the cell fraction FACETS estimates (share of *all* cells in the sample); the top axis divides it by the purity to give the share of *tumor* cells.
- **Clonal (red, at the purity line):** the 17p gain and the focal 12p gain are in every tumor cell, so they arose before the last common ancestor of the tumor (the "trunk").
- **Subclonal (blue, 45–75% of tumor cells):** all the other gains (3q, 5p, 8p, 8q, 9q, rest of 12p) are only in part of the tumor. The tumor is therefore **heterogeneous**: at least two cell populations, a founder clone and a subclone that grew out of it.
- The subclonal dots are not all at the same level: 8q (distal) and 9q sit at about 65%, 3q, 5p and 12p at about 45–50%. This may be noise in the fit (each gain moves the log-ratio by only ~0.1 at this purity), or a nested structure in which an 8q/9q subclone later gave rise to a 3q/5p/12p sub-subclone. Copy number alone cannot tell these apart; SNV allele fractions could.

### 5.6 Copy-number changes

The fraction of cells is a share of the whole sample, so its maximum is the purity (0.30). Dividing by 0.30 gives the share of tumor cells.

| Region | Copies (total / minor) | Fraction of cells | Share of tumor cells | Genes of interest in the segment |
|---|---|---|---|---|
| 17p (0.32–21.85 Mb) | 3 / 1 | 0.30 | about 100%, **clonal** | *TP53*, *MAP2K4*, *NCOR1*, *FLCN* |
| 12p focal (16.75–18.62 Mb) | 5 → 4 / 1 | 0.30 | about 100%, **clonal** | *PIK3C2G*, *RERGL* |
| 8q (47.1–83.8 Mb) | 4 / 2 | 0.15–0.23 | 50–75% | *PRKDC*, *MCM4*, *SNAI2*, *SOX17*, *NCOA2* |
| 8q (84.6–141.3 Mb) | 3 / 1 | 0.19 | about 65% | *MYC*, *RAD21*, *NBN* |
| 8p focal (24.0–25.7 Mb) | 3 / 1 | 0.14 | about 45% | |
| 9q (65.3–133.0 Mb) | 3 / 1 | 0.19 | about 65% | *PTCH1*, *FANCC*, *KLF4* |
| 3q (136.4 Mb to qter) | 3 / 1 | 0.15 | about 50% | *PIK3CA*, *ATR* |
| 5p (pter–45.9 Mb) | 3 / 1 | 0.14 | about 45% | *TERT*, *SDHA* |
| 12p (18.65–34.3 Mb) | 3 / 1 | 0.14 | about 45% | *KRAS*, *RECQL*, *LDHB* |
| 17p tel (0.15–0.32 Mb) | 1 / 0 | 0.22 | about 70% | (tiny, 170 kb) |

No deletion, homozygous deletion or LOH of any known tumor suppressor gene was found: *CDKN2A*, *STK11* and *ETV6* are all 2/1.

### 5.7 Checks on the calls
- **Is 17p copy-neutral LOH (arm-level file) or a gain without LOH (fine segments)?** The two FACETS outputs disagree, so I measured how far tumor allele fractions move from 50% at SNPs heterozygous in the normal.
  - 17p: mean |BAF − 0.5| = 0.095
  - diploid 12q: 0.068
  - expected for a gain without LOH (3 copies, 1 minor, purity 0.3): about 0.065 above baseline noise
  - expected for LOH: about 0.20

  So the gain without LOH is the better fit: **TP53 is gained but not lost.**
  - 17q, which is diploid, is also slightly raised (0.087), so chr17 may carry some extra low-level imbalance.
- **Does the focal 12p gain look real in the allele fractions?** Yes. Its |BAF − 0.5| is 0.134, twice the diploid baseline, which fits 4 copies with 1 minor allele.
- **Does the 8q 4-copy segment look balanced?** Yes. It sits at 0.066, the baseline, which fits 4 copies with 2 minor alleles.
- **chrX** alternates between calls of "1 copy lost" and "indeterminate". This is a known weakness of FACETS on chrX and I don't interpret it. Small single-copy "losses" next to centromeres (chr1 pericentromeric heterochromatin, chr2, chr3, chr15) and on acrocentric short arms are also artefacts of repetitive sequence.

### 5.8 SVs that land on copy-number boundaries

I compared every merged SV breakpoint with every FACETS segment boundary where copy number changes:

| SV | Filters | Nearest copy-number boundary | Distance |
|---|---|---|---|
| BND chr8:49,041,532 to chr12:16,754,820 | Manta PASS / Delly LowQual | chr12: diploid → 5/1 then 4/1 gain, fraction of cells 0.30 | 0 (falls in the SNP gap at the boundary) |
| BND chr9:65,285,735 to chr9:65,735,690 | Manta PASS only | chr9: diploid → 3/1 gain, fraction of cells 0.19 | 15 kb |

These are the two SVs with independent support: copy number confirms the read evidence.

---

## 6. Which SVs to look at beyond the intersection of the two callers

Requiring a variant in both Manta and Delly leaves 1 event. That filter is too strict for this sample for three reasons, all from the FACETS fit:

1. **Low purity means few supporting reads.** At purity 0.30, a clonal heterozygous SV in a diploid region has a variant allele fraction of about 0.15. At 30–35x coverage that is about 5 supporting reads. A subclonal event (45–65% of tumor cells) gets only 2–3.
   - This is just where Delly's `LowQual` (too few reads for a confident genotype) and Manta's `MinSomaticScore` cut off.
   - Two of the three best-supported real events (chr3–chr19 and chr8–chr12) fail one caller for this reason alone.
   - **So accept PASS in either caller, then validate with reads and copy number.**

2. **The genome is near-diploid, with gains and almost no losses or LOH.** The SVs to expect are those that **create copy-number gains**:
   - **tandem duplications (DUP)**
   - **unbalanced translocations or BNDs at gain boundaries**

   Deletions should be rare, and FACETS sees no heterozygous loss outside a 170 kb telomeric piece of 17p. Inversions and balanced translocations leave no copy-number trace, so they rest on read evidence alone.

   **Copy-number boundaries are therefore the best guide.** Each boundary in the table below needs a DNA break, so an SV should be found there.

   | Boundary | Copy-number change | SV found in somatic calls? |
   |---|---|---|
   | chr12:16.75 Mb | diploid → 5/1, fraction of cells 0.30 | **yes**: chr8–chr12 BND |
   | chr12:17.27 Mb | 5 → 4 copies | — |
   | chr12:18.62 Mb | 4 → 3 copies | — |
   | chr12:34.33 Mb | 3 copies → diploid | — |
   | chr8:24.04 Mb | gain start | — |
   | chr8:25.69 Mb | gain end | — |
   | chr8:45.9–47.1 Mb | 8q gain start | — |
   | chr8:83.77 Mb | step inside the 8q gain | — |
   | chr8:84.63 Mb | step inside the 8q gain | — |
   | chr8:141.29 Mb | gain end | — |
   | chr9:65.27 Mb | 9q gain start | **yes**: Manta-only BND 65,285,735 |
   | chr9:133.01 Mb | gain end | — |
   | chr3:136.40 Mb | 3q gain start | — |
   | chr5:45.90 Mb | 5p gain end, near the centromere: possibly a whole-arm event or isochromosome | — |
   | chr17:0.32 Mb | 17p gain start | — |
   | chr17:21.85 Mb | 17p gain end, near the centromere | — |

   For the boundaries with no somatic call, search the unfiltered candidate sets (Manta `candidateSV.vcf.gz`, Delly `delly_raw.bcf`) within about 50–100 kb, which is the resolution of the segment ends. A candidate there that is missing from the normal is a real somatic event the somatic filters removed for low read count.

3. **The normal is adjacent tissue and may contain tumor cells.** If some tumor cells are in the normal, true somatic SVs get a few reads in the normal and are filtered as germline: Manta `MinSomaticScore`, Delly's somatic filter. The chr9 inversion (15 tumor reads vs 3 normal reads) may be such a case.
   - Read support in the normal well below that in the tumor (≤ 1:4) is not a reason to drop a call; it is a reason to look closer.
   - The same contamination makes FACETS underestimate purity and cellular fractions slightly.

**What to deprioritise:** calls whose only filter is `MaxDepth`, or that sit next to centromeres, satellites or alt/random contigs. These are collapsed-repeat artefacts: chr21–chr22, chr9:42,001 to chr12_alt, chr21 to chr4_random. Also deprioritise DUP/DEL calls under about 100 bp: chr1 87 bp DUP, chr2 55 bp DEL, chr2 54 bp DUP. These are indel-sized and better handled by a small-variant caller.

**Practical next step:** run `src/05_support_reads.sh` on all 17 events that PASS in either caller, not just the 6 detected by both, and add the boundary candidates from point 2. Then rank events by:
1. split + pair reads in the tumor;
2. reads in the normal (0, or much lower than the tumor);
3. whether a breakpoint coincides with a copy-number boundary.

---

## 7. Conclusion: the story

**The sample.**
- Only about **30% of the cells in the tumor sample are cancer cells.** The remaining 70% is normal tissue that dilutes every somatic signal.
- The adjacent "normal" probably contains a few tumor cells as well, so even 30% may be an underestimate.

**The genome.**
- The tumor is **near-diploid (ploidy about 2.1) with no whole-genome doubling.**
- Only 17% of the genome has changed copy number, and loss of heterozygosity is practically absent.
- Rearrangements are few: out of more than 200,000 raw candidates, about 15 credible somatic SVs remain, and IGV clearly confirms 3 of them.

This is a **quiet, low-instability genome**. It shows no sign of the chromothripsis, widespread LOH or genome doubling typical of advanced, TP53-driven carcinomas.

**The trunk (events in every tumor cell).** Two changes have a cellular fraction equal to the purity, so every cancer cell carries them and they are probably early:
1. **A gain of 17p** (3 copies, both parental alleles kept). It includes *TP53*, but *TP53* is **gained, not lost**. If *TP53* is mutated in this tumor, the classic "mutation + LOH" route did not happen. This is worth checking with SNV calling.
2. **A focal 4–5-copy gain at chr12:16.75–18.6 Mb**, whose start coincides exactly with the **chr8:49.0 Mb to chr12:16.75 Mb translocation**. The read evidence (5 pairs + 4 split reads, none in the normal) and the copy-number evidence are independent, so this is the best-supported rearrangement in the dataset. It is most likely an unbalanced translocation that created a small 12p amplicon, possibly attached to the gained 8q material. No well-known oncogene sits in the gained core; *PIK3C2G* is the only protein-coding gene in it. So it may be an early structural scar rather than a driver.

**The branch (a subclone).** A second group of gains is present in about 45–65% of tumor cells (cellular fraction 0.14–0.19):
- **8q**, including *MYC*, with a 4-copy piece next to the centromere
- **9q**
- **3q**, including *PIK3CA*
- **5p**, including *TERT*
- the rest of **12p**, including *KRAS*

These events share similar fractions, so they probably arose in one expanding subclone that grew out of the founder clone (possibly in two steps, 8q/9q first, see 5.5). They are mostly whole-arm or near-whole-arm gains. That suggests mis-segregation during cell division (chromosomal instability), not repeated breaks. The Manta-only BND at chr9:65.29 Mb, 15 kb from the 9q gain boundary, may be the break that produced the 9q gain.

The gained genes are textbook carcinoma oncogenes (*MYC*, *PIK3CA*, *TERT*, *KRAS*). Gains of 3q, 5p and 8q are among the most recurrent arm-level events across carcinomas, so this subclone is probably the more aggressive population. Each gain is only one extra copy in some of the cells, however, so the dosage effect is modest.

**The other rearrangements** do not change copy number:
- the chr1 *RSRP1*–*RHCE* inversion
- the chr3–chr19 translocation into *PLIN4*

They look real but hit no cancer genes. They are best read as passengers.

The chr9 inversion near *KIF27* is the open question. Its reads in the normal are consistent with tumor cells in the adjacent tissue, which matters for how the whole somatic filtering should be read.

**In one sentence:** a low-purity, near-diploid tumor whose founder clone carries a 17p gain and a translocation-linked focal 12p gain, with a later subclone (about half of the tumor cells) gaining 3q, 5p, 8q, 9q and 12p, where *MYC*, *PIK3CA*, *TERT* and *KRAS* sit, while structural rearrangements stay few and mostly neutral.

### Limitations
- **Low purity (0.30):** subclonal events below about 0.10 cellular fraction, and small heterozygous deletions, are below detection.
- **Tumor-in-normal contamination** biases purity and cellular fractions downward and can hide somatic SVs.
- **The SV set is small and heavily filtered.** Only events detected by both callers were checked at read level.
- **No Delly exclude file** was used, so some repeat-region artefacts had to be removed by inspection.
- **chrX copy number was not interpreted.**
- **Gene annotation of breakpoints** comes from IGV RefSeq tracks, not from a systematic annotation tool.
- **The two-subclone picture rests on copy number alone.** Confirming it needs SNV allele fractions, e.g. PyClone or FACETS CCF on somatic SNVs.
