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
# Swapping the two breakpoints swaps the two numbers.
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
