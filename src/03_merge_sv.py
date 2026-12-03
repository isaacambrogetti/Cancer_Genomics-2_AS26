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

FLIP = {"3to5": "5to3", "5to3": "3to5", "3to3": "3to3", "5to5": "5to5", "NtoN": "NtoN"}
CT_OF_TYPE = {"DEL": "3to5", "DUP": "5to3", "INS": "NtoN"}

# Manta BND ALT bracket notation -> connection type seen from the record's own breakend
BND_RE = [
    (re.compile(r"^[A-Za-z]+\[(.+):(\d+)\[$"), "3to5"),  # t[p[
    (re.compile(r"^[A-Za-z]+\](.+):(\d+)\]$"), "3to3"),  # t]p]
    (re.compile(r"^\](.+):(\d+)\][A-Za-z]+$"), "5to3"),  # ]p]t
    (re.compile(r"^\[(.+):(\d+)\[[A-Za-z]+$"), "5to5"),  # [p[t
]


def parse_bnd_alt(alt):
    for rx, ct in BND_RE:
        m = rx.match(alt)
        if m:
            return m.group(1), int(m.group(2)), ct
    raise ValueError(f"unparsable BND ALT: {alt}")


def read_vcf(lines):
    """Return (contig header lines, records) from VCF text lines."""
    contigs, recs = [], []
    for line in lines:
        if line.startswith("##contig"):
            contigs.append(line.rstrip("\n"))
        elif not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
            recs.append(dict(chrom=f[0], pos=int(f[1]), id=f[2], alt=f[4], filter=f[6], info=info))
    return contigs, recs


def order(c1, p1, c2, p2, ct, rank):
    """Lower breakend first; flip the orientation if the breakends are swapped."""
    if (rank.get(c2, 1e9), p2) < (rank.get(c1, 1e9), p1):
        return c2, p2, c1, p1, FLIP[ct]
    return c1, p1, c2, p2, ct


def to_event(r, rank, tool):
    info, svtype = r["info"], r["info"]["SVTYPE"]
    if svtype != "BND":
        c1, p1, c2, p2 = r["chrom"], r["pos"], r["chrom"], int(info["END"])
        ct = info.get("CT") or CT_OF_TYPE.get(svtype, "NtoN")
    elif tool == "Manta":
        c2, p2, ct = parse_bnd_alt(r["alt"])
        c1, p1, c2, p2, ct = order(r["chrom"], r["pos"], c2, p2, ct, rank)
    else:  # Delly BND: partner in CHR2/POS2
        c1, p1, c2, p2, ct = order(r["chrom"], r["pos"], info["CHR2"], int(info["POS2"]), info["CT"], rank)
    return dict(chrom1=c1, pos1=p1, chrom2=c2, pos2=p2, ct=ct, svtype=svtype,
                **{f"{tool.lower()}_filter": r["filter"].replace(";", ",")})


def manta_events(path, rank):
    with gzip.open(path, "rt") as fh:
        _, recs = read_vcf(fh)
    seen, events = set(), []
    for r in recs:
        if r["id"] in seen:
            continue
        seen.update([r["id"], r["info"].get("MATEID")])  # skip the BND mate record
        events.append(to_event(r, rank, "Manta"))
    return events


def delly_events(path, rank, container):
    cmd = ["apptainer", "exec", "--bind", "/data", container, "bcftools", "view", path]
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    _, recs = read_vcf(out.splitlines())
    return [to_event(r, rank, "Delly") for r in recs]


def same_event(m, d, tol):
    return (m["chrom1"] == d["chrom1"] and m["chrom2"] == d["chrom2"]
            and abs(m["pos1"] - d["pos1"]) <= tol and abs(m["pos2"] - d["pos2"]) <= tol
            and (m["ct"] == d["ct"] or "NtoN" in (m["ct"], d["ct"])))


def merge(manta, delly, tol):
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
            fh.write("\t".join(str(e.get(c, "NA")) for c in cols) + "\n")


def bnd_alt(e):
    """VCF breakend notation for the junction seen from breakpoint 1."""
    p = f"{e['chrom2']}:{e['pos2']}"
    return {"3to5": f"N[{p}[", "3to3": f"N]{p}]", "5to3": f"]{p}]N", "5to5": f"[{p}[N"}[e["ct"]]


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
            mf, df = e.get("manta_filter", "NA"), e.get("delly_filter", "NA")
            filt = "PASS" if "PASS" in (mf, df) else ";".join(f for f in (mf, df) if f != "NA")
            info = f"SVTYPE={e['svtype']}"
            if e["svtype"] == "BND":
                alt = bnd_alt(e)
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

    with gzip.open(a.manta, "rt") as fh:
        contigs, _ = read_vcf(fh)
    rank = {re.search(r"ID=([^,>]+)", c).group(1): i for i, c in enumerate(contigs)}

    manta = manta_events(a.manta, rank)
    delly = delly_events(a.delly, rank, a.container)
    events = merge(manta, delly, a.tol)
    events.sort(key=lambda e: (rank.get(e["chrom1"], 1e9), e["pos1"], e["pos2"]))

    passed = [e for e in events if "PASS" in (e.get("manta_filter"), e.get("delly_filter"))]

    os.makedirs(a.outdir, exist_ok=True)
    out = os.path.join(a.outdir, "somatic_SV_merged")
    write_tsv(events, out + ".tsv")
    write_tsv(passed, out + "_pass.tsv")
    write_vcf(passed, contigs, out + "_pass.vcf")

    both = sum("manta_filter" in e and "delly_filter" in e for e in events)
    print(f"Manta: {len(manta)}  Delly: {len(delly)}  merged: {len(events)}  in both: {both}  passed: {len(passed)}")
    print(f"wrote {out}.tsv, {out}_pass.tsv, {out}_pass.vcf")


if __name__ == "__main__":
    main()
