#!/usr/bin/env python3
"""Recalculate MCC after excluding MILs in specified abnormal regions."""
import argparse
from collections import defaultdict
from pathlib import Path
from _analysis_common import rows, write_tsv, predict, get_model
from _common import read_loci, totals, chrom


def read_manifest(path):
    path = Path(path).resolve()
    r = list(rows(path))
    if not r or len({x["sample_id"] for x in r}) != len(r):
        raise ValueError("Require one locus table per unique sample_id")
    return {x["sample_id"]: list(read_loci(path.parent/x["loci_tsv"])) for x in r}


def exclude(args):
    samples = read_manifest(args.manifest)
    regions = defaultdict(list)
    for r in rows(args.regions):
        sid = r["sample_id"]
        if sid not in samples:
            raise ValueError(f"Unknown sample: {sid}")
        c = chrom(r["chrom"])
        start,end = r.get("start",""),r.get("end","")
        if bool(start) != bool(end):
            raise ValueError("Supply both start and end or leave both empty")
        start,end = (int(start),int(end)) if start else (None,None)
        if start is not None and not 1 <= start <= end:
            raise ValueError("Expected 1-based inclusive interval")
        regions[sid].append((c,start,end))
    if set(samples) != set(regions):
        raise ValueError("Every sample in manifest needs an abnormal region")
    model = get_model(args.model)
    result, excluded = [], []
    for sid,loci in samples.items():
        if len({k for k,_,_ in loci}) != len(loci):
            raise ValueError(f"Duplicate loci in {sid}")
        keep, omit = [], []
        for locus in loci:
            (c,p,ref,alt),r,a = locus
            hit = any(c == ch and (s is None or s <= p <= e) for ch,s,e in regions[sid])
            (omit if hit else keep).append(locus)
            if hit:
                excluded.append(dict(sample_id=sid,chrom=c,pos=p,ref=ref,alt=alt,ref_count=r,alt_count=a))
        r0,a0,b0 = totals(loci)
        r1,a1,b1 = totals(keep)
        m0,m1 = predict(b0,model),predict(b1,model)
        result.append(dict(sample_id=sid,MIL_before=len(loci),MIL_excluded=len(omit),MIL_after=len(keep),
                           REF_before=r0,ALT_before=a0,REF_after=r1,ALT_after=a1,
                           B_before=b0,B_after=b1,Delta_B=b1-b0 if b0 is not None and b1 is not None else None,MCC_before_pct=m0,MCC_after_pct=m1,
                           Delta_MCC_pp=m1-m0 if m0 is not None and m1 is not None else None))
    out = Path(args.out)
    out.mkdir(parents=True,exist_ok=False)
    write_tsv(out/"regional_exclusion.tsv",result,list(result[0]))
    write_tsv(out/"excluded_MILs.tsv",excluded,
              ["sample_id","chrom","pos","ref","alt","ref_count","alt_count"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--regions", required=True)
    parser.add_argument("--model", help="Calibration JSON; default fixed AF010")
    parser.add_argument("--out", required=True)
    exclude(parser.parse_args())


if __name__ == "__main__":
    main()
