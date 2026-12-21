#!/usr/bin/env python3
"""Calculate pooled B values from retained maternal-informative loci."""
import argparse
from pathlib import Path
from _common import rows, write_tsv, read_loci, totals

def calculate(index, output):
    index = Path(index).resolve()
    result = []
    seen = set()
    for entry in rows(index):
        sid = entry["sample_id"]
        if sid in seen:
            raise ValueError(f"Duplicate sample ID: {sid}")
        seen.add(sid)
        loci = list(read_loci(index.parent / entry["loci_tsv"]))
        if len(loci) != int(entry["retained_MILs"]):
            raise ValueError(f"MIL count does not match index: {sid}")
        ref, alt, b = totals(loci)
        result.append(dict(
            sample_id=sid, pair=entry["pair"], MCC_pct=entry.get("MCC_pct", ""),
            retained_MILs=len(loci), ref_sum=ref, alt_sum=alt,
            B_value=b, status="OK" if b is not None else "NO_MIL_DEPTH"))
    if not result:
        raise ValueError("No samples in MIL index")
    write_tsv(output, result, list(result[0]))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    calculate(a.index, a.out)

if __name__ == "__main__":
    main()
