#!/usr/bin/env python3
"""Construct a population AF exclusion list from assembly-matched VCFs."""
import argparse
import json
import os
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from _common import open_text, key, info_dict

def build_blacklist(inputs, output, threshold, field="AF"):
    """Union SNV allele-specific AF > threshold; equality is retained.
    Inputs must already be on the target assembly; this function is not a
    liftover or AF imputation.
    """
    if not 0 <= threshold <= 1:
        raise ValueError("AF threshold must be a fraction in [0,1]")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with tempfile.TemporaryDirectory(dir=output.parent) as d:
        temp = Path(d) / "keys.tsv"
        with temp.open("w") as w:
            for path in inputs:
                with open_text(path) as f:
                    for line in f:
                        if line.startswith("#"):
                            continue
                        counts["records"] += 1
                        x = line.rstrip("\r\n").split("\t")
                        if len(x) < 8:
                            counts["malformed"] += 1
                            continue
                        af = info_dict(x[7]).get(field)
                        if af is None:
                            counts["missing_AF"] += 1
                            continue
                        alts, afs = x[4].split(","), af.split(",")
                        if len(alts) != len(afs):
                            counts["AF_ALT_mismatch"] += 1
                            continue
                        for a, b in zip(alts, afs):
                            try:
                                val = float(b)
                            except ValueError:
                                counts["invalid_AF"] += 1
                                continue
                            if not 0 <= val <= 1:
                                counts["invalid_AF"] += 1
                                continue
                            ref, alt = x[3].upper(), a.upper()
                            if val > threshold and len(ref) == len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                                w.write("\t".join(map(str, key(x[0], x[1], ref, alt))) + "\n")
                                counts["written"] += 1
        with output.open("w") as f:
            subprocess.run(["sort", "-u", "-T", d, str(temp)], stdout=f, check=True,
                           env={**os.environ, "LC_ALL": "C"})
    with output.open() as f:
        counts["union_unique"] = sum(1 for _ in f)
    return dict(counts)



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vcf", nargs="+", required=True)
    p.add_argument("--af", type=float, default=0.10)
    p.add_argument("--field", default="AF")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    print(json.dumps(build_blacklist(a.vcf, a.out, a.af, a.field), indent=2))

if __name__ == "__main__":
    main()
