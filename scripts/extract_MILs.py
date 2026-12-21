#!/usr/bin/env python3
"""Intersect probes, filter paired VCFs and extract AF-filtered MILs."""
import argparse
import re
import sys
import math
import subprocess
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from _common import open_text, rows, write_tsv, chrom, key, info_dict, LOCUS_FIELDS

def blacklist(path, expected=None):
    if not path:
        if expected is not None:
            raise ValueError("Expected count requires a blacklist")
        return set()
    result = set()
    with open_text(path) as f:
        for line in f:
            if not line.strip():
                continue
            c, p, ref, alt = line.rstrip("\r\n").split("\t")
            result.add(key(c, p, ref, alt))
    if expected is not None and len(result) != expected:
        raise ValueError(f"Blacklist has {len(result)} keys; expected {expected}")
    print(f"Blacklist: {len(result)} unique keys", file=sys.stderr)
    return result


def read_vcf(path):
    """Keep all quality-filtered records, including repeated variant keys."""
    result = defaultdict(list)
    counts = Counter()
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                if line.startswith("#CHROM") and len(line.rstrip().split("\t")) != 10:
                    raise ValueError(f"Use a single-sample VCF: {path}")
                continue
            if not line.strip():
                continue
            counts["records"] += 1
            x = line.rstrip("\r\n").split("\t")
            if len(x) != 10:
                raise ValueError(f"Expected ten VCF columns: {path}")
            if x[6] != "PASS":
                continue
            try:
                qual = float(x[5])
            except ValueError:
                continue
            if not math.isfinite(qual) or qual < 500:
                continue
            inf = info_dict(x[7])
            dp = inf.get("DP", "")
            snv = inf.get("set") == "snv"
            if not str(dp).isdigit() or int(dp) < 50:
                continue
            if not snv:
                continue
            if chrom(x[0]) == "MT":
                continue
            fmt = dict(zip(x[8].split(":"), x[9].split(":")))
            gt = fmt.get("GT", "")
            ad = fmt.get("AD", "").split(",")
            try:
                ref, alt = float(ad[0]), float(ad[1])
                valid_ad = all(math.isfinite(v) and v >= 0 for v in (ref, alt))
            except (ValueError, IndexError):
                valid_ad = False
                ref = alt = None
            if not valid_ad or ref + alt <= 0:
                continue
            if not gt:
                continue
            k = key(x[0], x[1], x[3], x[4])
            counts["valid"] += 1
            if k in result:
                counts["duplicates"] += 1
            result[k].append((gt, ref, alt))
    return result, counts


def case2(child, mother):
    """Return (key, offspring REF count, offspring ALT count) for MILs."""
    result = []
    for k in sorted(child.keys() & mother.keys()):
        cs, ms = child[k], mother[k]
        # Retain all qualifying matches (including repeated variant keys),
        # as in the original calibration inner join.
        for m in ms:
            if m[0] == "1/1":
                for c in cs:
                    if c[0] == "0/1":
                        result.append((k, c[1], c[2]))
    return result


def overlap_file(vcf, bed, out):
    # Reproduce the original bedtools invocation (including BED overlap duplicates).
    with open(out, "w") as f:
        subprocess.run(["bedtools", "intersect", "-header", "-a", str(vcf), "-b", str(bed)],
                       stdout=f, check=True)



def extract(args):
    banned = blacklist(args.blacklist, args.expected_blacklist)
    manifest = Path(args.manifest).resolve()
    entries = list(rows(manifest))
    ids = [r["sample_id"] for r in entries]
    if not entries or len(ids) != len(set(ids)) or any(
        not re.fullmatch(r"[A-Za-z0-9_.-]+", x) or x in (".", "..") for x in ids
    ):
        raise ValueError("Manifest requires unique, safe, nonempty sample_id values")
    for r in entries:
        for name in ("child_vcf", "mother_vcf"):
            if not r.get(name) or not (manifest.parent / r[name]).is_file():
                raise ValueError(f"Missing {name} for {r['sample_id']}")
    if args.bed and not Path(args.bed).is_file():
        raise ValueError("Probe BED not found")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    summary = []
    with tempfile.TemporaryDirectory() as tmp:
        def read_one(path):
            if args.bed:
                with tempfile.NamedTemporaryFile(dir=tmp, suffix=".vcf") as f:
                    overlap_file(path, args.bed, f.name)
                    return read_vcf(f.name)
            return read_vcf(path)

        @lru_cache(maxsize=2)
        def read_mother(path):
            return read_one(path)

        for r in entries:
            sid = r["sample_id"]
            child, cq = read_one(manifest.parent / r["child_vcf"])
            mother, mq = read_mother(manifest.parent / r["mother_vcf"])
            before = case2(child, mother)
            after = [v for v in before if v[0] not in banned]
            locus_path = Path("retained_MILs") / (sid + ".tsv")
            write_tsv(out / locus_path,
                (dict(zip(LOCUS_FIELDS, (sid, *k, ref, alt))) for k, ref, alt in after),
                LOCUS_FIELDS)
            summary.append(dict(
                sample_id=sid, pair=r.get("pair") or sid,
                MCC_pct=r.get("MCC_pct", ""),
                duplicate_child=cq["duplicates"], duplicate_mother=mq["duplicates"],
                case2_before=len(before), retained_MILs=len(after),
                retained_fraction=len(after)/len(before) if before else None,
                loci_tsv=locus_path.as_posix()))
            print(f"{sid}: retained MILs={len(after)}", file=sys.stderr)
            if cq["duplicates"] or mq["duplicates"]:
                print(f"WARNING {sid}: repeated quality-passing variant keys "
                      f"(child={cq['duplicates']}, mother={mq['duplicates']}); "
                      "all qualifying matches were retained. Review input records.",
                      file=sys.stderr)
    write_tsv(out / "MIL_index.tsv", summary, list(summary[0]))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--blacklist", required=True)
    p.add_argument("--expected-blacklist", type=int)
    bed = p.add_mutually_exclusive_group(required=True)
    bed.add_argument("--bed", help="Build-matched probe BED")
    bed.add_argument("--preoverlapped", action="store_true",
                     help="Inputs already intersected with the correct probes")
    p.add_argument("--out", required=True)
    extract(p.parse_args())

if __name__ == "__main__":
    main()
