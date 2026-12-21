#!/usr/bin/env python3
"""Prepare EC/CPS B values using recovered legacy profiles; verify study inputs."""
import argparse
import math
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from functools import lru_cache
from _analysis_common import *
from _common import open_text, chrom, key, info_dict, totals, read_loci, LOCUS_FIELDS

PROFILES=("cps-preAF","cps-low","cps-high","external-low","external-high")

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



def read_vcf(path, profile="clinical"):
    """Quality-filtered records retaining order; profile-specific legacy rules."""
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
            if profile == "external-low":
                # Historical low-gradient R used a greedy INFO DP regex.
                m = re.match(r".*DP=([0-9]+).*", x[7])
                dp = m.group(1) if m else x[7]
                snv = "set=snv" in x[7]
            else:
                dp = inf.get("DP", "")
                snv = inf.get("set") == "snv"
            try:
                if profile not in ("cps-low", "cps-high") and not str(dp).isdigit():
                    continue
                if not math.isfinite(float(dp)) or float(dp) < 50:
                    continue
            except ValueError:
                continue
            if not snv:
                continue
            if chrom(x[0]) == "MT":
                continue
            fmt = dict(zip(x[8].split(":"), x[9].split(":")))
            gt = x[9].split(":")[0] if profile.startswith("cps") else fmt.get("GT", "")
            ad = fmt.get("AD", "").split(",")
            try:
                ref, alt = float(ad[0]), float(ad[1])
                valid_ad = all(math.isfinite(v) and v >= 0 for v in (ref, alt))
            except (ValueError, IndexError):
                valid_ad = False
                ref = alt = None
            # Low CPS originally retained missing AD and summed with na.rm.
            if profile != "cps-low" and not valid_ad:
                continue
            if profile not in ("cps-low", "external-low") and ref + alt <= 0:
                continue
            if not gt:
                continue
            # Low EC originally merged the unnormalized chromosome string.
            k = key(x[0], x[1], x[3], x[4])
            if profile == "external-low":
                k = (x[0], *k[1:])
            counts["valid"] += 1
            if k in result:
                counts["duplicates"] += 1
                if profile in ("clinical", "cps-low", "cps-high"):
                    continue
            result[k].append((gt, ref, alt))
    return result, counts


def case2(child, mother, profile="clinical", compatible=False):
    """Return (key, offspring REF count, offspring ALT count) for MILs."""
    allowed = {"0/1", "1/0"} if compatible or profile.startswith("cps") else {"0/1"}
    result = []
    for k in sorted(child.keys() & mother.keys()):
        cs, ms = child[k], mother[k]
        if profile == "external-high":
            # Historical unique-key Case2 selection and first-record AD lookup.
            if any(m[0] == "1/1" for m in ms) and any(c[0] in allowed for c in cs):
                result.append((key(*k), cs[0][1], cs[0][2]))
        else:
            # Modeling/low EC R used an inner join (all matching records).
            for m in ms:
                if m[0] != "1/1":
                    continue
                for c in cs:
                    if c[0] in allowed:
                        if c[1] is None or c[2] is None:
                            raise ValueError("Selected CPS locus has invalid AD; review source data")
                        result.append((key(*k), c[1], c[2]))
    return result



def overlap_file(vcf, bed, out):
    # Reproduce the original bedtools invocation (including BED overlap duplicates).
    with open(out, "w") as f:
        subprocess.run(["bedtools", "intersect", "-header", "-a", str(vcf), "-b", str(bed)],
                       stdout=f, check=True)



def cps_key(c,p,r,a):
    return (chrom(c.strip()).upper(),int(p),r.upper(),a.upper())


def read_cps_preAF(path,banned,expected=None):
    """Historical CPS AF010 replay from pre-AF Case2 records."""
    before=[];after=[];seen=set()
    def get(r,*cols):
        for col in cols:
            if col in r:return r[col]
        raise ValueError(f"Missing required Case2 column: {cols}")
    for r in rows(path):
        k=cps_key(get(r,"CHROM","chrom","CHROM_N"),get(r,"POS","pos"),
                  get(r,"REF","ref"),get(r,"ALT","alt"))
        if k in seen:raise ValueError(f"Repeated CPS Case2 key: {path}, {k}")
        seen.add(k)
        # Original CPS code validates read counts for retained loci.
        x=(get(r,"REF_COUNT","ref_count","AD_REF"),get(r,"ALT_COUNT","alt_count","AD_ALT"))
        try:
            ref,alt=map(float,x)
            valid=all(math.isfinite(v) and v>=0 for v in (ref,alt))
        except ValueError:
            valid=False
        if not valid and k not in banned:
            raise ValueError(f"Invalid retained CPS read counts: {path}, {k}")
        row=(k,ref,alt) if valid else (k,None,None)
        before.append(row)
        if k not in banned:after.append(row)
    if expected is not None and len(before)!=expected:raise ValueError("CPS pre-AF count differs from historical index")
    return before,after


def extract(args):
    """Batch VCF or existing before-AF Case2 tables → B and retained loci."""
    banned = blacklist(args.blacklist, args.expected_blacklist)
    manifest = Path(args.manifest).resolve()
    def resolve(s):
        return manifest.parent / s
    entries = list(rows(manifest))
    cps_banned={cps_key(*k) for k in banned} if any(x.get("case2_tsv") and (x.get("profile") or args.profile).startswith("cps") for x in entries) else set()
    ids = [r["sample_id"] for r in entries]
    if not entries or len(ids) != len(set(ids)) or any(not re.fullmatch(r"[A-Za-z0-9_.-]+", x) or x in (".", "..") for x in ids):
        raise ValueError("Manifest requires unique, safe, nonempty sample_id values")
    if args.bed and args.preoverlapped:
        raise ValueError("Use either --bed or --preoverlapped, not both")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    summary = []
    with tempfile.TemporaryDirectory() as tmp:
        @lru_cache(maxsize=2)
        def read_mother(path, profile):
            return read_one(path, profile)
        def read_one(path, profile):
            if args.bed:
                with tempfile.NamedTemporaryFile(dir=tmp, suffix=".vcf") as f:
                    overlap_file(path, args.bed, f.name)
                    return read_vcf(f.name, profile)
            if not args.preoverlapped:
                raise ValueError("VCF input requires --bed or explicit --preoverlapped")
            return read_vcf(path, profile)
        for r in entries:
            sid = r["sample_id"]
            profile = r.get("profile") or args.profile
            if profile not in PROFILES:
                raise ValueError(f"Unknown profile: {profile}")
            if profile=="cps-preAF" and not r.get("case2_tsv"):
                raise ValueError("CPS pre-AF replay requires case2_tsv")
            if r.get("case2_tsv") and profile.startswith("cps"):
                expected=int(float(r["expected_case2_before"])) if r.get("expected_case2_before") else None
                before,after=read_cps_preAF(resolve(r["case2_tsv"]),
                                         cps_banned,expected)
                dc=dm=0
            elif r.get("case2_tsv"):
                before=list(read_loci(resolve(r["case2_tsv"])))
                after=[v for v in before if v[0] not in banned]
                dc=dm=0
            else:
                child, cq = read_one(resolve(r["child_vcf"]), profile)
                mother, mq = read_mother(resolve(r["mother_vcf"]), profile)
                before = case2(child, mother, profile, args.compatible)
                dc, dm = cq["duplicates"], mq["duplicates"]
                after=[v for v in before if v[0] not in banned]
            rb, ab, b0 = totals(before) if all(v[1] is not None and v[2] is not None for v in before) else (None,None,None)
            ra, aa, b = totals(after)
            row = dict(sample_id=sid, pair=r.get("pair") or sid,
                       MCC_pct=r.get("MCC_pct", ""), profile=profile,
                       status="OK" if b is not None else "NO_MIL_DEPTH",
                       duplicate_child=dc, duplicate_mother=dm,
                       case2_before=len(before), retained_MILs=len(after),
                       retained_fraction=len(after)/len(before) if before else None,
                       ref_before=rb, alt_before=ab, B_original=b0,
                       ref_after=ra, alt_after=aa, B_value=b)
            summary.append(row)
            if args.save_loci:
                for name, data in (("before_AF", before), ("retained", after)):
                    write_tsv(out / name / (sid + ".tsv"),
                              (dict(zip(LOCUS_FIELDS, (sid, *k, ref, alt))) for k, ref, alt in data),
                              LOCUS_FIELDS)
            print(f"{sid}: MILs={len(after)}, status={row['status']}", file=sys.stderr)
    write_tsv(out / "B_values.tsv", summary, list(summary[0]))



def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",required=True)
    p.add_argument("--blacklist")
    p.add_argument("--expected-blacklist",type=int)
    p.add_argument("--bed")
    p.add_argument("--preoverlapped",action="store_true")
    p.add_argument("--profile",choices=PROFILES,required=True)
    p.add_argument("--save-loci",action="store_true")
    p.add_argument("--out",required=True)
    p.set_defaults(compatible=False)
    extract(p.parse_args())
if __name__=="__main__":
    main()
