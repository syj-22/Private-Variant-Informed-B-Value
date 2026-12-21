#!/usr/bin/env python3
"""Summarize clinical application and comparisons using already available estimates."""
import argparse
from collections import Counter
from _analysis_common import *

BINS=("0",">0–<1","1–<5","5–<10","≥10","missing")
MISSING={"","NA","NaN",".","None"}

def value(s):
    if s is None or s.strip() in MISSING or s.strip().upper().startswith("N/A"):
        return None
    x=float(s.strip().removesuffix("%"))
    if not math.isfinite(x) or x<0:
        raise ValueError("Expected a finite nonnegative percentage or a missing value")
    return x

def category(x):
    if x is None: return "missing"
    if x==0: return "0"
    if x<1: return ">0–<1"
    if x<5: return "1–<5"
    if x<10: return "5–<10"
    return "≥10"

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",required=True)
    parser.add_argument("--out",required=True)
    parser.add_argument("--sample-col",default="sample_id")
    parser.add_argument("--mcc-col",default="MCC_estimate_pct")
    parser.add_argument("--cc-col",help="Optional numeric comparator estimates in percent")
    parser.add_argument("--str-col",help="Optional numeric STR estimates in percent")
    parser.add_argument("--annotation-col",help="Optional single abnormality category per row")
    parser.add_argument("--expected-n",type=int)
    args=parser.parse_args()
    r=list(rows(args.input))
    if not r or len({x[args.sample_col] for x in r})!=len(r) or any(not x[args.sample_col].strip() for x in r):
        raise ValueError("Require one row per nonempty, unique sample ID")
    if args.expected_n is not None and len(r)!=args.expected_n:
        raise ValueError("Unexpected cohort size")
    methods={"B_value":args.mcc_col}
    if args.cc_col: methods["CC"]=args.cc_col
    if args.str_col: methods["STR"]=args.str_col
    data=[{m:value(x[col]) for m,col in methods.items()} for x in r]
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    counts=[]
    for m in methods:
        c=Counter(category(x[m]) for x in data)
        n=len(data)-c["missing"]
        counts.extend(dict(method=m,group=g,N=c[g],denominator=n if g!="missing" else len(data),
                           percent=100*c[g]/(n if g!="missing" else len(data)) if (n if g!="missing" else len(data)) else None)
                      for g in BINS)
    save_rows(out/"MCC_group_counts.tsv",counts)
    # Paper: jointly compare all three methods over five categories, keeping
    # unavailable STR values separate rather than treating them as 0%.
    pattern=Counter(tuple(category(x[m]) for m in methods) for x in data)
    save_rows(out/"joint_MCC_groups.tsv",
              [dict(**{m+"_group":g for m,g in zip(methods,groups)},N=n)
               for groups,n in sorted(pattern.items())])
    paired=[dict(sample_id=r0[args.sample_col],**x,
                 **{m+"_group":category(x[m]) for m in methods}) for r0,x in zip(r,data)]
    save_rows(out/"sample_comparison.tsv",paired)
    if "CC" in methods:
        valid=[x for x in paired if x["B_value"] is not None and x["CC"] is not None]
        both_positive=[x for x in valid if x["B_value"]>0 and x["CC"]>0]
        zero_either=[x for x in valid if x["B_value"]==0 or x["CC"]==0]
        fields=list(paired[0])
        # Log-scale plots cannot display zero; export positive estimates and
        # zero-containing comparisons separately, not arbitrary pseudocounts.
        write_tsv(out/"Figure4C_both_nonzero.tsv",both_positive,fields)
        write_tsv(out/"Figure4D_zero_either.tsv",zero_either,fields)
    if args.annotation_col:
        # Supply pre-adjudicated categories. Multiple diagnoses may be summarized
        # by separate analyses with unique sample IDs, not duplicate input rows.
        cats=sorted({x[args.annotation_col] for x in r})
        annotation_counts=[
                  dict(abnormality=c,N=len(v),MCC_zero=sum(x==0 for x in v),
                        MCC_nonzero=sum(x is not None and x>0 for x in v),
                        MCC_missing=sum(x is None for x in v))
                   for c in cats if c.strip() and c not in MISSING
                   for v in [[t["B_value"] for x,t in zip(r,data) if x[args.annotation_col]==c]]]
        write_tsv(out/"abnormality_MCC_counts.tsv",annotation_counts,["abnormality","N","MCC_zero","MCC_nonzero","MCC_missing"])
    print(f"Summarized {len(r)} samples. No samples were automatically excluded.")
if __name__=="__main__":
    main()
