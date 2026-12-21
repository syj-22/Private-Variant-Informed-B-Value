#!/usr/bin/env python3
"""Build the per-pair, per-gradient MIL retention table (Supplemental Table 2)."""
import argparse
from _analysis_common import *

def load_counts(path,args):
    data={}
    for r in rows(path):
        pair=r[args.pair_col]
        level=float(r[args.level_col])
        before=int(float(r[args.before_col]))
        after=int(float(r[args.after_col]))
        k=(pair,level)
        if not pair or not 0<=level<=100 or k in data or not 0<=after<=before:
            raise ValueError(f"Invalid/duplicate MIL row: {k}")
        data[k]=(before,after)
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("af005","af010","af020"):
        p.add_argument("--"+a,required=True,help="MIL_index.tsv for this condition")
    p.add_argument("--out",required=True)
    p.add_argument("--pair-col",default="pair")
    p.add_argument("--level-col",default="MCC_pct")
    p.add_argument("--before-col",default="case2_before")
    p.add_argument("--after-col",default="retained_MILs")
    p.add_argument("--families",type=int,default=13)
    p.add_argument("--allow-custom-gradients",action="store_true")
    args=p.parse_args()
    tabs={name:load_counts(getattr(args,name),args) for name in ("af005","af010","af020")}
    ks=set(tabs["af010"])
    families={f for f,y in ks}
    if len(families)!=args.families or not ks or any(set(t)!=ks for t in tabs.values()):
        raise ValueError("Conditions must contain identical pair/gradient rows")
    if not args.allow_custom_gradients and ks!={(f,y) for f in families for y in LEVELS+(100,)}:
        raise ValueError("Require complete 0–100% MS gradient for each pair")
    data=[]
    for f,y in sorted(ks):
        before,a10=tabs["af010"][f,y];b5,a5=tabs["af005"][f,y];b20,a20=tabs["af020"][f,y]
        if before!=b5 or before!=b20:
            raise ValueError(f"Unfiltered MIL counts differ between AF conditions: {f}, {y}")
        if not 0<=a5<=a10<=a20<=before:
            raise ValueError(f"AF retention is not nested: {f}, {y}")
        data.append(dict(pair=f,MCC_pct=y,unfiltered_MILs=before,
                         AF020_MILs=a20,AF010_MILs=a10,AF005_MILs=a5,
                         AF020_retained_fraction=a20/before if before else None,
                         AF010_retained_fraction=a10/before if before else None,
                         AF005_retained_fraction=a5/before if before else None))
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    save_rows(out/"Supplemental_Table_2_MILs.tsv",data)
    print(f"{len(data)} pair/gradient rows")
if __name__=="__main__":
    main()
