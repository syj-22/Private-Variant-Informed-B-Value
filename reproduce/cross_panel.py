#!/usr/bin/env python3
"""Reproduce the CPS independent fit and fixed-MS transfer analysis (Figure 3)."""
import argparse
from _analysis_common import *

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    add_input(parser,4)
    parser.add_argument("--model",help="Fixed xGen–GRCh37 model JSON; default final AF010")
    parser.add_argument("--mil-col",help="Optional retained MIL count for supplementary table")
    parser.add_argument("--include-100-transfer",action="store_true",
                        help="Include 100% only in fixed-model transfer, not independent fit")
    args=parser.parse_args()
    p=points(args)
    out=Path(args.out); out.mkdir(parents=True,exist_ok=False)
    independent=save_model(out,p,"CPS_independent_model.json")
    model=get_model(args.model)
    data,_=predictions(p,model)
    if args.include_100_transfer:
        seen=set()
        for r in rows(args.input):
            if float(r[args.level_col])!=100:
                continue
            f=r[args.pair_col]
            if f not in p or f in seen:
                raise ValueError("Invalid/duplicate 100% CPS observation")
            seen.add(f)
            b_text=r[args.b_col].strip()
            b=float(b_text) if b_text not in ("","NA",".","NaN") else None
            if args.mil_col and int(float(r[args.mil_col]))==0: b=None
            z=predict(b,model)
            data.append(dict(pair=f,MCC_pct=100,B_value=b,MCC_estimate_pct=z,
                             BA_mean=(100+z)/2 if z is not None else None,
                             BA_difference=z-100 if z is not None else None))
        if seen!=set(p):
            raise ValueError("Missing 100% CPS rows")
    save_rows(out/"CPS_independent_fit_points.tsv",
              [dict(pair=f,MCC_pct=y,B_value=b) for f,obs in sorted(p.items()) for y,b in sorted(obs.items())])
    if args.mil_col:
        mil={}
        for row in rows(args.input):
            k=row[args.pair_col],float(row[args.level_col])
            if k in mil: raise ValueError("Duplicate CPS pair/gradient")
            mil[k]=int(float(row[args.mil_col]))
        for row in data:
            row["retained_MILs"]=mil[row["pair"],row["MCC_pct"]]
    save_rows(out/"CPS_fixed_MS_predictions.tsv",data)
    valid=[r for r in data if r["MCC_estimate_pct"] is not None]
    summary=metrics(valid)
    summary.update(N_input=len(data),N_missing=len(data)-len(valid))
    save_rows(out/"CPS_fixed_MS_performance.tsv",[summary])
    print(json.dumps(dict(independent_fit=independent,fixed_MS_performance=summary),indent=2))
if __name__=="__main__":
    main()
