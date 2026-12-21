#!/usr/bin/env python3
"""Summarize the B-value response to EC (Figure 2); no ECS regression."""
import argparse
from collections import defaultdict
from _analysis_common import *

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    add_input(parser,5,level_col="EC_pct")
    parser.add_argument("--mil-col",help="Optional retained MIL-count column")
    parser.add_argument("--model",help="Optional corresponding MS calibration for additional MCC-like estimates")
    parser.add_argument("--range",choices=["0-50","0-90","0-100"],default="0-100")
    parser.add_argument("--summary-max",type=int,default=50,help="Maximum EC level for the additional overall summary")
    args=parser.parse_args()
    all_levels=LEVELS+(100,)
    selected=tuple(y for y in all_levels if y<=int(args.range[2:]))
    model=get_model(args.model) if args.model else None
    data=[];seen=set();pair_levels=defaultdict(set)
    for row in rows(args.input):
        y=float(row[args.level_col])
        if not 0<=y<=100: raise ValueError("Invalid EC gradient")
        if not args.allow_custom_gradients:
            if y not in all_levels: raise ValueError(f"Unexpected EC gradient: {y}")
            if y not in selected: continue
        pair=row[args.pair_col]
        if not pair.strip() or (pair,y) in seen: raise ValueError("Empty pair or duplicate EC level")
        seen.add((pair,y));pair_levels[pair].add(y)
        b_text=row[args.b_col].strip()
        b=None if b_text in ("","NA","NaN",".") else float(b_text)
        if b is not None and not 0<=b<=1: raise ValueError("Invalid B")
        d=dict(pair=pair,EC_pct=y,B_value=b)
        if args.mil_col:
            d["retained_MILs"]=int(float(row[args.mil_col]))
            if d["retained_MILs"]<0: raise ValueError("Invalid MIL count")
            if d["retained_MILs"]==0: d["B_value"]=None
        if model:d["MCC_like_estimate_pct"]=predict(d["B_value"],model)
        data.append(d)
    if len(pair_levels)!=args.families or not data:
        raise ValueError("Unexpected EC pair count")
    if not args.allow_custom_gradients and any(v!=set(selected) for v in pair_levels.values()):
        raise ValueError("Incomplete EC gradients")
    data.sort(key=lambda d:(d["pair"],d["EC_pct"]))
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    save_rows(out/"EC_B_values.tsv",data)
    base=[d for d in data if d["EC_pct"]==0]
    if base:save_rows(out/"EC_zero_baseline.tsv",base)
    def summarize(data):
        b=[d["B_value"] for d in data if d["B_value"] is not None]
        result=dict(N_input=len(data),N_valid=len(b),mean_B=st.mean(b) if b else None,
                    median_B=st.median(b) if b else None,min_B=min(b) if b else None,max_B=max(b) if b else None)
        if model:
            m=[d["MCC_like_estimate_pct"] for d in data if d["MCC_like_estimate_pct"] is not None]
            result.update(mean_MCC_like_pct=st.mean(m) if m else None,
                          median_MCC_like_pct=st.median(m) if m else None)
        return result
    save_rows(out/"EC_by_gradient.tsv",[dict(EC_pct=y,**summarize([d for d in data if d["EC_pct"]==y])) for y in sorted({d["EC_pct"] for d in data})])
    save_rows(out/"EC_overall.tsv",[dict(EC_max=max(d["EC_pct"] for d in data),**summarize(data))])
    sub=[d for d in data if d["EC_pct"]<=args.summary_max]
    if sub:
        save_rows(out/"EC_selected_range.tsv",[dict(EC_max=args.summary_max,**summarize(sub))])
    print(json.dumps(summarize(sub or data),indent=2))
if __name__=="__main__":
    main()
