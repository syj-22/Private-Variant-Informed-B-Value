#!/usr/bin/env python3
"""Reproduce calibration, leave-one-pair-out and Bland–Altman results (Figure 2)."""
import argparse
from _analysis_common import *

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_input(parser, 13)
    args = parser.parse_args()
    p = points(args)
    if len(p)<3:
        raise ValueError("At least 3 independent pairs required for LOPO")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    m = save_model(out,p)
    data, coeff = predictions(p)
    save_rows(out/"calibration_points.tsv",
              [dict(pair=f,MCC_pct=y,B_value=b) for f,obs in sorted(p.items()) for y,b in sorted(obs.items())])
    save_rows(out/"LOPO_predictions.tsv",data)
    save_rows(out/"LOPO_coefficients.tsv",coeff)
    summary = metrics(data)
    save_rows(out/"LOPO_Bland_Altman.tsv",[summary])
    print(json.dumps(dict(calibration=m,performance=summary),indent=2))
if __name__=="__main__":
    main()
