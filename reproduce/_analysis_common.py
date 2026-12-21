"""Shared numerical functions for manuscript reproduction."""
import sys
import json
import math
import statistics as st
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from _common import rows, write_tsv, LEVELS, AF010, predict, get_model
from fit_calibration_model import load_points, fit_families

def add_input(parser, families, level_col="MCC_pct"):
    parser.add_argument("--input", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--b-col", default="B_value")
    parser.add_argument("--level-col", default=level_col)
    parser.add_argument("--pair-col", default="pair")
    parser.add_argument("--families", type=int, default=families)
    parser.add_argument("--allow-custom-gradients", action="store_true")

def points(args, levels=LEVELS):
    return load_points(args.input, args.b_col, args.level_col, args.pair_col,
                       None if args.allow_custom_gradients else levels, args.families)

def save_model(out, p, filename="model.json"):
    m = fit_families(p)
    m.update(plotting_B_slope=1/m["slope"],
             plotting_B_intercept=-m["intercept"]/m["slope"])
    (out / filename).write_text(json.dumps(m, indent=2) + "\n")
    return m

def metrics(data):
    actual = [r["MCC_pct"] for r in data]
    pred = [r["MCC_estimate_pct"] for r in data]
    errors = [p-y for y,p in zip(actual,pred)]
    bias = st.mean(errors)
    sd = st.stdev(errors) if len(errors) > 1 else None
    r = st.correlation(actual,pred) if len(set(actual))>1 and len(set(pred))>1 else None
    return dict(N=len(errors), Pearson_r=r, MAE=st.mean(map(abs,errors)),
                RMSE=math.sqrt(st.mean(e*e for e in errors)),
                BA_bias=bias, BA_lower=bias-1.96*sd if sd is not None else None,
                BA_upper=bias+1.96*sd if sd is not None else None)

def predictions(p, fixed_model=None):
    data, coeff = [], []
    for fam, obs in sorted(p.items()):
        if fixed_model is None:
            m = fit_families({k:v for k,v in p.items() if k!=fam})
            model = m["slope"], m["intercept"]
            coeff.append(dict(pair=fam, **m))
        else:
            model = fixed_model
        for y,x in sorted(obs.items()):
            z = predict(x, model)
            data.append(dict(pair=fam, MCC_pct=y, B_value=x, MCC_estimate_pct=z,
                             BA_mean=(y+z)/2, BA_difference=z-y))
    return data, coeff

def save_rows(path, data):
    if not data:
        raise ValueError("No output rows")
    write_tsv(path, data, list(data[0]))
