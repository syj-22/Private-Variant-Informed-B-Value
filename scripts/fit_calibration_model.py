#!/usr/bin/env python3
"""Fit the MCC-on-B ordinary least-squares calibration."""
import argparse
import json
import statistics as st
from collections import defaultdict
from pathlib import Path
from _common import rows, write_tsv, LEVELS

def fit(points):
    """OLS MCC = a*B + b, not the inverse of a B-on-MCC regression."""
    xs, ys = zip(*points)
    if len(xs) < 3 or len(set(xs)) < 2 or len(set(ys)) < 2:
        raise ValueError("Regression requires ≥3 points and variation in both variables")
    xm, ym = st.mean(xs), st.mean(ys)
    xx = sum((x-xm)**2 for x in xs)
    xy = sum((x-xm)*(y-ym) for x, y in points)
    yy = sum((y-ym)**2 for y in ys)
    a = xy / xx
    b = ym - a*xm
    if a <= 0:
        raise ValueError("Non-positive slope: cannot construct an MCC calibration model")
    return dict(slope=a, intercept=b, R_squared=xy*xy/(xx*yy), N=len(xs))


def load_points(path, b_col="B_value", level_col="MCC_pct", pair_col="pair",
                levels=LEVELS, expected_families=None):
    p = defaultdict(dict)
    for r in rows(path):
        level = float(r[level_col])
        if levels is not None and level not in levels:
            if level == 100:
                continue
            raise ValueError(f"Unexpected MCC gradient: {level}")
        b = float(r[b_col])
        if not 0 <= b <= 1 or not 0 <= level <= 100:
            raise ValueError("Invalid B or contamination percentage")
        fam = r[pair_col]
        if level in p[fam]:
            raise ValueError(f"Duplicate pair/gradient: {fam}, {level}")
        p[fam][level] = b
    if not p:
        raise ValueError("No calibration points")
    if expected_families is not None and len(p) != expected_families:
        raise ValueError(f"Expected {expected_families} pairs; found {len(p)}")
    if levels is not None:
        for fam, obs in p.items():
            if set(obs) != set(levels):
                raise ValueError(f"Incomplete gradients for {fam}")
    return p


def fit_families(p):
    return fit([(b, y) for obs in p.values() for y, b in obs.items()])


def calibrate(args):
    levels = None if args.allow_custom_gradients else LEVELS
    p = load_points(args.input, args.b_col, args.level_col, args.pair_col, levels, args.families)
    m = fit_families(p)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    (out / "model.json").write_text(json.dumps(m, indent=2) + "\n")
    plot = [dict(pair=fam, MCC_pct=y, B_value=x)
            for fam, obs in sorted(p.items()) for y,x in sorted(obs.items())]
    write_tsv(out / "calibration_points.tsv", plot, list(plot[0]))
    print(json.dumps(m, indent=2))



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--b-col", default="B_value")
    p.add_argument("--level-col", default="MCC_pct")
    p.add_argument("--pair-col", default="pair")
    p.add_argument("--families", type=int)
    p.add_argument("--allow-custom-gradients", action="store_true")
    calibrate(p.parse_args())

if __name__ == "__main__":
    main()
