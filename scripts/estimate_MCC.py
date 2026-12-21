#!/usr/bin/env python3
"""Apply a fixed calibration equation to B values and truncate negatives."""
import argparse
import math
from _common import rows, write_tsv, get_model, predict

def estimate(input_path, output_path, model_path=None):
    model = get_model(model_path)
    if not all(math.isfinite(x) for x in model) or model[0] <= 0:
        raise ValueError("Expected finite model parameters and positive slope")
    result = []
    for entry in rows(input_path):
        value = entry["B_value"]
        b = None if value in ("", None) else float(value)
        result.append({**entry, "MCC_estimate_pct": predict(b, model)})
    if not result:
        raise ValueError("No B values in input")
    write_tsv(output_path, result, list(result[0]))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--model", help="Optional fitted model.json instead of AF010 model")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    estimate(a.input, a.out, a.model)

if __name__ == "__main__":
    main()
