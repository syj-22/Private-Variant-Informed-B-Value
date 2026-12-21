"""Shared file utilities and fixed AF010 calibration parameters."""
import csv
import gzip
import json
import math
import re
from pathlib import Path

AF010 = (213.1139036283, -104.5345164420)
LEVELS = tuple(range(51)) + (60, 70, 80, 90)
LOCUS_FIELDS = ["sample_id", "chrom", "pos", "ref", "alt", "ref_count", "alt_count"]

def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def rows(path):
    with open_text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Missing/duplicate TSV header: {path}")
        yield from reader


def write_tsv(path, data, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


def chrom(s):
    s = re.sub("^chr", "", str(s), flags=re.I)
    return "MT" if s.upper() in ("M", "MT") else s


def key(c, p, ref, alt):
    p = int(p)
    if p < 1:
        raise ValueError("VCF positions must be one-based")
    return chrom(c), p, ref, alt


def info_dict(s):
    return dict(x.split("=", 1) for x in s.split(";") if "=" in x)


def totals(loci):
    ref = sum(r for _, r, _ in loci)
    alt = sum(a for _, _, a in loci)
    return ref, alt, alt / (ref + alt) if ref + alt else None


def get_model(path=None):
    if path is None:
        return AF010
    with open(path) as f:
        m = json.load(f)
    return float(m["slope"]), float(m["intercept"])


def predict(b, model=AF010):
    if b is None:
        return None
    if not math.isfinite(b) or not 0 <= b <= 1:
        raise ValueError("B must be finite and in [0,1]")
    a, c = model
    return max(0.0, a * b + c)


def read_loci(path):
    """Standard locus TSV. Header aliases accept the previous case2 exports."""
    for r in rows(path):
        def get(*names):
            for n in names:
                if n in r:
                    return r[n]
            raise ValueError(f"Missing field {names}: {path}")
        k = key(get("chrom", "CHROM", "CHROM_N"), get("pos", "POS"),
                get("ref", "REF"), get("alt", "ALT"))
        ref = float(get("ref_count", "REF_COUNT", "AD_REF"))
        alt = float(get("alt_count", "ALT_COUNT", "AD_ALT"))
        if not all(math.isfinite(v) and v >= 0 for v in (ref, alt)):
            raise ValueError(f"Invalid allelic counts: {path}")
        yield k, ref, alt


