"""Rank calibration evaluations from results.yaml by the joint objective.

J = 0.5*mean(EI terms normalized by baseline) + 0.5*mean(profile terms
normalized by baseline); J = 1 means no better than the baseline record.

Usage:
    python analyze_calibration.py --baseline pre-fix-baseline [--top 15]
"""
import argparse
import os

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
EI_KEYS = ["EI_NOx", "EI_CO"]
PROFILE_KEYS = ["sz-T-100-fast", "sz-T-100-slow", "sz-T-7-fast", "sz-T-7-slow"]


def objective(rec, base):
    try:
        ei = sum(rec[k] / base[k] for k in EI_KEYS) / len(EI_KEYS)
        prof = sum(rec[k] / base[k] for k in PROFILE_KEYS) / len(PROFILE_KEYS)
    except (KeyError, ZeroDivisionError, TypeError):
        return None
    return 0.5 * ei + 0.5 * prof


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", required=True, help="tag of the reference record")
    ap.add_argument("--results", default=os.path.join(HERE, "results.yaml"))
    ap.add_argument("--top", type=int, default=15)
    opts = ap.parse_args()
    with open(opts.results) as f:
        records = yaml.safe_load(f) or []
    base = next((r for r in records if r["tag"] == opts.baseline), None)
    if base is None:
        ap.error(f"baseline tag {opts.baseline!r} not found")
    scored = [(objective(r, base), r) for r in records]
    ranked = sorted((s for s in scored if s[0] is not None), key=lambda s: s[0])
    cols = EI_KEYS + PROFILE_KEYS
    header = f"{'J':>6}  {'tag':<24} " + " ".join(f"{c:>14}" for c in cols)
    print(header)
    print("-" * len(header))
    for J, rec in ranked[:opts.top]:
        vals = " ".join(f"{rec.get(c, float('nan')):>14.2f}" for c in cols)
        print(f"{J:>6.3f}  {rec['tag']:<24} {vals}")
    incomplete = [r["tag"] for s, r in scored if s is None]
    if incomplete:
        print(f"\nincomplete/failed records: {', '.join(incomplete)}")


if __name__ == "__main__":
    main()
