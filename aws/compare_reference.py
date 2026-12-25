"""Largest relative change of each table column against the Mac results."""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "study", "postprocess", "out")


def load(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    ids = [c for c in ("case", "farnesane", "name") if rows and c in rows[0]]
    return {tuple(r[c] for c in ids): r for r in rows}


for fn in ("budget_tier1.csv", "soa_lto.csv", "soa_lto_surro.csv"):
    try:
        new, ref = load(os.path.join(OUT, fn)), load(os.path.join(ROOT, "aws", "reference-mac", fn))
    except OSError as e:
        print(f"{fn}: cannot compare ({e})")
        continue
    common = new.keys() & ref.keys()
    print(f"\n{fn}: {len(common)} of {len(ref)} reference rows matched")
    worst = {}
    for k in common:
        for col, r in ref[k].items():
            try:
                a, b = float(new[k][col]), float(r)
            except (KeyError, TypeError, ValueError):
                continue
            if b:
                worst[col] = max(worst.get(col, (0, k)), (abs(a / b - 1), k))
    for col, (d, k) in sorted(worst.items(), key=lambda x: -x[1][0]):
        if d > 1e-6:
            print(f"  {col:28} {100 * d:10.3g}%   {' '.join(k)}")
