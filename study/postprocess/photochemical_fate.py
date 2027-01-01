"""Tier-2 analysis: does WHEN and WHERE you emit change the aged plume?

Plume states MUST be compared at matched LOCAL time, never at matched elapsed
time. A plume integrated 3 days from midnight is sampled at midnight; one from
noon is sampled at noon, so an elapsed-time comparison compares diurnal phase
rather than chemistry (it makes noon-vs-midnight look like ~2e4 in OH). This
script resamples every case at the same local hour on the final day.

Usage: python photochemical_fate.py ../tier2 --base tod0 [--local-hour 12]
"""
import argparse
import glob
import os

import h5py
import numpy

SPECIES = ("O3", "OH", "HO2", "NO", "NO2", "HNO3", "HONO", "SA", "NA")
# start-of-integration local hour implied by each variant directory
START_HOUR = {"tod0": 0.0, "tod6": 6.0, "tod12": 12.0, "tod18": 18.0}


def sample_at_local(path, start_hour, local_hour):
    with h5py.File(path) as hf:
        t = numpy.array(hf["time"])
        local = (start_hour + t / 3600.0) % 24.0
        window = numpy.where(t > t.max() - 26 * 3600)[0]
        j = window[numpy.argmin(numpy.abs(local[window] - local_hour))]
        vals = {s: float(numpy.array(hf[f"Y_{s}"])[j]) for s in SPECIES if f"Y_{s}" in hf}
    # NA is HNO3 that the MCM has condensed at a fixed rate, so NA alone mostly
    # measures plume age; the sum does not depend on that split
    if "NA" in vals and "HNO3" in vals:
        vals["NA+HNO3"] = vals["NA"] + vals["HNO3"]
    return vals, local[j], t[j] / 86400


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tier2_dir")
    ap.add_argument("--case", default="0.3-0.10-s600", help="case stem to compare")
    ap.add_argument("--base", default="tod0")
    ap.add_argument("--local-hour", type=float, default=12.0)
    opts = ap.parse_args()
    rows = {}
    for d in sorted(glob.glob(os.path.join(opts.tier2_dir, "*"))):
        if not os.path.isdir(d):
            continue
        f = os.path.join(d, f"long-term-states-{opts.case}.hdf5")
        if not os.path.isfile(f):
            continue
        variant = os.path.basename(d)
        rows[variant] = sample_at_local(f, START_HOUR.get(variant, 0.0), opts.local_hour)
    if not rows:
        print("no matching cases"); return
    present = [s for s in SPECIES + ("NA+HNO3",) if s in next(iter(rows.values()))[0]]
    print(f"case {opts.case}, sampled at local {opts.local_hour:.0f}:00 on the final day")
    print(f"{'variant':<12}" + "".join(f"{s:>12}" for s in present) + f"{'local':>8}{'age/d':>7}")
    print("-" * (12 + 12 * len(present) + 15))
    for v, (vals, lh, age) in sorted(rows.items()):
        print(f"{v:<12}" + "".join(f"{vals[s]:>12.3e}" for s in present)
              + f"{lh:>8.1f}{age:>7.2f}")
    if opts.base in rows:
        b = rows[opts.base][0]
        print(f"\nratio vs {opts.base} at matched local time:")
        for v, (vals, _, _) in sorted(rows.items()):
            if v == opts.base:
                continue
            print(f"{v:<12}" + "".join(
                f"{(vals[s]/b[s] if b.get(s) else float('nan')):>12.3f}" for s in present))
        spread = []
        for s in present:
            vs = [r[0][s] for r in rows.values() if r[0].get(s, 0) > 0]
            if len(vs) > 1 and min(vs) > 0:
                spread.append((max(vs) / min(vs), s))
        if spread:
            spread.sort(reverse=True)
            print("\nmax/min across all variants (matched local time):")
            for r, s in spread:
                print(f"  {s:<8}{r:>8.2f}x")


if __name__ == "__main__":
    main()
