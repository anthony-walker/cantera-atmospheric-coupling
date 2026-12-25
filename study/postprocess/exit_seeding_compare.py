"""Compare seeded-exit-HONO/OH plume restarts against the unseeded baseline.

All cases share geometry (midnight equatorial start), so endpoint comparison
is at matched local time by construction. Reports the aged condensable
reservoirs (SA, NA) and the gas-phase acids/radicals the seeding perturbs.

Usage: python exit_seeding_compare.py
"""
import os
import h5py
import numpy

STUDY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SPECIES = ("SA", "NA", "HNO3", "HONO", "OH", "HO2", "O3", "NO", "NO2", "SO2")
CASES = [("baseline (unseeded)", "tier1"),
         ("f01  (1% NO->HONO)", "sens-exit/f01"),
         ("f03  (3% NO->HONO)", "sens-exit/f03"),
         ("oh8  (8 ppm OH)", "sens-exit/oh8"),
         ("f03oh8 (both)", "sens-exit/f03oh8")]


def endstate(d):
    f = os.path.join(STUDY, d, "long-term-states-0.3-0.10-s600.hdf5")
    if not os.path.isfile(f):
        return None
    with h5py.File(f) as hf:
        return {s: float(numpy.array(hf[f"Y_{s}"])[-1]) for s in SPECIES if f"Y_{s}" in hf}


base = endstate("tier1")
print(f"{'case':<20}" + "".join(f"{s:>10}" for s in SPECIES))
for label, d in CASES:
    v = endstate(d)
    if v is None:
        print(f"{label:<20}  (not finished)")
        continue
    print(f"{label:<20}" + "".join(f"{v[s]:>10.2e}" for s in SPECIES))
    if d != "tier1":
        print(f"{'  ratio vs baseline':<20}" + "".join(
            f"{(v[s]/base[s] if base[s] else float('nan')):>10.3f}" for s in SPECIES))
