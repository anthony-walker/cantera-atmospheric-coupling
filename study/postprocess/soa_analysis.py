"""SOA-precursor formation across the LTO tier (no simulation).

Benzene, toluene and isoprene are VOLATILE at the exit plane -- they are SOA
precursors because their multi-generation OH-oxidation products become
low-volatility and condense. So the quantity of interest is not the
condensability of the emitted species but whether condensable-class material
FORMS over the plume integration.

For each case this reports, by volatility class (Li et al. 2016 C* at 298 K):
  ELVOC+LVOC  log10 C* <= -0.5     effectively non-volatile, condenses at once
  SVOC        -0.5 < log10 C* <= 2.5
  IVOC        2.5 < log10 C* <= 6.5
  VOC         log10 C* > 6.5       the precursors being consumed

Usage: python soa_analysis.py ../lto [--amodel .../fullmcm.yaml] [--csv soa.csv]
"""
import argparse
import csv as csvmod
import glob
import os
import re
import warnings

import h5py
import numpy
import yaml

from vbs_binning import NOT_CONDENSABLE, log10_cstar

BOUNDS = (("ELVOC_LVOC", -1e9, -0.5), ("SVOC", -0.5, 2.5),
          ("IVOC", 2.5, 6.5), ("VOC", 6.5, 1e9))


def volatility_classes(gas):
    out = {}
    for s in gas.species():
        c = s.composition
        lc = log10_cstar(c.get("C", 0), c.get("O", 0), c.get("N", 0))
        if lc is not None and s.name not in NOT_CONDENSABLE:
            out[s.name] = lc
    return out


def case_meta(base):
    """(farnesane, thrust label) from e.g. '1.8-0.10-idle-s600'."""
    m = re.match(r"[\d.]+-([\d.]+)-([a-z]+)-", base)
    return (float(m.group(1)), m.group(2)) if m else (None, None)


def totals(hf, cls, idx):
    out = {k: 0.0 for k, _, _ in BOUNDS}
    for name, lc in cls.items():
        key = f"Y_{name}"
        if key not in hf:
            continue
        v = float(numpy.array(hf[key])[idx])
        if v <= 0:
            continue
        for k, lo, hi in BOUNDS:
            if lo < lc <= hi:
                out[k] += v
                break
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("--amodel", default=None)
    ap.add_argument("--csv", default=None)
    opts = ap.parse_args()
    import cantera as ct
    from cac.constants import DATA_DIR
    amodel = opts.amodel or os.path.join(DATA_DIR, "fullmcm.yaml")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gas = ct.Solution(amodel, transport_model=None)
    cls = volatility_classes(gas)
    print(f"{os.path.basename(amodel)}: {len(cls)} carbon-bearing species classified")
    rows = []
    for tsf in sorted(glob.glob(os.path.join(opts.case_dir, "thermo-states-*.yaml"))):
        base = os.path.basename(tsf)[len("thermo-states-"):-len(".yaml")]
        ltf = os.path.join(opts.case_dir, f"long-term-states-{base}.hdf5")
        if not os.path.isfile(ltf):
            continue
        fp, thrust = case_meta(base)
        ts = yaml.safe_load(open(tsf))
        mf, mo = ts["mdot_fuel"], ts["mdot_out"]
        with h5py.File(ltf) as hf:
            t = numpy.array(hf["time"])
            a, b = totals(hf, cls, 0), totals(hf, cls, len(t) - 1)
            # entrained air dilutes the plume, so an emission index needs the
            # aged plume's own mass per kg of fuel, not the exhaust's
            growth = float(hf["mass"][-1]) / float(hf["mass"][0])
        soa0 = a["ELVOC_LVOC"] + a["SVOC"]
        soa1 = b["ELVOC_LVOC"] + b["SVOC"]
        rows.append({"case": base, "thrust": thrust, "farnesane": fp,
                     "hours": t[-1] / 3600,
                     "SOA_start": soa0, "SOA_end": soa1,
                     "SOA_growth": soa1 / soa0 if soa0 else float("nan"),
                     "EI_SOA_end": soa1 * growth * mo / mf * 1000,
                     "plume_mass_growth": growth,
                     "ELVOC_end": b["ELVOC_LVOC"],
                     "VOC_start": a["VOC"], "VOC_end": b["VOC"]})
    order = {"idle": 0, "approach": 1, "climb": 2, "takeoff": 3}
    rows.sort(key=lambda r: (order.get(r["thrust"], 9), r["farnesane"] or 0))
    print(f"\n{'thrust':<10}{'SAF':>6}{'h':>6}{'SOA start':>12}{'SOA end':>12}"
          f"{'growth':>9}{'EI_SOA':>12}{'ELVOC':>12}")
    print("-" * 79)
    for r in rows:
        print(f"{r['thrust'] or '?':<10}{(r['farnesane'] or 0)*100:>5.0f}%{r['hours']:>6.0f}"
              f"{r['SOA_start']:>12.3e}{r['SOA_end']:>12.3e}{r['SOA_growth']:>9.1f}"
              f"{r['EI_SOA_end']:>12.3e}{r['ELVOC_end']:>12.3e}")
    if opts.csv and rows:
        with open(opts.csv, "w", newline="") as f:
            w = csvmod.DictWriter(f, fieldnames=sorted(rows[0]))
            w.writeheader(); w.writerows(rows)
        print(f"\nwrote {opts.csv} ({len(rows)} cases)")


if __name__ == "__main__":
    main()
