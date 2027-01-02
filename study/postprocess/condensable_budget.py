"""Condensable-vapor budget across the condensables campaign (no simulation).

For every case in a campaign directory, extracts the three condensable channels the
paper is built on and writes a tidy CSV plus a summary table:

  sulfate        EI(SO2) at the exit plane, S(VI)/S conversion, and SA (H2SO4) after
                 the long-term integration
  nitrogen acid  HONO / HNO3 / NA (nitric-acid aerosol sink) after the integration
  organic        LVOC+SVOC condensable mass fraction (Li et al. 2016 C* bins)

plus contrail context (EI_H2O, Schmidt-Appleman threshold, peak RHi) and the
mass-conservation checks that validate each case (EI_CO2 vs the ~3160 g/kg carbon
invariant, handoff mass-fraction sum).

Usage:
    python condensable_budget.py ../tier1 [--csv budget.csv]
"""
import argparse
import glob
import os
import re
import warnings

import h5py
import numpy
import yaml

from contrail_diagnostics import schmidt_appleman, p_sat_ice
from cac.constants import NO_AS_NO2
from vbs_binning import NOT_CONDENSABLE, log10_cstar

M_H2O, M_S, M_SO2, M_SO3, M_HSO3 = 18.015, 32.06, 64.07, 80.06, 81.07
SULFATE = {"SO2": M_SO2, "SO3": M_SO3, "HSO3": M_HSO3}
NITROGEN = ("HONO", "HNO3", "NA", "HO2NO2", "N2O5")


def case_key(path):
    """(farnesane, name) from a thermo-states filename."""
    m = re.match(r"thermo-states-([\d.]+)-([\d.]+)(?:-(.+))?\.yaml", os.path.basename(path))
    return (float(m.group(2)), m.group(3) or "") if m else (None, None)


def sulfur_ppm(name):
    # cruise cases are named "s600"; LTO cases "idle-s600"
    m = re.search(r"s(\d+)", name or "")
    return int(m.group(1)) if m else None


def condensable_species(gas, edges_hi=2.5):
    """Species whose 298 K log10(C*) is at or below edges_hi (LVOC+SVOC)."""
    out = []
    for sp in gas.species():
        c = sp.composition
        lc = log10_cstar(c.get("C", 0), c.get("O", 0), c.get("N", 0))
        if (lc is not None and lc <= edges_hi
                and sp.name not in NOT_CONDENSABLE):
            out.append(sp.name)
    return out


def organic_condensable(names, hf, index):
    """Summed positive mass fraction of condensable organics at a record index.

    vPM forms in the first seconds of the plume, so the near-field value (end of
    the entrainment phase) is the contrail-relevant one; the aged value after the
    long-term integration is the SOA-relevant one. After 3 days of dilution the
    aged numbers sit at the integrator noise floor, so they are reported but
    should not be read as a fuel-composition signal.
    """
    total = 0.0
    for n in names:
        key = f"Y_{n}"
        if key in hf:
            v = float(numpy.array(hf[key])[index])
            if v > 0:
                total += v
    return total


def analyse(case_dir, gas):
    cond_names = condensable_species(gas)
    rows = []
    for tsf in sorted(glob.glob(os.path.join(case_dir, "thermo-states-*.yaml"))):
        fp, name = case_key(tsf)
        if fp is None:
            continue
        base = os.path.basename(tsf)[len("thermo-states-"):-len(".yaml")]
        stf = os.path.join(case_dir, f"short-term-states-{base}.hdf5")
        ltf = os.path.join(case_dir, f"long-term-states-{base}.hdf5")
        if not (os.path.isfile(stf) and os.path.isfile(ltf)):
            continue
        ts = yaml.safe_load(open(tsf))
        mf, mout = ts["mdot_fuel"], ts["mdot_out"]
        T_amb, p_amb = float(ts["T"][0]), float(ts["P"][0])
        row = {"case": base, "farnesane": fp, "name": name,
               "fuel_S_ppm": sulfur_ppm(name), "phi_pz": ts.get("phi_pz"),
               "handoff_sum": ts.get("handoff_mass_fraction_sum"),
               "mdot_budget_err": ts.get("mdot_budget_err")}
        with h5py.File(stf) as hf:
            def Y0(s):
                return float(hf[f"Y_{s}"][0]) if f"Y_{s}" in hf else 0.0
            ei = lambda s: Y0(s) * mout / mf * 1000
            row["EI_CO2"] = ei("CO2")
            row["EI_H2O"] = ei("H2O")
            row["EI_NOx"] = ei("NO") * NO_AS_NO2 + ei("NO2")   # as NO2 (ICAO)
            row["EI_SO2"] = ei("SO2")
            mol = {s: Y0(s) / w for s, w in SULFATE.items()}
            tot = sum(mol.values())
            row["S6_frac_pct"] = (mol["SO3"] + mol["HSO3"]) / tot * 100 if tot else 0.0
            # contrail context along the entrainment trajectory
            T = numpy.array(hf["T"])
            Yw = numpy.array(hf["Y_H2O"])
            if "mass" in hf and "moles" in hf:
                Mmix = numpy.array(hf["mass"]) / numpy.maximum(numpy.array(hf["moles"]), 1e-300)
            else:
                Mmix = numpy.full_like(T, 28.9)
            rhi = (Yw * Mmix / M_H2O) * p_amb / p_sat_ice(numpy.clip(T, 120.0, None)) * 100
            row["peak_RHi_pct"] = float(numpy.max(rhi))
            # near-field (vPM-relevant) condensables, end of the entrainment phase
            row["organic_cond_nf"] = organic_condensable(cond_names, hf, -1)
            # the plume has entrained air by this point, so scale by its mass growth
            growth = float(hf["mass"][-1]) / float(hf["mass"][0])
            row["EI_organic_cond_nf"] = row["organic_cond_nf"] * growth * mout / mf * 1000
        G, T_LM = schmidt_appleman(row["EI_H2O"] / 1000.0, p_amb, 0.35)
        row["SA_threshold_K"] = T_LM
        row["contrail_possible"] = bool(T_amb < T_LM) if T_LM == T_LM else False
        with h5py.File(ltf) as hf:
            last = lambda s: float(numpy.array(hf[f"Y_{s}"])[-1]) if f"Y_{s}" in hf else 0.0
            row["SA_final"] = last("SA")           # H2SO4 aerosol sink
            for s in NITROGEN:
                row[f"{s}_final"] = last(s)
            row["Nacid_final"] = sum(row[f"{s}_final"] for s in ("HONO", "HNO3", "NA"))
            row["organic_cond_aged"] = organic_condensable(cond_names, hf, -1)
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("--amodel", default=None)
    ap.add_argument("--csv", default=None)
    opts = ap.parse_args()
    import cantera as ct
    from cac.constants import DATA_DIR
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gas = ct.Solution(opts.amodel or os.path.join(DATA_DIR, "atmosphere.yaml"),
                          transport_model=None)
    rows = analyse(opts.case_dir, gas)
    if not rows:
        print(f"no complete cases in {opts.case_dir}")
        return
    grid = [r for r in rows if r["fuel_S_ppm"] is not None and "-" not in (r["name"] or "")]
    grid.sort(key=lambda r: (r["fuel_S_ppm"], r["farnesane"]))
    print("near-field = end of entrainment (vPM-relevant); aged = after long-term run")
    print(f"{'S[ppm]':>7}{'SAF':>6}{'EI_CO2':>8}{'EI_SO2':>8}{'S(VI)%':>8}"
          f"{'EI_org_nf':>11}{'SA_aged':>11}{'Nacid_aged':>11}{'org_aged':>11}{'RHi%':>7}")
    print("-" * 91)
    for r in grid:
        print(f"{r['fuel_S_ppm']:>7}{r['farnesane']:>6.2f}{r['EI_CO2']:>8.0f}"
              f"{r['EI_SO2']:>8.3f}{r['S6_frac_pct']:>8.2f}{r['EI_organic_cond_nf']:>11.3e}"
              f"{r['SA_final']:>11.3e}{r['Nacid_final']:>11.3e}"
              f"{r['organic_cond_aged']:>11.3e}{r['peak_RHi_pct']:>7.0f}")
    others = [r for r in rows if r not in grid]
    if others:
        print(f"\nsensitivity cases: {', '.join(sorted(r['name'] for r in others))}")
    bad = [r for r in rows if abs(r["EI_CO2"] - 3160) > 200]
    print(f"\ncarbon-conservation check: {len(rows)-len(bad)}/{len(rows)} cases "
          f"within 200 g/kg of 3160")
    if bad:
        print("  outliers: " + ", ".join(f"{r['case']} ({r['EI_CO2']:.0f})" for r in bad))
    if opts.csv:
        import csv as csvmod
        keys = sorted({k for r in rows for k in r})
        with open(opts.csv, "w", newline="") as f:
            w = csvmod.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {opts.csv} ({len(rows)} cases)")


if __name__ == "__main__":
    main()
