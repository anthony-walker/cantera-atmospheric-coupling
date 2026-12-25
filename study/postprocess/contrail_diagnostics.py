"""Contrail-relevant diagnostics from existing plume outputs (no simulation).

Computes, for one case directory produced by combustor_atm_sim:
  - the Schmidt-Appleman mixing-line slope G and threshold temperature T_LM
    (Schumann 1996 approximation),
  - RHi(t) along the stored short-term (entrainment) trajectory using the
    Murphy & Koop (2005) ice saturation vapor pressure,
  - peak RHi and the time spent above ice saturation.

Usage (ct-dev environment):
    python contrail_diagnostics.py <case_dir> <eq> <fp> [--name N] [--eta 0.35]
e.g. python contrail_diagnostics.py ../ctp 0.9 0.10
"""
import argparse
import os

import h5py
import numpy
import yaml

CP_AIR = 1004.0       # J/kg/K
EPS = 0.622           # M_H2O / M_air
LHV = 43.1e6          # J/kg, model fuel lower heating value (cac combustor)
M_H2O = 18.015


def p_sat_ice(T):
    """Murphy & Koop (2005) saturation vapor pressure over ice [Pa]."""
    return numpy.exp(9.550426 - 5723.265 / T + 3.53068 * numpy.log(T)
                     - 0.00728332 * T)


def p_sat_liq(T):
    """Murphy & Koop (2005) over supercooled liquid water [Pa]."""
    return numpy.exp(54.842763 - 6763.22 / T - 4.210 * numpy.log(T)
                     + 0.000367 * T
                     + numpy.tanh(0.0415 * (T - 218.8))
                     * (53.878 - 1331.22 / T - 9.44523 * numpy.log(T)
                        + 0.014025 * T))


def schmidt_appleman(EI_H2O, p_amb, eta):
    """Mixing-line slope G [Pa/K] and threshold temperature T_LM [K]."""
    G = EI_H2O * CP_AIR * p_amb / (EPS * LHV * (1.0 - eta))
    # Schumann (1996) curve fit, valid G > 0.053 Pa/K
    if G <= 0.053:
        return G, float("nan")
    TLM_C = -46.46 + 9.43 * numpy.log(G - 0.053) \
        + 0.720 * numpy.log(G - 0.053) ** 2
    return G, TLM_C + 273.15


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("eq", type=float)
    ap.add_argument("fp", type=float)
    ap.add_argument("--name", default="")
    ap.add_argument("--eta", type=float, default=0.35,
                    help="overall propulsion efficiency for Schmidt-Appleman")
    opts = ap.parse_args()
    suffix = f"-{opts.name}" if opts.name else ""
    base = f"{opts.eq:.1f}-{opts.fp:.2f}{suffix}"
    ts = yaml.safe_load(open(os.path.join(opts.case_dir, f"thermo-states-{base}.yaml")))
    T_amb = float(ts["T"][0])
    p_amb = float(ts["P"][0])
    mdot_fuel, mdot_out = ts["mdot_fuel"], ts["mdot_out"]
    with h5py.File(os.path.join(opts.case_dir, f"short-term-states-{base}.hdf5")) as hf:
        T = numpy.array(hf["T"])
        t = numpy.array(hf["time"]) if "time" in hf else numpy.arange(len(T), dtype=float)
        Y_h2o = numpy.array(hf["Y_H2O"])
        # mean molecular weight from stored mass/moles if present
        if "mass" in hf and "moles" in hf:
            M_mix = numpy.array(hf["mass"]) / numpy.maximum(numpy.array(hf["moles"]), 1e-300)
        else:
            M_mix = numpy.full_like(T, 28.9)
    EI_H2O = float(Y_h2o[0]) * mdot_out / mdot_fuel * 1000  # g/kg fuel
    G, T_LM = schmidt_appleman(EI_H2O / 1000.0, p_amb, opts.eta)
    X_h2o = Y_h2o * M_mix / M_H2O
    p_h2o = X_h2o * p_amb
    rhi = p_h2o / p_sat_ice(numpy.clip(T, 120.0, None)) * 100.0
    above = rhi > 100.0
    t_above = float(numpy.trapezoid(above.astype(float), t)) if len(t) > 1 else 0.0
    imax = int(numpy.argmax(rhi))
    print(f"case {base}: ambient {T_amb:.1f} K / {p_amb/1000:.2f} kPa")
    print(f"  EI_H2O = {EI_H2O:.0f} g/kg   G = {G:.4f} Pa/K   "
          f"T_LM = {T_LM:.1f} K  ->  contrail-possible: {T_amb < T_LM}")
    print(f"  peak RHi = {rhi[imax]:.0f}% at t = {t[imax]:.3g} s (T = {T[imax]:.1f} K)")
    print(f"  time above ice saturation in stored window: {t_above:.3g} s "
          f"(window {t[0]:.3g}-{t[-1]:.3g} s)")
    print(f"  final RHi = {rhi[-1]:.0f}% at T = {T[-1]:.1f} K")


if __name__ == "__main__":
    main()
