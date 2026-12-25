"""Stage A: analytic pre-solve of the secondary-zone air split.

The SZ plateau temperature is (to first order) the HP-equilibrium of the PZ
exit stream mixed with the full secondary-air budget f_air_sa*mdot_air at Tt3,
independent of the mixing lengths. This script reads the PZ-exit state from a
verification mixing-states file (z=0 record), bisects f_air_sa to hit the
digitized source plateau, converts it to the sz_phi_ratio calibration knob s
(f_air_sa = mdot_f_to*fuel_scalar/(s*phi_pz*FARst*mdot_a_to)), and reports the
implied dilution budget and end-drop for a consistency check.

Run after a verify_combustor --regenerate at the constants under study:
    python stage_a_presolve.py [--target-100 1893.4] [--target-7 980.0]
"""
import argparse
import os
import warnings

import h5py
import numpy

from cac.constants import DATA_DIR
from cac.combustor import get_mass_flow_thrust_data, get_prop_by_thrust_level
from cac.verification import combustor_design_params

VER_DIR = os.path.join(DATA_DIR, "verification")
PHI_PZ = 1.77
FARST = 0.068


def pz_exit_state(fuel, tl):
    h5 = os.path.join(VER_DIR, f"fast-mixing-states-verification-{tl:0.2f}.hdf5")
    with h5py.File(h5, "r") as hf:
        T0 = float(numpy.array(hf["T"])[0])
        # reformat_hdf5 stores one dataset per species (Y_<NAME>)
        Y0 = numpy.array([float(hf[f"Y_{sp}"][0]) for sp in fuel.species_names])
    P = get_prop_by_thrust_level(tl, "Pt3[kPa]") * 1000
    return T0, P, Y0


def mixed_temperature(fuel, T0, P, Y0, mdot0, T_air, Y_air, mdot_air_in):
    """HP-equilibrated temperature of the PZ stream mixed with air."""
    fuel.TPY = T_air, P, Y_air
    h_air = fuel.enthalpy_mass
    fuel.TPY = T0, P, Y0
    h0 = fuel.enthalpy_mass
    mtot = mdot0 + mdot_air_in
    Ymix = (Y0 * mdot0 + Y_air * mdot_air_in) / mtot
    hmix = (h0 * mdot0 + h_air * mdot_air_in) / mtot
    fuel.HPY = hmix, P, Ymix
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fuel.equilibrate("HP")
    return float(fuel.T), fuel.Y.copy()


def solve_level(fuel, X_air, tl, T_target, fuel_scalar):
    mdot_f, mdot_a, mdot_f_to, mdot_a_to = get_mass_flow_thrust_data(tl)
    mdot_f *= fuel_scalar
    T_air = get_prop_by_thrust_level(tl, "Tt3[K]")
    T0, P, Y0 = pz_exit_state(fuel, tl)
    fuel.TPX = T_air, P, X_air
    Y_air = fuel.Y.copy()
    f_air_pz = mdot_f_to * fuel_scalar / (mdot_a_to * PHI_PZ * FARST)
    mdot0 = mdot_a * f_air_pz + mdot_f
    lo, hi = 0.30, 0.80
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        T_mix, _ = mixed_temperature(fuel, T0, P, Y0, mdot0, T_air, Y_air,
                                     mid * mdot_a)
        if T_mix > T_target:
            lo = mid  # too hot -> need more air
        else:
            hi = mid
    f_air_sa = 0.5 * (lo + hi)
    s = mdot_f_to * fuel_scalar / (f_air_sa * FARST * mdot_a_to * PHI_PZ)
    f_air_da = 1 - f_air_sa - f_air_pz
    # end drop: plateau stream further diluted by the dilution-air budget
    T_plat, Y_plat = mixed_temperature(fuel, T0, P, Y0, mdot0, T_air, Y_air,
                                       f_air_sa * mdot_a)
    mdot_plat = mdot0 + f_air_sa * mdot_a
    T_exit, _ = mixed_temperature(fuel, T_plat, P, Y_plat, mdot_plat, T_air,
                                  Y_air, f_air_da * mdot_a)
    return {"tl": tl, "T_pz_exit": T0, "f_air_pz": f_air_pz,
            "f_air_sa": f_air_sa, "s": s, "f_air_da": f_air_da,
            "T_plateau": T_plat, "T_exit": T_exit,
            "end_drop": T_plat - T_exit}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target-100", type=float, default=1893.4,
                    help="source plateau T [K] at 100%% thrust (Brink Fig 4-8a)")
    ap.add_argument("--target-7", type=float, default=980.0,
                    help="source plateau T [K] at 7%% thrust (Brink Fig 4-8b)")
    opts = ap.parse_args()
    fuel, _, X_fuel, X_air = combustor_design_params()
    fuel_scalar = 43.5e6 / 43.1e6
    for tl, target in ((1.0, opts.target_100), (0.07, opts.target_7)):
        r = solve_level(fuel, X_air, tl, target, fuel_scalar)
        print(f"TL {tl:0.2f}: target plateau {target:7.1f} K -> "
              f"f_air_sa = {r['f_air_sa']:.4f}, s = {r['s']:.4f}, "
              f"f_air_da = {r['f_air_da']:.4f}")
        print(f"         PZ exit {r['T_pz_exit']:7.1f} K, plateau "
              f"{r['T_plateau']:7.1f} K, exit {r['T_exit']:7.1f} K "
              f"(end drop {r['end_drop']:5.1f} K)")


if __name__ == "__main__":
    main()
