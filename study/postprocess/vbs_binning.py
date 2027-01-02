"""Volatility-basis-set (VBS) binning of MCM organic species (no simulation).

Assigns every carbon-bearing species in the atmosphere mechanism a saturation
mass concentration C* [ug/m3] from its elemental composition via the
molecular-corridor parameterization of Li, Cheng & Poeschl (ACP 16, 3327,
2016; CHO/CHON fit), bins species into log10(C*) decades, and reports the
condensable organic mass spectrum vs time for one stored case.

Species with log10(C*) <= 2.5 (LVOC+SVOC) are the contrail/vPM-relevant
condensables; ELVOC (<= -4.5) would partition essentially entirely at cruise
temperatures. C* here is the 298 K reference value: at cruise (~220 K) actual
volatilities are ~3-4 decades lower, so the reported bins are conservative.

Usage:
    python vbs_binning.py <case_dir> <eq> <fp> [--name N] [--amodel path]
"""
import argparse
import os
import warnings

import h5py
import numpy
import yaml

# Li et al. (2016) parameterization constants
N0C, B_C, B_O, B_CO, B_N = 22.66, 0.4481, 1.656, -0.7790, 1.187

# Gases that the composition-only fit places just inside the semi-volatile range
# (log10 C* of 2.0 and 2.4) but that do not condense; PAN also decomposes.
NOT_CONDENSABLE = frozenset({"PAN", "MVKNO3"})


def log10_cstar(nC, nO, nN):
    if nC < 1:
        return None
    return (N0C - nC) * B_C - nO * B_O \
        - 2.0 * (nC * nO / max(nC + nO, 1e-12)) * B_CO - nN * B_N


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("eq", type=float)
    ap.add_argument("fp", type=float)
    ap.add_argument("--name", default="")
    ap.add_argument("--amodel", default=None)
    ap.add_argument("--bins", default="-6,-4,-2,0,2,4,6",
                    help="log10(C*) bin edges")
    opts = ap.parse_args()
    import cantera as ct
    from cac.constants import DATA_DIR
    amodel = opts.amodel or os.path.join(DATA_DIR, "atmosphere.yaml")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gas = ct.Solution(amodel, transport_model=None)
    edges = [float(x) for x in opts.bins.split(",")]
    labels = [f"<{edges[0]:g}"] + \
        [f"[{a:g},{b:g})" for a, b in zip(edges[:-1], edges[1:])] + [f">={edges[-1]:g}"]
    species_bin = {}
    for sp in gas.species():
        c = sp.composition
        lc = log10_cstar(c.get("C", 0), c.get("O", 0), c.get("N", 0))
        if lc is None or sp.name in NOT_CONDENSABLE:
            continue
        species_bin[sp.name] = int(numpy.searchsorted(edges, lc, side="right"))
    suffix = f"-{opts.name}" if opts.name else ""
    base = f"{opts.eq:.1f}-{opts.fp:.2f}{suffix}"
    with h5py.File(os.path.join(opts.case_dir, f"long-term-states-{base}.hdf5")) as hf:
        t = numpy.array(hf["time"]) if "time" in hf else None
        mass = numpy.array(hf["mass"]) if "mass" in hf else None
        nbin = len(labels)
        spectra = numpy.zeros((nbin, len(t)))
        for name, b in species_bin.items():
            key = f"Y_{name}"
            if key in hf:
                spectra[b] += numpy.array(hf[key])
    print(f"case {base}: condensable-organic mass fraction by log10(C*) bin")
    header = "t[s]        " + "  ".join(f"{l:>12s}" for l in labels)
    print(header)
    idxs = numpy.unique(numpy.linspace(0, len(t) - 1, 8).astype(int))
    for i in idxs:
        row = "  ".join(f"{spectra[b, i]:12.3e}" for b in range(nbin))
        print(f"{t[i]:<12.3e}{row}")
    lv = spectra[:numpy.searchsorted(edges, 2.5, side='right'), :].sum(axis=0)
    print(f"\nLVOC+SVOC (log10 C* < ~2.5) mass fraction: "
          f"start {lv[0]:.3e} -> end {lv[-1]:.3e}")
    # integrator noise leaves some trace species slightly negative; report the
    # magnitude so it can be compared against the signal rather than hidden
    neg = numpy.where(spectra < 0, -spectra, 0).sum(axis=0)
    pos = numpy.where(spectra > 0, spectra, 0).sum(axis=0)
    worst = int(numpy.argmax(numpy.where(pos > 0, neg / numpy.maximum(pos, 1e-300), 0)))
    print(f"negative-mass noise floor: max |negative|/positive = "
          f"{neg[worst]/max(pos[worst], 1e-300)*100:.2f}% at t = {t[worst]:.3e} s "
          f"(|neg| {neg[worst]:.2e})")


if __name__ == "__main__":
    main()
