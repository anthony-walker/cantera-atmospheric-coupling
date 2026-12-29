"""Joint EI + secondary-zone-profile calibration driver for the multizone combustor.

Each evaluation runs the combustor at the four ICAO-EDB thrust levels (EI
comparison against icao-verify-7B.csv) plus 1.00 and 0.07 (SZ temperature
profile comparison against the Brink Fig. 4-8 digitized data in sz-T-100.csv /
sz-T-7.csv), then appends one record with all metrics to results.yaml.

Usage (ct-dev environment, from this directory):
    python calibrate_sz.py --tag seed --npz 21 \
        --set sz_phi_ratio=0.42 --set mixing_param=0.39 --set volume=0.0023
    python calibrate_sz.py --grid stageB.yaml --npz 11 --workers 12

A grid file is a yaml list of {tag: <name>, overrides: {param: value, ...}}.
Levels from every evaluation share one process pool, so a grid saturates the
machine regardless of per-eval level count. The TL 0.07 profile metric is
windowed to z >= 15% (the inlet bias there is upstream of the SZ; see the
recalibration notes in the repo's migration report).
"""
import argparse
import json
import multiprocessing as mp
import os
import subprocess
import threading
import warnings

import numpy
import pandas as pd
import yaml

import h5py
from cac.constants import DATA_DIR, NO_AS_NO2
from cac.combustor import (get_interpolated_property, get_prop_by_thrust_level,
                           multizone_combustor)
from cac.verification import combustor_design_params, nrmse_percent


def production_design_params(fmodel, surrogate=0, farnesane=0.0):
    """combustor_design_params for an arbitrary fuel mechanism/surrogate.

    The stock version hardcodes the polimi verification mechanism, but the
    campaign runs a different one, and the calibrated constants do not transfer
    between mechanisms (EI_NOx moved 21-80% at fixed geometry). Calibrating on
    the production mechanism is what keeps the EDB validation chain intact.
    ICAO EDB certifies conventional Jet-A, so farnesane defaults to 0 here.
    """
    import cantera as ct
    from cac.combustor import surrogate_selection
    equiv_ratio, EPR = 1.77, 32.6
    p_atm, T_atm = 0.2 * ct.one_atm, 240.0
    X_air = "O2:0.21, N2:0.79"
    X = surrogate_selection(surrogate)
    if farnesane > 0:
        X = {k: v * (1 - farnesane) for k, v in X.items()}
        X["iC15H32"] = 1 - sum(X.values())
    X_fuel = ", ".join(f"{k}:{v:.6f}" for k, v in X.items())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fuel = ct.Solution(fmodel, transport_model=None)
    fuel.TPX = T_atm, p_atm, X_air
    p1 = p_atm * EPR
    T1 = T_atm * (p1 / p_atm) ** (ct.gas_constant / fuel.cp_mole)
    fuel.TP = T1, p1
    fuel.set_equivalence_ratio(equiv_ratio, X_fuel, X_air)
    return fuel, equiv_ratio, X_fuel, X_air

HERE = os.path.dirname(os.path.abspath(__file__))
VER_DIR = os.path.join(DATA_DIR, "verification")
RESULTS = os.path.join(HERE, "results.yaml")
PROFILE_LEVELS = {1.0: "sz-T-100.csv", 0.07: "sz-T-7.csv"}
PROFILE_XMIN = {0.07: 15.0}
# knobs multizone_combustor accepts for calibration; anything else is a typo
ALLOWED_OVERRIDES = {"sz_phi_ratio", "mixing_param", "volume", "FARst", "equiv_sz",
                     "L_sz", "f_sm", "l_sa_sm", "l_sa_fm", "l_das", "l_dae", "A_sz",
                     "equiv_min", "equiv_max"}


def edb_data():
    icao = pd.read_csv(os.path.join(VER_DIR, "icao-verify-7B.csv"), delimiter=",",
                       engine="python")
    max_thrust = get_prop_by_thrust_level(1.0, "NetThrust[kN]")
    levels = numpy.array([get_interpolated_property(v, "Wf[kg/s]", "NetThrust[kN]")
                          for v in icao["mdotf"].values]) / max_thrust
    return levels, icao["NOx"].values, icao["CO"].values


def load_profile_source(csv_name):
    import csv as csvmod
    with open(os.path.join(VER_DIR, csv_name)) as f:
        rdr = csvmod.reader(f)
        next(rdr)
        next(rdr)
        zfv, Tfv, zsv, Tsv = [list(map(float, filter(lambda x: x, k)))
                              for k in zip(*[r for r in rdr])]
    return (numpy.array(zfv), numpy.array(Tfv)), (numpy.array(zsv), numpy.array(Tsv))


def run_level(job):
    """Run one (evaluation, thrust level) pair; returns metrics for that level."""
    tag, tl, n_pz, overrides, outdir, hightol, fmodel = job
    # rtol 1e-16/atol 1e-20 costs ~44x the wall time of Cantera's defaults and
    # returns bit-identical combustor states (verified at takeoff conditions),
    # so calibration runs with the defaults unless asked otherwise
    import cac.combustor as _cb
    _cb.HIGH_TOLERANCE = hightol
    if fmodel:
        fuel, equiv_ratio, X_fuel, X_air = production_design_params(fmodel)
    else:
        fuel, equiv_ratio, X_fuel, X_air = combustor_design_params()
    mixing = tl in PROFILE_LEVELS
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            combustor, ts = multizone_combustor(
                fuel, tl, equiv_ratio, X_fuel, X_air, n_pz=n_pz,
                name_id=f"-cal-{tl:0.2f}", outdir=outdir, mode="data", test=False,
                output_mixing=mixing, **overrides)
    except Exception as e:
        print(f"[{tag}] FAILED TL {tl:0.2f}: {e}", flush=True)
        return {"tag": tag, "tl": tl, "failed": True}
    phase = combustor.phase
    ei = {}
    # NOx as NO2, the ICAO databank convention; records without nox_basis predate this
    for name, species in (("EI_NOx", {"NO": NO_AS_NO2, "NO2": 1}), ("EI_CO", {"CO": 1})):
        mass_frac = sum(phase.Y[phase.species_index(s)] * w for s, w in species.items())
        ei[name] = float(mass_frac * ts["mdot_out"] * 1000 / ts["mdot_fuel"])
    out = {"tag": tag, "tl": tl, "failed": False, "T_exit": float(phase.T), "nox_basis": "NO2",
           "budget_err": ts.get("mdot_budget_err"), **ei}
    if mixing:
        (zfv, Tfv), (zsv, Tsv) = load_profile_source(PROFILE_LEVELS[tl])
        xmin = PROFILE_XMIN.get(tl)
        for stream, (zs, Ts) in (("fast", (zfv, Tfv)), ("slow", (zsv, Tsv))):
            h5 = os.path.join(outdir, f"{stream}-mixing-states-cal-{tl:0.2f}.hdf5")
            with h5py.File(h5, "r") as hf:
                z = numpy.array(hf["z"])
                z = z / numpy.amax(z) * 100
                T = numpy.array(hf["T"])
            out[f"profile_{stream}"] = nrmse_percent(z, T, zs, Ts, xmin=xmin)
            if xmin is not None:
                out[f"profile_{stream}_full"] = nrmse_percent(z, T, zs, Ts)
    return out


def worker_rss_bytes(parent_pid):
    """Total resident memory of this process's direct children."""
    out = subprocess.check_output(["ps", "-axo", "ppid=,rss="], text=True)
    total = 0
    for line in out.splitlines():
        try:
            ppid, rss = line.split()
            if int(ppid) == parent_pid:
                total += int(rss)
        except ValueError:
            continue
    return total * 1024


def append_results(records):
    existing = []
    if os.path.isfile(RESULTS):
        with open(RESULTS) as f:
            existing = yaml.safe_load(f) or []
    existing.extend(records)
    with open(RESULTS, "w") as f:
        yaml.dump(existing, f, sort_keys=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default=None, help="label for a single evaluation")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="parameter override for the single evaluation")
    ap.add_argument("--grid", default=None, help="yaml list of {tag, overrides}")
    ap.add_argument("--npz", type=int, default=21)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--max-rss-gb", type=float, default=12.0,
                    help="terminate the pool if worker RSS exceeds this")
    ap.add_argument("--fmodel", default=None,
                    help="fuel mechanism to calibrate against; default is the "
                         "polimi verification mechanism. Use the production "
                         "mechanism so the EDB validation applies to campaign runs.")
    ap.add_argument("--hightol", action="store_true",
                    help="use rtol 1e-16 / atol 1e-20 (44x slower, same answer)")
    ap.add_argument("--outroot", default=os.path.join(HERE, "runs"))
    opts = ap.parse_args()

    evals = []
    if opts.grid:
        with open(opts.grid) as f:
            for entry in yaml.safe_load(f):
                evals.append((str(entry["tag"]), dict(entry.get("overrides", {}))))
    if opts.tag or opts.set:
        overrides = {}
        for item in opts.set:
            key, value = item.split("=", 1)
            overrides[key] = float(value)
        evals.append((opts.tag or "eval", overrides))
    if not evals:
        ap.error("nothing to run: provide --tag/--set or --grid")
    for tag, overrides in evals:
        bad = set(overrides) - ALLOWED_OVERRIDES
        if bad:
            ap.error(f"unknown override(s) for {tag}: {sorted(bad)}")

    edb_levels, edb_nox, edb_co = edb_data()
    # resume support: completed (tag, level) pairs streamed by earlier runs
    progress_file = os.path.join(HERE, "level_results.jsonl")
    completed = {}
    if os.path.isfile(progress_file):
        with open(progress_file) as f:
            for line in f:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if not r.get("failed"):
                    completed[(r["tag"], round(r["tl"], 9))] = r
    jobs = []
    skipped = 0
    for tag, overrides in evals:
        outdir = os.path.join(opts.outroot, tag)
        os.makedirs(outdir, exist_ok=True)
        for tl in list(edb_levels) + list(PROFILE_LEVELS):
            if (tag, round(float(tl), 9)) in completed:
                skipped += 1
                continue
            jobs.append((tag, float(tl), opts.npz, overrides, outdir, opts.hightol,
                         opts.fmodel))
    print(f"{len(evals)} evaluation(s), {len(jobs)} combustor runs "
          f"({skipped} resumed from earlier progress), {opts.workers} workers",
          flush=True)
    # stream per-level results to disk so a late failure cannot lose the runs;
    # maxtasksperchild=1 recycles workers per job (no cross-job memory growth)
    # and the RSS guardian aborts the pool before machine-level memory pressure
    level_results = list(completed.values())
    cap = int(opts.max_rss_gb * 2**30)
    tripped = threading.Event()
    stop = threading.Event()
    with mp.Pool(min(opts.workers, max(len(jobs), 1)), maxtasksperchild=1) as pool, \
            open(progress_file, "a") as pf:
        def guardian():
            peak = 0
            while not stop.wait(10):
                try:
                    total = worker_rss_bytes(os.getpid())
                except Exception:
                    continue
                if total > peak:
                    peak = total
                    print(f"guardian: worker RSS peak {peak/2**30:.1f} GiB",
                          flush=True)
                if total > cap:
                    tripped.set()
                    print(f"guardian: RSS {total/2**30:.1f} GiB exceeds cap "
                          f"{opts.max_rss_gb:.1f} GiB — terminating pool",
                          flush=True)
                    pool.terminate()
                    return
        gthread = threading.Thread(target=guardian, daemon=True)
        gthread.start()
        try:
            for r in pool.imap_unordered(run_level, jobs):
                level_results.append(r)
                pf.write(json.dumps(r) + "\n")
                pf.flush()
                status = "FAILED" if r.get("failed") else "ok"
                print(f"[{len(level_results) - len(completed)}/{len(jobs)}] "
                      f"{r['tag']} TL {r['tl']:.2f}: {status}", flush=True)
        except Exception:
            if not tripped.is_set():
                stop.set()
                raise
            print("pool terminated by memory guardian; aggregating completed "
                  "levels — re-run to resume the rest", flush=True)
        finally:
            stop.set()

    records = []
    for tag, overrides in evals:
        mine = [r for r in level_results if r["tag"] == tag]
        failed = [r["tl"] for r in mine if r["failed"]]
        record = {"tag": tag, "n_pz": opts.npz, "overrides": overrides, "nox_basis": "NO2",
                  "failed_levels": failed}
        edb = sorted((r for r in mine if not r["failed"] and r["tl"] in set(edb_levels)),
                     key=lambda r: r["tl"])
        if len(edb) == len(edb_levels) and not failed:
            tls = [r["tl"] for r in edb]
            record["EI_NOx"] = nrmse_percent(tls, [r["EI_NOx"] for r in edb],
                                             edb_levels, edb_nox)
            record["EI_CO"] = nrmse_percent(tls, [r["EI_CO"] for r in edb],
                                            edb_levels, edb_co)
            for r in mine:
                if r["tl"] in PROFILE_LEVELS:
                    key = f"{r['tl']*100:.0f}"
                    for stream in ("fast", "slow"):
                        record[f"sz-T-{key}-{stream}"] = r[f"profile_{stream}"]
                        if f"profile_{stream}_full" in r:
                            record[f"sz-T-{key}-{stream}-full"] = r[f"profile_{stream}_full"]
            record["budget_err_max"] = max(abs(r["budget_err"]) for r in mine
                                           if r.get("budget_err") is not None)
        records.append(record)
        print(yaml.dump({tag: record}, sort_keys=False), flush=True)
    append_results(records)


if __name__ == "__main__":
    main()
