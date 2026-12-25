"""Runner for the condensables campaign (see CONDENSABLES_CAMPAIGN.md).

Tier 1 runs the combustor + plume across the fuel-composition grid; Tier 2 restarts
the plume leg only from three representative Tier-1 fuels across emission time-of-day
and latitude/season. Cases whose thermo-states yaml already exists are skipped, so the
runner is safe to re-run after an interruption.

Concurrency is capped at 4: more than four concurrent combustor workers has caused
kernel panics on this machine (24 GB, each worker peaks 1-2 GiB).

Usage (from study/, ct-dev environment):
    python run_condensables_campaign.py --dry-run
    python run_condensables_campaign.py --workers 4
    python run_condensables_campaign.py --tier 1
"""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

STUDY = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(STUDY, "logs-condensables")
FMODEL = os.path.join(STUDY, "..", "cac", "data", "combustor-sox-nox.yaml")
EQ = "0.31"                      # physical cruise total-phi (deck W3 match)
BASE = ["--thrust", "0.554", "--emodel", "5B", "--total_phi", "--complex_ambient",
        "--fmodel", FMODEL]
# LTO tier: the 7B deck is the ICAO certification deck (every row sea level,
# thrust down to 5%), so it is the right one for the idle/VOC question. These
# cases run WITHOUT --total_phi, i.e. the deck's own fuel-air ratio and the
# design air splits -- exactly the configuration validated against EDB EIs --
# with --equiv_ratio carrying the design primary-zone phi.
EQ_PZ = "1.77"
# The LTO tier carries the SOA story, so it uses the FULL MCM: the reduced
# mechanism reproduces SOA growth dynamics (x5.7 vs x5.4 over 24 h) but
# under-predicts SOA-class mass 2.7x because its aromatic oxidation tree is
# truncated (327 vs 1580 condensable-class species). Cruise keeps the reduced
# mechanism -- organics there are 4e-9 g/kg under either mechanism.
FULLMCM = os.path.join(STUDY, "..", "cac", "data", "fullmcm.yaml")
LTO_BASE = ["--emodel", "7B", "--complex_ambient", "--fmodel", FMODEL,
            "--amodel", FULLMCM]
LTO_THRUST = [("0.07", "idle"), ("0.30", "approach"), ("0.85", "climb"), ("1.00", "takeoff")]
# farnesane dilutes aromatics, so this is the direct SAF -> SOA-precursor link;
# sulfur is held at Jet-A since the SOA channel is insensitive to it
LTO_SULFUR = [600]
LTO_FARNESANE = ["0.00", "0.50"]           # SAF endpoints at every thrust
LTO_FARNESANE_IDLE = ["0.10", "0.20"]      # SAF gradient filled in at idle

SULFUR = [0, 200, 600, 1200, 3000]      # ppm mass; 600 typical Jet-A, 3000 ASTM cap
FARNESANE = ["0.00", "0.10", "0.20", "0.50"]
SURROGATES = [1, 2, 3, 4, 5]            # 0 is already in the main grid
HUMIDITY = ["0.01", "0.02"]             # 0.00 is the grid default
# (sulfur ppm, farnesane, label) triples that Tier 2 fans out from
REPRESENTATIVE = [(0, "0.50", "saf"), (600, "0.10", "jeta"), (3000, "0.10", "highs")]
TIMES_OF_DAY = ["0.0", "6.0", "12.0", "18.0"]
GEOMETRIES = [("45.0", 172, "n45summer"), ("45.0", 355, "n45winter"), ("0.0", 81, "eq")]


def state_file(outdir, farnesane, name, eq=EQ):
    # must match cac/combustor.py combustor_atm_sim naming exactly
    suffix = f"-{name}" if name else ""
    return os.path.join(STUDY, outdir,
                        f"thermo-states-{float(eq):.1f}-{float(farnesane):.2f}{suffix}.yaml")


def case(outdir, farnesane, name, extra, eq=EQ, base=None):
    args = ["--equiv_ratio", eq, "--farnesane", farnesane, "--outdir", outdir,
            "--name", name] + (BASE if base is None else base) + extra
    return {"label": f"{outdir.replace('/', '-')}-{name}-fp{farnesane}",
            "args": args, "state": state_file(outdir, farnesane, name, eq=eq)}


def build_lto_cases():
    """LTO tier: thrust sweep at sea level, where combustion is incomplete at low
    power (EDB idle CO 17.9 g/kg) and unburned organics are expected -- the
    counterpart to the cruise tier, where the exhaust is fully burned."""
    cases = []
    for tf, lab in LTO_THRUST:
        for fp in LTO_FARNESANE:
            cases.append(case("lto", fp, f"{lab}-s600",
                              ["--thrust", tf, "--sulfur", "600"],
                              eq=EQ_PZ, base=LTO_BASE))
    # fill in the SAF gradient at idle, where the SOA channel is strongest
    for fp in LTO_FARNESANE_IDLE:
        cases.append(case("lto", fp, "idle-s600",
                          ["--thrust", "0.07", "--sulfur", "600"],
                          eq=EQ_PZ, base=LTO_BASE))
    return cases


def build_cases():
    tier1, tier2 = [], []
    # --- Tier 1: fuel composition -------------------------------------------
    for s in SULFUR:
        for fp in FARNESANE:
            tier1.append(case("tier1", fp, f"s{s}", ["--sulfur", str(s)]))
    # surrogate sensitivity at Jet-A baseline
    for i in SURROGATES:
        tier1.append(case("tier1", "0.10", f"s600-sur{i}",
                          ["--sulfur", "600", "--surrogate", str(i)]))
    # humidity sensitivity at Jet-A baseline
    for w in HUMIDITY:
        tier1.append(case("tier1", "0.10", f"s600-h2o{w}",
                          ["--sulfur", "600", "--h2o", w]))
    # --- Tier 2: plume-only restarts ----------------------------------------
    # restart reads short-term-states-<eq>-<fp><name>.hdf5 from --restdir, so the
    # case name must match its Tier-1 source; variants are separated by outdir
    for s, fp, lab in REPRESENTATIVE:
        src_name = f"s{s}"
        for tod in TIMES_OF_DAY:
            tier2.append(case(f"tier2/tod{tod.split('.')[0]}", fp, src_name,
                              ["--sulfur", str(s), "--restdir", "tier1", "--stime", tod]))
        for lat, day, glab in GEOMETRIES:
            tier2.append(case(f"tier2/{glab}", fp, src_name,
                              ["--sulfur", str(s), "--restdir", "tier1",
                               "--latitude", lat, "--start_day", str(day)]))
    return tier1, tier2


def run_case(c):
    if os.path.isfile(c["state"]):
        return (c["label"], "skipped", 0.0)
    os.makedirs(os.path.join(STUDY, c["args"][c["args"].index("--outdir") + 1]),
                exist_ok=True)
    log = os.path.join(LOGS, f"{c['label']}.log")
    combustor = os.path.join(os.path.dirname(sys.executable), "combustor")
    if not os.path.isfile(combustor):
        combustor = "combustor"
    t0 = time.time()
    with open(log, "w") as f:
        p = subprocess.run([combustor] + c["args"], cwd=STUDY, stdout=f,
                           stderr=subprocess.STDOUT)
    dt = time.time() - t0
    ok = p.returncode == 0 and os.path.isfile(c["state"])
    return (c["label"], "ok" if ok else f"FAILED(rc={p.returncode})", dt)


def run_pool(cases, workers, tag):
    done = failed = skipped = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_case, c): c for c in cases}
        for fut in as_completed(futs):
            label, status, dt = fut.result()
            if status == "skipped":
                skipped += 1
            elif status == "ok":
                done += 1
            else:
                failed += 1
            print(f"[{tag} {done+failed+skipped}/{len(cases)}] {label}: {status} "
                  f"({dt/60:.1f} min)", flush=True)
    print(f"{tag} complete: {done} ok, {skipped} skipped, {failed} failed", flush=True)
    return failed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4,
                    help="max 4; more has caused kernel panics on this machine")
    ap.add_argument("--tier", choices=("1", "2", "lto"), default=None)
    ap.add_argument("--dry-run", action="store_true")
    opts = ap.parse_args()
    if opts.workers > 4:
        ap.error("refusing to exceed 4 workers (see module docstring)")
    os.makedirs(LOGS, exist_ok=True)
    tier1, tier2 = build_cases()
    lto = build_lto_cases()
    print(f"tier1: {len(tier1)} full runs, lto: {len(lto)} runs, "
          f"tier2: {len(tier2)} restarts (existing outputs are skipped)", flush=True)
    if opts.dry_run:
        for c in tier1 + lto + tier2:
            mark = "SKIP" if os.path.isfile(c["state"]) else "RUN "
            print(f"{mark} {c['label']:<38} {' '.join(c['args'])}")
        return 0
    failures = 0
    if opts.tier in (None, "1"):
        failures += run_pool(tier1, opts.workers, "tier1")
    if opts.tier in (None, "lto"):
        failures += run_pool(lto, opts.workers, "lto")
    if opts.tier in (None, "2"):
        # tier 2 restarts depend on tier 1 outputs existing
        failures += run_pool(tier2, opts.workers, "tier2")
    print(f"CAMPAIGN DONE, total failures: {failures}", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
