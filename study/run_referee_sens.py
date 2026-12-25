"""Referee-hardening sensitivity runs (2026-08-27), two sequential phases.

Phase 1 - engine-exit HONO/OH seeding (cruise plume restarts from tier1, ~30
min each): brackets the nitrogen-acid-dominance claim against the missing
combustor HONO pathway (Tremmel-consistent seeds).
Phase 2 - idle surrogate sensitivity (full-MCM LTO runs, hours each): tests
whether the 84% SAF blend response at idle survives a different surrogate
(S2: toluene-bearing; S5: ethyl/propylbenzene aromatics).

Machine rules honored: phases run sequentially, 2 workers max, skip-if-exists.
"""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

STUDY = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(STUDY, "logs-condensables")
FMODEL = os.path.join(STUDY, "..", "cac", "data", "combustor-sox-nox.yaml")
FULLMCM = os.path.join(STUDY, "..", "cac", "data", "fullmcm.yaml")

CRUISE = ["--equiv_ratio", "0.31", "--farnesane", "0.10", "--name", "s600",
          "--thrust", "0.554", "--emodel", "5B", "--total_phi",
          "--complex_ambient", "--fmodel", FMODEL, "--sulfur", "600",
          "--restdir", "tier1"]
PHASE1 = [
    ("sens-exit/f01",    CRUISE + ["--exit_hono", "0.01"],                    "0.3-0.10-s600"),
    ("sens-exit/f03",    CRUISE + ["--exit_hono", "0.03"],                    "0.3-0.10-s600"),
    ("sens-exit/oh8",    CRUISE + ["--exit_oh", "8.0"],                       "0.3-0.10-s600"),
    ("sens-exit/f03oh8", CRUISE + ["--exit_hono", "0.03", "--exit_oh", "8.0"], "0.3-0.10-s600"),
]
LTO = ["--equiv_ratio", "1.77", "--thrust", "0.07", "--emodel", "7B",
       "--complex_ambient", "--fmodel", FMODEL, "--amodel", FULLMCM,
       "--sulfur", "600"]
PHASE2 = [
    ("lto-surro", LTO + ["--surrogate", "2", "--farnesane", "0.00", "--name", "idle-s600-sur2"], "1.8-0.00-idle-s600-sur2"),
    ("lto-surro", LTO + ["--surrogate", "2", "--farnesane", "0.50", "--name", "idle-s600-sur2"], "1.8-0.50-idle-s600-sur2"),
    ("lto-surro", LTO + ["--surrogate", "5", "--farnesane", "0.00", "--name", "idle-s600-sur5"], "1.8-0.00-idle-s600-sur5"),
    ("lto-surro", LTO + ["--surrogate", "5", "--farnesane", "0.50", "--name", "idle-s600-sur5"], "1.8-0.50-idle-s600-sur5"),
]


def run_case(outdir, args, stem):
    state = os.path.join(STUDY, outdir, f"thermo-states-{stem}.yaml")
    label = f"{outdir.replace('/', '-')}-{stem}"
    if os.path.isfile(state):
        return label, "skipped", 0.0
    os.makedirs(os.path.join(STUDY, outdir), exist_ok=True)
    combustor = os.path.join(os.path.dirname(sys.executable), "combustor")
    t0 = time.time()
    with open(os.path.join(LOGS, f"{label}.log"), "w") as f:
        p = subprocess.run([combustor, "--outdir", outdir] + args, cwd=STUDY,
                           stdout=f, stderr=subprocess.STDOUT)
    ok = p.returncode == 0 and os.path.isfile(state)
    return label, "ok" if ok else f"FAILED(rc={p.returncode})", time.time() - t0


def run_phase(cases, tag):
    failed = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_case, *c) for c in cases]
        for fut in as_completed(futs):
            label, status, dt = fut.result()
            failed += status.startswith("FAILED")
            print(f"[{tag}] {label}: {status} ({dt/60:.1f} min)", flush=True)
    return failed


if __name__ == "__main__":
    os.makedirs(LOGS, exist_ok=True)
    failures = run_phase(PHASE1, "seeding")
    print(f"PHASE 1 done, failures: {failures}", flush=True)
    failures += run_phase(PHASE2, "lto-surrogate")
    print(f"ALL DONE, total failures: {failures}", flush=True)
