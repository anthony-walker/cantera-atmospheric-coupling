"""Parallel campaign runner for the atmospheric paper (single instance).

Reuses the case definitions in study/run_condensables_campaign.py and
study/run_referee_sens.py, plus the ice-saturated humidity case that was added
to the paper by hand. Cruise cases start first; restart cases wait for the
cruise case they restart from. A case counts as done only when the simulation
exited cleanly, all three output files exist, and the plume reached its full
three days, so an interrupted case is always redone.

    python aws/run.py plan | smoke | run | status | reset

reset clears the finished cases so they run again after a change to the
combustor. It keeps the landing-takeoff cases above idle: their organics are
solver noise and the paper gives only an upper bound for them.

Settings: AC_WORKERS (default: one per core, limited to 2.5 GiB each).
"""
import collections
import os
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = ROOT
STUDY = os.path.join(REPO, "study")
LOGS = os.path.join(ROOT, "logs", "atmos")
sys.path.insert(0, STUDY)
FMODEL = os.path.join(REPO, "cac", "data", "combustor-sox-nox.yaml")


def tool(module, func):
    """Command for one of the package's entry points, run from this checkout."""
    return [sys.executable, "-c", f"from cac.{module} import {func} as f; f()"]

Case = collections.namedtuple("Case", "group label args outdir stem needs")


def build():
    import run_condensables_campaign as rc
    import run_referee_sens as rs

    def stem(state):
        return os.path.basename(state)[len("thermo-states-"):-len(".yaml")]

    def conv(group, c):
        a = c["args"]
        out = a[a.index("--outdir") + 1]
        needs = f"tier1/{stem(c['state'])}" if "--restdir" in a else None
        return Case(group, c["label"], a, out, stem(c["state"]), needs)

    tier1, tier2 = rc.build_cases()
    tier1.append(rc.case("tier1", "0.10", "s600-h2o0.0001",
                         ["--sulfur", "600", "--h2o", "0.0001"]))
    # a few cruise cases run for most of a day, so they start first
    cases = [conv("tier1", c) for c in tier1]
    cases += [conv("lto", c) for c in rc.build_lto_cases()]
    for out, args, st in rs.PHASE2:
        cases.append(Case("lto-surro", f"{out}-{st}", ["--outdir", out] + args, out, st, None))
    cases += [conv("tier2", c) for c in tier2]
    for out, args, st in rs.PHASE1:
        cases.append(Case("sens-exit", f"{out.replace('/', '-')}-{st}",
                          ["--outdir", out] + args, out, st, f"tier1/{st}"))
    return cases


def key(c):
    return f"{c.outdir}/{c.stem}"


def marker(c):
    return os.path.join(LOGS, c.label + ".done")


def problem(c):
    """None if the outputs are complete, else why not."""
    import h5py
    d = os.path.join(STUDY, c.outdir)
    if not os.path.isfile(os.path.join(d, f"thermo-states-{c.stem}.yaml")):
        return "no thermo-states file"
    for kind in ("short", "long"):
        f = os.path.join(d, f"{kind}-term-states-{c.stem}.hdf5")
        if not os.path.isfile(f):
            return f"no {kind}-term file"
        with h5py.File(f, "r") as h:
            t = float(h["time"][-1])
    return None if t >= 0.999 * 3 * 86400 else f"stopped early at {t / 3600:.1f} h of 72 h"


def run_case(c):
    os.makedirs(os.path.join(STUDY, c.outdir), exist_ok=True)
    t0 = time.time()
    with open(os.path.join(LOGS, c.label + ".log"), "w") as f:
        rc = subprocess.run(tool("combustor", "run_combustor_atm_sim") + c.args, cwd=STUDY,
                            stdout=f, stderr=subprocess.STDOUT).returncode
    why = f"exit code {rc}" if rc else problem(c)
    if why is None:
        open(marker(c), "w").write(f"{(time.time() - t0) / 60:.1f} min\n")
    return why, (time.time() - t0) / 60


def reset(cases):
    """Remove results and done markers, except for the cases above idle."""
    keep = [c for c in cases if c.group == "lto" and "idle" not in c.stem]
    redo = [c for c in cases if c not in keep]
    for c in redo:
        d = os.path.join(STUDY, c.outdir)
        for name in (f"thermo-states-{c.stem}.yaml", f"short-term-states-{c.stem}.hdf5",
                     f"long-term-states-{c.stem}.hdf5"):
            if os.path.exists(os.path.join(d, name)):
                os.remove(os.path.join(d, name))
        if os.path.exists(marker(c)):
            os.remove(marker(c))
    for name in ("verify_combustor", "verify_box_model", "verify_atmosphere"):
        if os.path.exists(os.path.join(LOGS, name + ".done")):
            os.remove(os.path.join(LOGS, name + ".done"))
    kept = [c.label for c in keep if os.path.exists(marker(c))]
    with open(os.path.join(LOGS, "reset.txt"), "a") as f:
        f.write(f"{time.strftime('%F %T')} reset; kept from an earlier commit: {', '.join(kept)}\n")
    print(f"{len(redo)} cases and the validation will run again; kept {len(kept)}: {', '.join(kept)}")
    return 0


def workers():
    if os.environ.get("AC_WORKERS"):
        return int(os.environ["AC_WORKERS"])
    mem = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024**3
    return max(1, min(os.cpu_count(), int((mem - 4) / 2.5)))


def verify(n):
    """Validation figures for the appendix: engine data, box model, MCM."""
    env = dict(os.environ, CAC_VERIFY_WORKERS=str(n))
    bad = 0
    for name, func, extra in (
            ("verify_combustor", "combustor_verification", ["--regenerate", "--fmodel", FMODEL]),
            ("verify_box_model", "mixing_box_model_verification", []),
            ("verify_atmosphere", "mcm_verification", [])):
        done = os.path.join(LOGS, name + ".done")
        if os.path.exists(done):
            continue
        t0 = time.time()
        with open(os.path.join(LOGS, name + ".log"), "w") as f:
            rc = subprocess.run(tool("verification", func) + extra, cwd=STUDY, env=env,
                                stdout=f, stderr=subprocess.STDOUT).returncode
        # the combustor check swallows a failed thrust level, so read its log
        failed = rc or "Failed for Thrust-level" in open(f.name).read()
        print(f"[{time.strftime('%F %T')}] {name}: {'FAILED' if failed else 'ok'} "
              f"({(time.time() - t0) / 60:.1f} min)")
        if failed:
            bad += 1
        else:
            open(done, "w").close()
    return bad


def execute(cases, n):
    done = {key(c) for c in cases if os.path.exists(marker(c))}
    todo = [c for c in cases if key(c) not in done]
    print(f"{len(cases)} cases: {len(done)} done, {len(todo)} to run, {n} at a time")
    failed, running = set(), {}
    with ThreadPoolExecutor(n) as ex:
        while todo or running:
            for c in [c for c in todo if c.needs in failed]:
                todo.remove(c)
                failed.add(key(c))
                print(f"  {c.label}: NOT RUN, its source case failed")
            ready = [c for c in todo if c.needs is None or c.needs in done]
            for c in ready[:n - len(running)]:
                todo.remove(c)
                running[ex.submit(run_case, c)] = c
            if not running:
                for c in todo:
                    print(f"  {c.label}: NOT RUN, source case {c.needs} is missing")
                    failed.add(key(c))
                break
            for fut in wait(running, return_when=FIRST_COMPLETED).done:
                c = running.pop(fut)
                why, minutes = fut.result()
                (failed if why else done).add(key(c))
                print(f"[{time.strftime('%F %T')}] {len(done)}/{len(cases)} {c.label}: "
                      f"{'FAILED, ' + why if why else 'ok'} ({minutes:.1f} min)")
    return len(failed)


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd not in ("plan", "smoke", "run", "status", "reset"):
        print(__doc__)
        return 2
    os.makedirs(LOGS, exist_ok=True)
    cases = build()
    if cmd == "plan":
        for c in cases:
            print(f"{c.group:10} {c.label:45} {'after ' + c.needs if c.needs else ''}")
        print(len(cases), "cases,", workers(), "at a time on this machine")
        return 0
    if cmd == "status":
        for g in dict.fromkeys(c.group for c in cases):
            sub = [c for c in cases if c.group == g]
            print(f"{g:10} {sum(os.path.exists(marker(c)) for c in sub)}/{len(sub)} done")
        return 0
    if cmd == "reset":
        return reset(cases)
    if cmd == "smoke":
        # one cruise case and one restart from it: fuel, plume, files, dependency
        first = next(c for c in cases if c.label == "tier1-s600-fp0.10")
        second = next(c for c in cases if c.group == "tier2" and c.needs == key(first))
        return int(execute([first, second], 1) > 0)
    n = workers()
    bad = verify(n)
    bad += execute(cases, n)
    print(f"campaign finished; problems: {bad}")
    return int(bad > 0)


if __name__ == "__main__":
    sys.stdout.reconfigure(line_buffering=True)
    sys.exit(main())
