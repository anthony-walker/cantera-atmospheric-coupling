# AWS campaign: engine-to-plume cases

Instance: `m8a.4xlarge` (16 cores, 64 GiB), 60 GB disk. Ubuntu 24.04 x86_64, On-Demand, shutdown behaviour **Stop**.

```bash
git clone --depth 1 https://github.com/anthony-walker/cantera-atmospheric-coupling.git && cd cantera-atmospheric-coupling
bash aws/setup_env.sh          # once; builds Cantera in ~/cantera, reusing a clone if present
bash aws/start.sh smoke        # must pass before the full run
bash aws/start.sh --shutdown   # full run in the background, powers off at the end
bash aws/status.sh             # progress; full log in logs/campaign.log
```

Run `start.sh` again after an interruption or a `git pull` to resume. Results end up
in `results-atmos.zip`; `bash aws/collect.sh` makes a partial one at any time.
Copy it off, then terminate the instance.

Runs all 67 cases, one per core. `AC_WORKERS` overrides how many run at once.
