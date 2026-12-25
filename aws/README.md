# AWS campaign: engine-to-plume cases

Instance: `m8a.4xlarge` (16 cores, 64 GiB), 60 GB gp3 disk. The 67 cases are
independent apart from restarts, so many run at once (`AC_WORKERS` overrides how many).

## Run it

On a fresh Ubuntu 24.04 x86_64 instance, from the top folder of this repo:

```bash
bash aws/setup_env.sh
```
```bash
bash aws/start.sh smoke
```
```bash
bash aws/start.sh --shutdown
```

Setup builds Cantera in `~/cantera`. If a clone is already there it is reused: the
pinned solver commit is fetched from the `adapt-fix` branch of
`anthony-walker/cantera`, because upstream Cantera does not contain it, and checked
out. For a clone elsewhere: `SC_BUILD_DIR=/path/to/cantera bash aws/setup_env.sh`.

Start the full run only once the smoke test passes. `--shutdown` powers the
instance off at the end; set its shutdown behaviour to **Stop** so the disk survives.

`bash aws/status.sh` shows progress and `logs/campaign.log` is the running log.
Running `start.sh` again after a reboot or failure resumes finished work.
Results are packed into `results-atmos.zip` at the end, or any time with
`bash aws/collect.sh`.

`python aws/run.py plan` lists every case. If earlier summary tables are placed in
`aws/reference-mac/`, `logs/compare-with-mac.txt` reports how far each one moved.
