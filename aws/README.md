# AWS campaign: engine-to-plume cases

Instance: `m8a.2xlarge` (8 cores, 32 GiB), 64 GB disk. On-Demand, from the AMI below, shutdown behaviour **Stop**.

```bash
git clone --depth 1 https://github.com/anthony-walker/cantera-atmospheric-coupling.git && cd cantera-atmospheric-coupling
bash aws/start.sh smoke        # must pass before the full run
bash aws/start.sh --shutdown   # full run in the background, powers off at the end
bash aws/status.sh             # progress; full log in logs/campaign.log
```

Run `start.sh` again after an interruption or a `git pull` to resume. Results end up
in `results-atmos.zip`; `bash aws/collect.sh` makes a partial one at any time.
Copy it off, then terminate the instance.

After a change to the combustor, `git pull`, run `bash aws/start.sh reset` once, then start
again: it clears everything except the six landing-takeoff cases above idle.

Runs all 67 cases, one per core. `AC_WORKERS` overrides how many run at once.

## AMI

`zip`, and a conda environment named `cantera` holding `numpy scipy "pandas<3" h5py scikit-learn matplotlib click sympy rdkit pubchempy pyyaml
ruamel.yaml requests threadpoolctl`
and Cantera 4.0 built from any branch with the ILUT fill-factor fix (e.g. `adapt-fix`
of `anthony-walker/cantera`; `start.sh` tests for it). Build it with its bundled Eigen and SUNDIALS and with
OpenBLAS: `scons build system_eigen=n system_sundials=n blas_lapack_libs=openblas
blas_lapack_dir=$CONDA_PREFIX/lib boost_inc_dir=$CONDA_PREFIX/include hdf_support=y`.
This repo does not need installing. `start.sh` checks all of this before running.
