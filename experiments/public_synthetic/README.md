# Three-calculator benchmark on generated inputs

This experiment compares three ways to return risk scores: run the calculator directly, use one neural network shared across calculators, or use one neural network per calculator. It covers PREVENT-ASCVD, QRISK3, and SMART2. The reference scores come from [PyCVDRisk (`cvd-risk` 2.1.2)](https://pypi.org/project/cvd-risk/2.1.2/). All inputs are generated, not drawn from patient records. The test ranges are not clinical eligibility rules, and the results measure agreement with software, not accuracy against patient outcomes. **Not for patient care or live clinical use.**

This is separate from the preprint's earlier 32-calculator study. It does not use that study's calculator implementation, data, or fitted models. See the [repository overview](../../README.md) for what is available from the earlier study and the [dependency notices](../../docs/third-party.md) for the public comparator's provenance.

## Install

From the repository root on Linux x86-64, use CPython 3.13 and [`uv`](https://docs.astral.sh/uv/getting-started/installation/). The lockfile specifies package versions and hashes.

```sh
scratch=$(mktemp -d)
uv venv --python 3.13 "$scratch/venv"
py="$scratch/venv/bin/python"
uv pip sync --require-hashes --only-binary :all: --python "$py" experiments/public_synthetic/requirements.lock
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1
```

## Run and verify

Start with `mode=smoke` for a small test that exercises the runner. For the full benchmark, run this block again in the same shell with `mode=run`. Use a new scratch directory to repeat a completed run. The commands keep generated files separate from the published tables; the verifier uses the source copy to check the run's file hashes.

```sh
mode=smoke
out="$scratch/$mode"
mkdir -p "$out/experiments"
cp -R experiments/public_synthetic "$out/experiments/"
"$py" -m experiments.public_synthetic.run "$mode" --output "$out/paper/tables/public-synthetic"
"$py" -m experiments.public_synthetic.report verify --root "$out"
printf '%s\n' "$out/paper/tables/public-synthetic"
```

Each run writes five tables (`coverage.csv`, `fidelity.csv`, `thresholds.csv`, `timing.csv`, `sizes.csv`) and `run_manifest.json`. The smoke uses 64 broad test cases per calculator and one model seed. The full benchmark uses 10,000 broad test cases per calculator and fits three model seeds in order: 0, 1, 2. Seed 0 is the main comparison reported in the paper. Compare with the [published tables](../../paper/tables/public-synthetic/) and [run manifest](../../paper/tables/public-synthetic/run_manifest.json). Timing depends on the machine.

The [experiment protocol](protocol.json) defines how inputs are generated, how models are fitted, and what is measured. For PREVENT-ASCVD, an unrounded score exactly at a threshold enters the higher band. Cases sampled specifically near the thresholds are reported separately from the broad test sample.
