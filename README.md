# Neural Emulation of Cardiovascular Risk Calculators

Mihnea-Teodor Stoica, Independent Researcher. **Not for patient care or live clinical use.**

For the published version, use the [immutable `v1.0.0` release](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/tag/v1.0.0) or clone its tag (`ffd1178222aac8d41d125e02e7e655efaccf5418`):

```sh
git clone --branch v1.0.0 --depth 1 https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper.git
cd Cardio-Risk-Paper
```

To check a local review candidate instead, start at the root of that candidate's working tree. The commands below work in either checkout; a candidate PDF is not the published PDF. Use Linux x86-64, CPython 3.13 and `uv`. The two dependency locks pin wheel hashes, including `cvd-risk==2.1.2` for the experiment.

## Rebuild the PDF and verify aggregate evidence

```sh
scratch=$(mktemp -d)
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1
uv venv --python 3.13 "$scratch/risk-research"
uv pip sync --require-hashes --only-binary :all: --python "$scratch/risk-research/bin/python" experiments/public_synthetic/requirements.lock
"$scratch/risk-research/bin/python" -m experiments.public_synthetic.report verify --root .
uv venv --python 3.13 "$scratch/risk-paper"
uv pip sync --require-hashes --only-binary :all: --python "$scratch/risk-paper/bin/python" paper/requirements.lock
"$scratch/risk-paper/bin/python" paper/render.py --format arxiv --output "$scratch/risk-paper-output/Cardio_Risk.pdf"
```

The `arxiv` format writes a local PDF and standalone TeX source archive; it does not upload anything. The archive build requires TeX Live 2025 with `latexmk`, `pdflatex`, and `savetrees`. It uses frozen aggregate evidence, not participant files, the historical teacher or model checkpoints. A passing aggregate check confirms file integrity and internal numerical consistency; it does not independently reproduce the underlying data or historical experiment.

## Rerun the three-task synthetic benchmark

Use the research environment and `$scratch` from the first section. Run from the checkout root and keep generated outputs separate from the tracked tables:

```sh
smoke="$scratch/risk-smoke-check"
full="$scratch/full-check"
mkdir -p "$smoke/experiments" "$full/experiments"
cp -R experiments/public_synthetic "$smoke/experiments/"
cp -R experiments/public_synthetic "$full/experiments/"
py="$scratch/risk-research/bin/python"
"$py" -m experiments.public_synthetic.run smoke --output "$smoke/paper/tables/public-synthetic"
"$py" -m experiments.public_synthetic.report verify --root "$smoke"
"$py" -m experiments.public_synthetic.run run --output "$full/paper/tables/public-synthetic"
"$py" -m experiments.public_synthetic.report verify --root "$full"
```

Use absent or empty output paths. The smoke tests execution, not manuscript results. The full run fits and evaluates PREVENT-ASCVD, QRISK3 and SMART2 on separately designed synthetic inputs. Each command writes `coverage.csv`, `fidelity.csv`, `thresholds.csv`, `timing.csv`, `sizes.csv` and `run_manifest.json`, not study records or weights. See the [original run manifest](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/blob/v1.0.0/paper/tables/public-synthetic/run_manifest.json) for execution identities and seed order (0, 1, 2; seed 0 is representative), the [experiment protocol](experiments/public_synthetic/protocol.json), and [external notices](docs/third-party.md). Timing is host-dependent. The candidate CI checks tracked aggregates, an isolated smoke run and Typst rendering; it does not verify publication latency, the TeX archive or historical replay.

## Historical replay is not publicly available

The historical 32-task runs, including timings and refits, cannot be rerun from this companion. The exact teacher and calibrations, original prepared inputs and lineage, and fitted checkpoints are not included. Downloading the official NHANES survey files does not fill those gaps. See the [published historical aggregate ledger](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/blob/v1.0.0/paper/tables/historical-ledger.csv) for the frozen evidence.

The source files marked `SPDX-License-Identifier: MIT` use the MIT terms in `LICENSE`. No manuscript, aggregate, or third-party reuse license is granted by that notice. The BioMed Central citation style is a separately attributed CC BY-SA 3.0 file; it controls only citation formatting.
