# Neural Emulation of Cardiovascular Risk Calculators

This repository publishes a preprint by Mihnea-Teodor Stoica, its supporting tables, and a runnable benchmark. The study asks whether a neural network can match the outputs of existing cardiovascular risk calculators while using less time or space. It compares software outputs, not predictions against observed patient outcomes. **Not for patient care or live clinical use.**

[Read the published PDF](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/download/v1.0.0/Cardio_Risk.pdf) · [Browse the manuscript source](paper/manuscript.md) · [Download the `v1.0.0` release files](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/tag/v1.0.0)

## What you can do here

| Goal | What is available |
| --- | --- |
| Check the published numbers | The [earlier 32-calculator results](paper/tables/historical-ledger.csv) and [three-calculator benchmark results](paper/tables/public-synthetic/) are available as summary tables. The verifier checks file integrity and whether counts and statistics agree within those tables. It does not recompute the results from individual records. |
| Build the paper | The manuscript, tables, figures, and rendering scripts are included. The build does not need any study records or trained models. |
| Run a fresh experiment | The [benchmark guide](experiments/public_synthetic/README.md) shows how to compare exact calculations with neural approximations for PREVENT-ASCVD, QRISK3, and SMART2 using generated inputs only. |

The paper reports two experiments. The earlier one covers 32 calculators and is available here as tables and figures, not as a runnable experiment. Its original calculator software and settings, prepared inputs and their provenance, and fitted models are not included. Downloading the public NHANES survey files does not replace those materials. The runnable three-calculator benchmark uses different software and generated inputs, so it does not reproduce the earlier results. No other repository or account is needed for the commands below.

## Get the files

The published PDF and its exact source are preserved in `v1.0.0`. To use the current documentation with the repository files:

```sh
git clone https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper.git
cd Cardio-Risk-Paper
```

To check out the exact published source instead, add `--branch v1.0.0` to `git clone`. Run commands from the repository root. The environment documented here is Linux x86-64 with CPython 3.13 and [`uv`](https://docs.astral.sh/uv/getting-started/installation/).

## Verify the included tables

```sh
uv run --no-project --python 3.13 python -m experiments.public_synthetic.report verify --root .
```

This check needs only the Python standard library. It does not run calculators or train models.

## Rebuild the paper

```sh
build=$(mktemp -d)
uv venv --python 3.13 "$build/venv"
uv pip sync --require-hashes --only-binary :all: --python "$build/venv/bin/python" paper/requirements.lock
"$build/venv/bin/python" paper/render.py --format typst --output "$build/Cardio_Risk.pdf"
printf '%s\n' "$build/Cardio_Risk.pdf"
```

To use the same LaTeX build as the published PDF and produce a standalone TeX source archive, install TeX Live 2025 with `latexmk`, `pdflatex`, and `savetrees`, then use `--format arxiv` instead of `--format typst`. Both commands write local files only.

## Licensing

The [MIT license](LICENSE) applies to source files marked `SPDX-License-Identifier: MIT`. It does not grant reuse rights for the manuscript, summary tables, or third-party materials. See the [`v1.0.0` rights inventory](docs/rights.tsv) and [dependency notices](docs/third-party.md).
