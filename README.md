# One Shared Neural Model for 32 Cardiovascular Risk Calculators

Mihnea-Teodor Stoica's preprint shows that **one jointly trained neural network can emulate all 32 studied 10-year cardiovascular risk calculators**. The same fitted model takes an eligible patient profile and a calculator identifier, covering different settings such as first-event prevention, incident heart failure risk, and recurrent risk in people with established vascular disease. It uses one 1.59 MiB checkpoint instead of 41.03 MiB of separate checkpoints and had lower mean absolute error across tasks in the original broad synthetic panel (0.250 vs. 0.752 percentage points). These results compare calculator outputs, not observed patient outcomes. **Not for patient care or live clinical use.**

[Download the Applied Medical Informatics Word draft](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/latest/download/Cardio_Risk_AMI.docx) · [Journal manuscript source](paper/ami.md) · [Full preprint and study details](paper/manuscript.md)

## What you can do here

| Goal | What is available |
| --- | --- |
| Check the published numbers | The [32-calculator study results](paper/tables/historical-ledger.csv) and [three-calculator benchmark results](paper/tables/public-synthetic/) are available as summary tables. The verifier checks file integrity and whether counts and statistics agree within those tables. It does not recompute the results from individual records. |
| Build the paper | The manuscript, tables, figures, and rendering scripts are included. The build does not need any study records or trained models. |
| Run a fresh experiment | The [benchmark guide](experiments/public_synthetic/README.md) shows how to compare exact calculations with neural approximations for PREVENT-ASCVD, QRISK3, and SMART2 using generated inputs only. |

The main experiment tested all 32 tasks on synthetic inputs and 15 on eligible NHANES 2013–2014 records. It is available here as tables and figures, not as a runnable experiment: the historical fitted model, original calculator software and settings, and prepared inputs and their provenance are not included. The paper also reports large errors on some inputs, risk-band disagreements, and lower end-to-end cost for exact scoring under the historical interface. The runnable three-calculator benchmark uses different software and generated inputs, so it does not reproduce the 32-task results. No other repository or account is needed for the commands below.

## Get the files

The Word draft is formatted as an Original Research article for [Applied Medical Informatics](https://ami.info.umfcluj.ro/index.php/AMI/about/submissions). It is not a journal publication. To use the repository files:

```sh
git clone https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper.git
cd Cardio-Risk-Paper
```

Run commands from the repository root. The environment documented here is Linux x86-64 with CPython 3.13 and [`uv`](https://docs.astral.sh/uv/getting-started/installation/).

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
curl --fail --location https://ami.info.umfcluj.ro/public/public/CoverLetter/ami-template.dotx \
  --output "$build/ami-template.dotx"
"$build/venv/bin/python" -m paper.ami_docx \
  --template "$build/ami-template.dotx" --output "$build/Cardio_Risk_AMI.docx"
```

The journal requests the Word document and its [signed covering letter](https://ami.info.umfcluj.ro/public/public/CoverLetter/ApplMedInform_CoveringLetter.pdf). Before submission, confirm the author declarations and correspondence details. Disclose the earlier GitHub preprint in Comments to the Editor and in the covering letter.

To render the full preprint instead, run `"$build/venv/bin/python" paper/render.py --format typst --output "$build/Cardio_Risk.pdf"`. For a standalone TeX source archive, install TeX Live 2025 with `latexmk`, `pdflatex`, and `savetrees`, then use `--format arxiv` instead of `--format typst`.

## Licensing

The [MIT license](LICENSE) applies to source files marked `SPDX-License-Identifier: MIT`. It does not grant reuse rights for the manuscript, summary tables, or third-party materials. See the [rights inventory](docs/rights.tsv) and [dependency notices](docs/third-party.md).
