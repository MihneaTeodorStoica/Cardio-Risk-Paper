# Neural Emulation of Cardiovascular Risk Calculators

Mihnea-Teodor Stoica, Independent Researcher. This candidate keeps the preprint source, aggregate tables and runnable experiment in one tree. **Not for patient care or live clinical use.**

## Run the synthetic experiment

Use Linux x86-64, Python 3.13 and `uv`:

```sh
uv venv --python 3.13 .venv-research
uv pip sync --require-hashes --only-binary :all: --python .venv-research/bin/python experiments/public_synthetic/requirements.lock
.venv-research/bin/python -m experiments.public_synthetic.run smoke --output /tmp/cardio-smoke
.venv-research/bin/python -m experiments.public_synthetic.run run --output /tmp/cardio-run
```

Use absent or empty output paths. The smoke tests execution; it is not evidence for the manuscript. The full command fits and evaluates a separate three-task synthetic experiment and writes aggregate CSV/JSON files, not study records or weights. See the [experiment protocol](experiments/public_synthetic/protocol.json) and [external notices](docs/third-party.md).

## Verify the tables and rebuild the preprint

```sh
.venv-research/bin/python -m experiments.public_synthetic.report verify --root .
uv venv --python 3.13 .venv-paper
uv pip sync --require-hashes --only-binary :all: --python .venv-paper/bin/python paper/requirements.lock
.venv-paper/bin/python paper/render.py --format arxiv --output /tmp/cardio-paper/Cardio_Risk.pdf
```

The `arxiv` format writes a local TeX archive and PDF; it does not upload anything. It needs TeX Live 2025 with `latexmk`, `pdflatex`, and `savetrees`. The paper build does not use participant files, the historical teacher or model checkpoints. The historical 32-task study cannot be rerun with this companion: the exact teacher, calibrations, original records and checkpoints require separate access.

The source files marked `SPDX-License-Identifier: MIT` use the MIT terms in `LICENSE`. No manuscript, aggregate, or third-party reuse license is granted by that notice. The BioMed Central citation style is a separately attributed CC BY-SA 3.0 file; it controls only citation formatting.
