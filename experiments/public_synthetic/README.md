# Independent three-task synthetic benchmark

Version 1; protocol frozen 2026-12-11 UTC before new data generation, fitting or timing. Owner: Cardio Risk research author. This is post-study research software for engineering and numerical-fidelity evaluation. **Not for patient care or live clinical use.** No real persons, clinical outcomes, private teacher, frozen training files or historical checkpoints are inputs. Synthetic envelopes are not population priors or complete clinical eligibility rules. This experiment does not reproduce or resolve the original tails, validate a calculator or validate an emulator against events. No named independent clinical/statistical review is claimed.

From the companion root on Linux x86-64:

```sh
uv venv --python 3.13 .venv-research
uv pip sync --require-hashes --only-binary :all: --python .venv-research/bin/python experiments/public_synthetic/requirements.lock
.venv-research/bin/python -m experiments.public_synthetic.run smoke --output /tmp/cardio-smoke
.venv-research/bin/python -m experiments.public_synthetic.run run --output /tmp/cardio-run
```

Use absent or empty output paths. The smoke checks executability only. The six successful outputs are enumerated in `protocol.json`. Thresholds use unrounded percentages (equality enters the upper band); the near-cut stream is enriched and reported separately. An invalid reference result or incomplete broad panel fails the run. Timings are machine-specific; no timing in continuous integration is publication evidence.

The external [PyCVDRisk distribution](https://pypi.org/project/cvd-risk/2.1.2/) is installed unchanged. Its PREVENT and SMART2 package code is MIT; QRISK3 is LGPL-3.0-or-later and retains the [ClinRisk disclaimer](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/src/cvd_risk/qrisk3/qrisk3.py#L1-L21). The wheel, module and tag archive hashes are recorded in the protocol, and all runtime dependencies are locked with artifact hashes. No upstream implementation or coefficient tables are copied into this companion. The SMART2 port uses systolic blood pressure per 10 mmHg. It is not the historical teacher and does not resolve the historical discrepancy with a literal reading of the published supplement.
+
+Documentation correction after the full run: the original README misstated the frozen teacher's SBP transformation. The historical audit records division by ten in the frozen teacher; the disagreement was with the literal supplement. The frozen protocol, code, inputs and results were not changed.
