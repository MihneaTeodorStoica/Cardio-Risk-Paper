---
title: One Shared Neural Model for 32 Cardiovascular Risk Calculators
author: Mihnea-Teodor STOICA
subtitle: 'Liceul Teoretic International de Informatica Bucuresti. Correspondence: <stoicamihnea2009@gmail.com>'
lang: en-US
csl: nlm-citation-sequence-brackets-year-only-no-issue.csl
---

# Abstract {.unnumbered}

**Aim:** To determine whether one fitted neural network can emulate 32 cardiovascular risk calculators that address different endpoints and eligible populations. **Materials and Methods:** A calculator identifier and a patient profile conditioned a shared network trained against frozen 10-year calculator scores. We compared it with separately fitted models on two broad synthetic panels and assessed agreement at the 3%, 5%, and 10% base PREVENT-ASCVD cuts on eligible public survey records. End-to-end timing and installation size were measured against exact scoring. A separate three-calculator synthetic experiment tested learned routes that did not call the reference at inference. **Results:** One model covered all 32 tasks in both broad panels. In the original panel, equal-task mean absolute error was 0.250 percentage points for the shared model versus 0.752 for separate models, with checkpoint sizes of 1.59 versus 41.03 MiB. Maximum errors for QRISK3 and SMART2 were 37.393 and 23.899 percentage points, respectively. Base PREVENT-ASCVD bands differed for 29 of 2,920 eligible participants in the primary survey comparison. Exact scoring was faster and smaller end to end under the original 32-task interface. In the separate three-task experiment, the shared route reduced the 95th-percentile latency for batches of 1,024 mixed requests, but band disagreements persisted. **Conclusions:** A single fitted model can emulate all studied calculators without separate fitted weights. The results demonstrate software score approximation across tasks, not clinical validity or suitability for patient care.

**Keywords:** Cardiovascular Diseases; Neural Networks, Computer; Risk Assessment; Computer Simulation; Benchmarking

# Introduction {.unnumbered}

Cardiovascular risk calculators estimate different endpoints in populations with different eligibility rules. The PREVENT equations distinguish first atherosclerotic cardiovascular disease (ASCVD), incident heart failure, and total cardiovascular disease. SCORE2-Diabetes applies to people with type 2 diabetes, and SMART2 estimates recurrent ASCVD in people with established vascular disease [@prevent; @score2diabetes; @smart2]. These differences persist even when exact equations share a software interface.

Multi-task learning shares fitted parameters across related tasks [@multitask]. Here the targets were fixed calculator outputs, not observed clinical events. We asked whether one task-conditioned neural network can emulate 32 named 10-year calculators and use less checkpoint storage than separate learned models. We also examined whether checkpoint savings translated to a smaller or faster complete scoring route, and whether numerical errors changed base PREVENT-ASCVD score bands.

# Materials and Methods {.unnumbered}

## Historical 32-calculator experiment {.unnumbered}

The reference was the unrounded 10-year percentage returned by a named task in a frozen version of `cardioscore`. The calculator source and regional calibration resources were identified by SHA-256 hashes. Unsupported inputs did not receive a score. The audit agreed on tested PREVENT variants, including corrected glycated hemoglobin terms in the add-on and full equations; that correction did not change the base equation [@preventcorrection]. The frozen SMART2 implementation divided systolic blood pressure by ten. The main article supports effects per 10 mm Hg, but an independent reproduction from its Supplementary Table 2 alone disagreed in both audit cases. The author's calculator required credentials, so numerical parity was not established [@smart2]. For SMART2, error therefore means disagreement with the frozen implementation only.

Training examples paired covariates from the National Health and Nutrition Examination Survey (NHANES) 2017–March 2020 or synthetic cases with a task identifier and its exact score [@nhanes2017]. The shared fit used task and category embeddings, a signed-log input basis, a common width-256 backbone with three residual blocks, and one bounded percentage output. We minimized squared error (maximum 150 epochs, patience 20, batch size 2,048). The same seed-0 checkpoint served every task. Separate learned baselines used CatBoost [@catboost]. Neither confirmation panel could promote a different checkpoint.

Two broad synthetic panels (seeds 20261130 and 20261201) assessed fidelity across all 32 tasks. The second started with 66,667 candidates per task, removed overlap with previous task-feature and lineage records, and kept up to 10,000 scored cases per task. Shortfalls were not filled. We report the equally weighted mean of task mean absolute errors (MAEs), task 99th-percentile absolute error (P99), observed maxima, and inclusive error counts at or above 5 and 10 percentage points (pp). The panels are reported separately and do not estimate patient-level error frequencies.

Five paired targeted refits used identical validation rows. For QRISK3 and base PREVENT-ASCVD, the targeted arm replaced two equal strata of synthetic training cases with unused high-error cases and with extreme or near-cut cases. To qualify, a refit had to improve QRISK3 P99 without worsening survey macro-MAE, worst-task synthetic P99, or primary score-band disagreement, and meet the prespecified thresholds relative to the historical model.

## Survey score-band agreement {.unnumbered}

The primary base PREVENT-ASCVD comparison used one row per eligible NHANES 2013–2014 participant [@nhanes2013]. Domain limits were age 30–79 years, systolic blood pressure 90–200 mm Hg, total cholesterol 130–320 and high-density lipoprotein cholesterol 20–100 mg/dL, and body mass index at least 18.5 and below 40 kg/m². In NHANES 2021–2023, blood pressure was measured by oscillometry and medication names were not released, so the comparison was limited to documented prescription nonuse [@nhanes2021]. Unknown disease or medication history was not treated as absence.

We assigned unrounded scores to bands using 3%, 5%, and 10% cuts, with equality assigned to the upper band [@dyslipidemia2026]. Disagreement was unweighted. We used 2,000 participant-component bootstrap draws (seed 20261130) to obtain 95% percentile confidence intervals. On a common subset with both measured laboratory values, we also compared exact base with exact full PREVENT-ASCVD and emulated full with exact full. The full equation used the frozen missing-value rule for the social deprivation index. Band agreement is not agreement on treatment or clinical outcomes.

We used public-use survey files under the National Center for Health Statistics data-use terms and did not recruit or contact participants [@nhanesdua]. Only aggregate results are reported. No project-specific institutional ethics determination was obtained for the secondary analysis, and no exemption is claimed.

## Full-route benchmarking and three-calculator experiment {.unnumbered}

The 32-task full route prepared requests, ran exact eligibility and scoring, and returned results. The learned routes added feature preparation and inference. On one thread of an Intel Core i9-13980HX (Linux x86-64, Python 3.13.15), we timed named base PREVENT-ASCVD and mixed-task workloads, with 30 warm calls or three fresh cold starts per condition. A separate cached-kernel boundary excluded routing and preparation and is not reported as service latency. Installed sizes included regular dependency files and checkpoints, but not bootstrap tools, bytecode, or caches.

In the separate synthetic experiment, PyCVDRisk 2.1.2 supplied exact targets for base PREVENT-ASCVD, QRISK3, and SMART2 [@pycvdrisk]. Task-specific generated inputs were disjoint across training and test streams (seeds 20261212 and 20261213; 16,384 training and 10,000 broad test cases per task). A separate PREVENT near-cut panel sampled up to 1,000 cases per cut within 0.25 pp. The shared network used a task indicator and task-local feature blocks. The separate networks used only their own task's block. Both used two 64-unit rectified linear hidden layers, training-only scaling, and Adam for 40 epochs. Seed 0 was fixed as representative. For the shared-minus-separate MAE contrast, the 95% percentile interval used 2,000 paired within-task bootstrap draws.

All routes parsed the same ordered records and rejected unsupported task names and out-of-contract values. Learned routes did not call the reference at inference. We measured warm wall time from deserialized records to ordered results on the same processor and one thread (five warmups and 30 rounds per workload in each of 10 fresh processes; rotated route order). The matched installations included NumPy in all arms, PyCVDRisk only for exact, and numeric model files only for learned routes. These synthetic input ranges are engineering test conditions, not clinical eligibility rules.

# Results {.unnumbered}

## Coverage and numerical fidelity {.unnumbered}

The same fitted network produced scores for all 32 tasks in both broad synthetic panels (306,636 and 306,769 scored task rows, respectively). In the original panel, the equal-task MAE was 0.250 pp with the shared model and 0.752 pp with the separate models. The shared model occupied 1.59 MiB, compared with 41.03 MiB for all separate checkpoints combined. NHANES 2013–2014 supported 15 of the 32 tasks, so evidence of coverage across all tasks comes from synthetic testing.

Table 1 shows the error tails of QRISK3 and SMART2. The confirmation panel had a lower SMART2 P99 but a larger observed maximum. Neither panel establishes a population worst case. Follow-on targeted data selection lowered QRISK3 P99 in two of five paired refits, but no pair met the full promotion rule for fidelity and agreement. The representative checkpoint was unchanged.

Table 1. Absolute errors of the shared model for QRISK3 and SMART2 in the broad synthetic panels

| Panel and calculator | Scored n | P99 / max, pp | ≥5 pp, n (%) | ≥10 pp, n (%) |
|:----------------------------|-----------:|------------------:|----------------:|-----------------:|
| Original QRISK3 | 9,450 | 4.664 / 37.393 | 76 (0.804) | 13 (0.138) |
| Original SMART2 | 9,469 | 3.048 / 23.899 | 23 (0.243) | 6 (0.063) |
| Confirmation QRISK3 | 9,464 | 4.406 / 35.077 | 57 (0.602) | 12 (0.127) |
| Confirmation SMART2 | 9,418 | 2.866 / 30.994 | 16 (0.170) | 6 (0.064) |

## PREVENT-ASCVD band agreement {.unnumbered}

In NHANES 2013–2014, 29 of 2,920 eligible participants changed band (0.99%; 95% confidence interval, 0.65–1.37%). All changes were upward, and exact scores lay within 0.25 pp of the crossed cut. In the NHANES 2021–2023 prescription-nonuse subset, 7 of 1,039 changed band (0.67%; 95% confidence interval, 0.19–1.15%), also all upward. On 2,908 primary participants with both laboratory values, switching from exact base to exact full moved 284 bands (9.77%); emulating full relative to exact full moved 27 (0.93%). These comparisons have different eligibility rules and are not estimates for a common population.

## End-to-end cost {.unnumbered}

In the historical 32-task benchmark, exact scoring was faster and smaller end to end. Table 2 shows the warm 95th-percentile latency for mixed batches of 1,024 requests and the total installed footprint. The 25.78-fold reduction in checkpoint size did not translate to a smaller complete installation than exact scoring.

In the separate three-task experiment, the equal-task shared-minus-separate MAE difference was −0.929 pp (paired synthetic-row 95% confidence interval, −0.946 to −0.913). Shared-model PREVENT bands differed in 568 of 10,000 broad cases. In the enriched near-cut panel, the model crossed the selected cut in 343 of 1,000 (3%), 382 of 1,000 (5%), and 421 of 1,000 (10%). These frequencies are not population estimates. The shared route was faster than exact for four of five measured workloads, not all five. Both learned routes were smaller than exact within that contract (Table 2).

Table 2. Warm 95th-percentile latency for mixed batches of 1,024 and total installed size

| Experiment and measure | Exact | Shared | Separate |
|:-------------------------------------------|----------------:|----------------:|----------------:|
| Historical, latency (ms) | 120.06 | 151.21 | 411.03 |
| Historical, size (MiB) | 93.11 | 973.32 | 628.33 |
| Three-task, latency (ms) | 3.96 | 3.08 | 2.98 |
| Three-task, size (MiB) | 56.02 | 53.87 | 53.94 |

# Discussion {.unnumbered}

One jointly trained network represented all 32 studied scoring functions. The calculator identifier conditioned a single fitted parameter set rather than selecting a model. This setup can serve requests for different endpoints and eligible populations with one checkpoint. It does not choose a calculator, combine scores, or broaden any calculator's eligibility rules.

The benefit depended on the system boundary. Under the historical interface, learned routes still invoked the exact calculators, so the costs of learned inference were additive. The narrower three-task experiment showed that a route without exact calls can change the cost ranking, but errors persisted and neither the input contract nor the result generalizes to all 32 tasks. The lower average error also did not rule out large individual disagreements. In particular, selection on a high percentile alone would miss the increase in the observed SMART2 maximum. The PREVENT comparisons show why the target equation must be held fixed when assessing approximation errors.

The historical teacher and the independent synthetic benchmark's references are not interchangeable. The shared source lineage of some implementations does not establish independent validation, and parity with the SMART2 author calculator was not confirmed. NHANES comparisons test transfer of numerical fidelity across survey samples; they do not establish calibration, discrimination, subgroup safety, or clinical utility. Synthetic panels emphasize coverage and stress testing rather than representative prevalence. Future studies should prespecify tolerances for tails and score-band disagreement, verify independent calculator parity, and test the complete scoring route on its intended supported inputs before claiming an operational benefit.

# Conclusions {.unnumbered}

A single fitted network can emulate all 32 studied cardiovascular risk calculators for their respective eligible inputs. The findings demonstrate model sharing, not clinical validity. The emulator should not be used for patient care or live clinical decisions.

# List of Abbreviations {.unnumbered}

ASCVD, atherosclerotic cardiovascular disease; MAE, mean absolute error; MiB, mebibyte; NHANES, National Health and Nutrition Examination Survey; P99, 99th percentile; pp, percentage points; PREVENT, Predicting Risk of cardiovascular disease EVENTs; QRISK3, QResearch cardiovascular risk algorithm version 3; SCORE2, Systematic COronary Risk Evaluation 2; SMART2, Second Manifestations of ARTerial disease 2.

# Author Contributions {.unnumbered}

Mihnea-Teodor Stoica is the sole author and is responsible for the study and manuscript.

# Funding {.unnumbered}

This research received no funding.

# Ethics Statement {.unnumbered}

The historical analysis used secondary public-use NHANES covariates. No new participants were recruited, no participant-level records or predictions are distributed with this article, and the separate three-task experiment used generated inputs only. No project-specific institutional ethics determination was obtained for the historical analysis, and no exemption is claimed.

# Data Availability Statement {.unnumbered}

The [companion repository](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper) contains the historical aggregate ledger and supporting results, the rendering sources, and the runnable three-task synthetic benchmark. The public-use survey files are available from the Centers for Disease Control and Prevention under the National Center for Health Statistics data-use terms [@nhanes2017; @nhanes2013; @nhanes2021; @nhanesdua]. The historical checkpoint, frozen calculator and calibrations, prepared inputs, and participant-level records and predictions are not distributed. The public materials do not support full replay of the historical experiment.

# Acknowledgments {.unnumbered}

OpenAI Codex (gpt-6.2-sol) assisted with manuscript formatting and editing on December 18, 2026, and OpenAI coding assistants supported code development and aggregate checks [@agentskills].

# Conflict of Interest {.unnumbered}

The author declares no conflict of interest.
