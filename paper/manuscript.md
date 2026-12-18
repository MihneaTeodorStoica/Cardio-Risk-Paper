---
title: "One Shared Neural Model for 32 Cardiovascular Risk Calculators"
author: Mihnea-Teodor Stoica
subtitle: "Liceul Teoretic International de Informatica Bucuresti — Correspondence: stoicamihnea2009@gmail.com"
date: December 11, 2026
lang: en
csl: biomed-central.csl
---

# Abstract {.unnumbered}

We trained one neural network jointly to emulate all 32 named 10-year cardiovascular risk calculators in the study. Given an eligible patient profile and a calculator identifier, the same fitted model estimates that calculator's risk score. It uses one checkpoint across different endpoints and populations, from first-event prevention to recurrent risk in people with established vascular disease. Training targets were frozen calculator outputs, not observed events.

Both broad synthetic panels tested all 32 tasks. In the original panel, equal-task mean absolute error was 0.250 percentage points for the shared model versus 0.752 for separate models, with 1.59 versus 41.03 MiB of checkpoints. The QRISK3 and SMART2 maximum errors were 37.393 and 23.899 percentage points, and base PREVENT-ASCVD bands differed for 29/2,920 eligible NHANES participants. The historical pipeline still called exact calculators, so exact scoring alone was faster and smaller end to end. A separate three-task synthetic experiment found lower mixed-batch P95 for learned routes without exact calls, but discrepancies remained. The result establishes model sharing across the studied tasks, not clinical validity.

# Introduction

Can one fitted model learn the scoring functions for different cardiovascular conditions and patient populations? Exact software can put many equations behind one interface, but each equation still calculates its own score. Here, we train one task-conditioned network across all 32 calculators. The requested calculator is an input to the network, not a selector for separate fitted weights. We test the fidelity of this shared representation against separate learned models and measure its end-to-end cost against exact evaluation.

The tasks cover distinct endpoints and eligibility rules. PREVENT distinguishes first atherosclerotic cardiovascular disease (ASCVD), incident heart failure, and total cardiovascular disease; SCORE2-Diabetes addresses people with type 2 diabetes; SMART2 estimates recurrent ASCVD in people with established vascular disease [@prevent; @smart2]. The same fitted network serves eligible inputs across these settings. It does not choose a calculator, combine scores, or extend any calculator to patients outside its domain. For base 10-year PREVENT-ASCVD, we examine agreement at the unrounded 3%, 5%, and 10% cuts [@dyslipidemia2026]. These are score bands, not treatment assignments.

## Related work

Distillation learns teacher outputs, but the teachers here are fixed software equations rather than trained ensembles [@compression; @distillation]. PyCVDRisk and preventr demonstrate exact comparators with named functions, examples and provenance [@pycvdrisk; @preventr]. Input units, accepted ranges, and rejection behavior must match before a runtime comparison is informative. Shaktah and colleagues illustrate how to report a negative efficiency benchmark and separate external datasets from runnable code [@shaktah; @shaktahrepo]. TabArena illustrates explicit workloads, runtime reporting and a quickstart distinct from a full benchmark [@tabarena; @tabarenarepo]. Neither benchmark supplies a numerical result for this study. Neuen and colleagues measured calibration and discrimination with observed events across cohorts; no such validation is part of this study [@neuen].

# Methods

## Historical reference, models and timing

The reference was the unrounded 10-year percentage returned by hash-matched `cardioscore` for a named task. The source and regional calibration resources were frozen by SHA-256. Unsupported inputs did not receive a risk value. The audit agreed on tested PREVENT variants, including corrected HbA1c terms in the add-on and full equations; that correction did not change the base equation [@preventcorrection; @preventupdate]. **SMART2 target limitation:** the frozen teacher divided systolic blood pressure (SBP) by ten. A reproduction based on Supplementary Table 2 alone did not apply that divisor and disagreed in both audit cases. The main article's Table 2 supports per-10-mm-Hg scaling, but the author calculator required credentials, so direct parity was not established [@smart2]. The historical SMART2 errors below quantify fidelity to frozen software only.

We trained the historical shared model on NHANES 2017–March 2020 covariates and synthetic cases. Each training example paired a patient profile and a calculator identifier with that calculator's exact score. The seed-0 model used task and category embeddings and a signed-log basis with a common width-256 backbone, three residual blocks, and one bounded percentage output. The same checkpoint and output are used for every task. Training minimized squared error, with a 150-epoch cap, patience 20, and batch size 2,048. Matched independent models used CatBoost with fixed budgets [@catboost]. The historical checkpoint stayed representative unless a candidate cleared held-out development thresholds for real error, synthetic tails, and band disagreement in at least four of five seeds including seed 0, plus strict median improvement in the band count or worst-task P99. Neither confirmation panel could promote a candidate.

The follow-on benchmark compared the exact-only route, the shared representative, and matched independent models. The full route started with request preparation, ran exact eligibility and scoring, and returned results; learned routes additionally prepared features and inferred a prediction. Named batches used base PREVENT-ASCVD at 1, 32 and 1,024; mixed batches of 32 and 1,024 used all tasks in the same lexical order. The Intel Core i9-13980HX (Linux x86-64, Python 3.13.15) ran one thread, with 30 warm calls or three fresh cold starts per condition. A separate cached-kernel boundary excluded routing and preparation; it does not measure service performance. Installed bytes sum regular dependency files and checkpoints in matched fresh environments, excluding common bootstrap, bytecode and caches. No network or disk request transport was timed.

## Historical confirmation and refits

We used public-use NHANES data under NCHS terms [@nhanesdua] and did not recruit or contact participants. No institutional ethics determination was obtained, and no exemption is claimed. This paper reports aggregate results only.

NHANES 2013–2014 supplied one row per eligible participant for the primary base PREVENT-ASCVD comparison [@nhanes2013]. Domain limits in source units were age 30–79 years, SBP 90–200 mm Hg, total cholesterol 130–320 and HDL cholesterol 20–100 mg/dL, and body mass index at least 18.5 and below 40 kg/m². NHANES 2021–2023 used oscillometric pressure and did not release medication names, so we limited that comparison to documented prescription nonuse [@nhanes2021]. Unknown medication and disease histories did not count as absence. The two cycles evaluate transfer on observed covariates, not outcomes or national representativeness. We report unweighted disagreement and participant-component percentile intervals (2,000 draws, seed 20261130). Equality at a cut entered the upper band. For a common measured-lab subset, we compared exact base to exact full and then compared emulated full to exact full; social deprivation index used the frozen missing-value policy.

Two broad synthetic panels (seeds 20261130 and 20261201) assessed the locked model after selection. The second started with 66,667 candidates per task and excluded prior task-feature and lineage overlap before capping at 10,000 scored cases per task. Neither panel filled shortfalls. We report P99, observed maxima and inclusive error counts at or above 1, 5 and 10 percentage points (pp); pooled summaries within an individual panel weight task rows, not people. Historical and representative predictions were identical, so each contributed once. The panels differ in synthetic inputs and are not pooled. Edge fixtures are outside these denominators.

Paired follow-on refits used identical held-out validation rows over five seeds. For each of QRISK3 and base PREVENT-ASCVD, the targeted arm replaced two equal strata, each 10% of the task's synthetic training slots rounded down. One comprised unused high-error training cases; the other came from a train-only stream emphasizing QRISK3 extremes or exact PREVENT scores within 0.25 pp of the nearest cut. The pairwise gate required lower QRISK3 P99 without worse real macro-MAE, worst-task synthetic P99 or primary band disagreement, plus the historical-relative absolute gates.

## Independent three-task synthetic experiment

A post-study protocol fixed new PCG64 train/test streams (seeds 20261212/20261213), a separate near-cut stream, the selected tasks and analyses before any new outputs. PyCVDRisk 2.1.2 supplied PREVENT base ASCVD, QRISK3 and SMART2 targets, not the historical teacher [@pycvdrisk]. Its SMART2 port also uses SBP per 10 mm Hg; it does not resolve historical numerical parity or validate either implementation clinically. We generated distinct task-defined synthetic inputs, with 16,384 training and 10,000 broad test rows per task. These are engineering envelopes, not clinical support criteria or population priors. For PREVENT, we retained the first up to 1,000 per nearest cut from 100,000 distinct candidates within 0.25 pp of that cut, without filling deficits.

We fit two-hidden-layer (64, 64) ReLU networks with Adam for 40 epochs, using matched hyperparameters and training-only scaling. The shared model used a task one-hot indicator and task-local feature blocks; each independent model used only its own task's block. Seed 0 was fixed as representative; seeds 1–2 measure fit sensitivity. Each seed used 7,680 updates for the shared fit and 2,560 for each independent fit, with different input widths. NumPy exports matched the fitting library within $10^{-8}$ pp on separately generated fixtures. We report the equally weighted shared-minus-independent task MAE contrast with a 2,000-draw paired within-task percentile interval. Wilson intervals describe broad ≥5 pp and PREVENT band disagreements under the synthetic sampling design; near-cut frequencies and maxima are descriptive.

All routes parsed the same ordered synthetic records, rejected unknown tasks and out-of-contract values, and returned ordered results. Exact dispatched once per task batch; learned routes never called it at inference. The same pinned CPU and single thread handled warm timing from deserialized records to ordered results (5 warmups and 30 rounds per workload in each of 10 fresh processes; rotated route order). Paired process-median differences use 2,000 bootstrap draws. Fresh matched environments included NumPy for all arms, PyCVDRisk only for exact, and numeric model files only for learned arms. Training tools and bytecode were excluded. This is a controlled-domain warm comparison, not production or all-32-task evidence.

AI-assisted tools supported code development, verification, and manuscript drafting. The author takes responsibility for the final work [@agentskills].

# Results

## One fitted model covered all 32 tasks

The same fitted model produced scores for every task in both broad synthetic panels: 306,636 scored task rows in the original panel and 306,769 in the frozen confirmation panel. In each panel, 21 tasks reached 10,000 rows. In the original panel, the equal-task mean absolute error (MAE) was **0.250 pp for the shared model versus 0.752 pp for the independent models**. One shared checkpoint occupied **1.59 MiB versus 41.03 MiB** for the separate checkpoints combined, a 25.78-fold difference. NHANES 2013–2014 supported 15 of the 32 tasks, so evidence spanning all 32 comes from synthetic testing.

## Exact scoring was faster and smaller under the historical contract

On 1,024 mixed requests, warm P95 was **120.06 ms exact, 151.21 ms shared and 411.03 ms independent**. Exact also had the lowest warm P95 on each smaller or named workload. Both learned routes ran exact scoring before inference. A fast cached kernel did not eliminate that work. Installed totals were 97,631,099 bytes exact, 1,020,600,208 shared and 658,846,956 independent. The shared installation was 10.45 times the exact installation.

![Historical warm full-route P95 and installed bytes by route. Exact led all workloads.](tables/clinical-v3/historical-engineering.svg){width=98%}

## Averages did not capture QRISK3 and SMART2 tails

| Panel / task | Scored n | P99 / max, pp | ≥5 pp: count (%) | ≥10 pp: count (%) |
|:--|--:|--:|--:|--:|
| Original QRISK3 | 9,450 | 4.664 / 37.393 | 76 (0.804) | 13 (0.138) |
| Original SMART2 | 9,469 | 3.048 / 23.899 | 23 (0.243) | 6 (0.063) |
| Follow-on QRISK3 | 9,464 | 4.406 / 35.077 | 57 (0.602) | 12 (0.127) |
| Follow-on SMART2 | 9,418 | 2.866 / 30.994 | 16 (0.170) | 6 (0.064) |

![Historical per-task P99 and observed maximum absolute error, on the same scale in both panels. Circles show P99, crosses show observed maxima; QRISK3 and SMART2 are highlighted.](tables/clinical-v3/historical-tails.svg){width=98%}

On 1,024 common-support train-pool cases and 51 coverage cases, the frozen QRISK3 teacher matched a tagged PyCVDRisk port within $9.95\times 10^{-14}$ pp. Shared ClinRisk coefficient lineage and partial input coverage make this a software check, not an independent derivation or evidence of emulator fidelity. SMART2's follow-on maximum exceeded its original maximum despite lower P99; neither maximum establishes a population worst case.

## PREVENT equation changes and emulation differed

Among 2,920 published-domain NHANES 2013–2014 participants (2,916 components), 29 (0.99%; 95% CI 0.65–1.37%) changed band, all upward. Their exact scores were within 0.25 pp of the crossed cut. The prescription-nonuse comparison in 2021–2023 had 7/1,039 disagreements (0.67%; 95% CI 0.19–1.15%), all upward. Of 2,908 primary participants with both measured labs, changing the exact equation from base to full moved 284/2,908 bands (9.77%); emulating full relative to exact full moved 27/2,908 (0.93%). The follow-on broad synthetic PREVENT comparison had 110/10,000 disagreements (1.10%; 66 upward, 44 downward). These denominators describe different eligibility and sampling rules, not replications in a common population.

## Targeted refits did not qualify

No clinical-v2 candidate met its promotion rule. The follow-on targeted arm lowered QRISK3 P99 in two of five pairs but passed the full rule in zero. Its median band disagreement and worst-task P99 were both higher than the historical model's. Neither analysis changed the representative checkpoint.

## Restricted-domain synthetic comparison

<!-- result: public-synthetic/summary.md -->

# Discussion

The central result is that separate fitted models were not necessary to represent the 32 scoring tasks. One checkpoint covered the full task set, with lower mean error across tasks than the independent learned baselines in the original broad panel. This does not imply lower error for every task or patient, or a smaller complete installation than exact scoring. The historical route still depended on the exact calculators for eligibility and scores. With a narrower contract that directly checked synthetic inputs, both learned routes saved space and usually time. That separate three-task result shows how the cost ranking can change when exact calls are removed; it does not establish that the 32-task route can dispense with them.

Wide tails can persist even when average error is low. A smaller P99 did not ensure a smaller observed maximum on SMART2, and cross-port QRISK3 agreement did not explain away the emulator's large errors. Base-to-full PREVENT changes were more frequent than emulation errors on the matched lab subset; holding the equation fixed is essential for interpreting approximation error. A new experiment should demonstrate a prespecified fidelity requirement along with any full-route advantage, including near-cut and supported-input checks.

## Limitations

The original and public synthetic references share equation lineage in some tasks but are not interchangeable. Main-article support for the SMART2 SBP scale does not establish parity with the author calculator. The synthetic panels are stress tests, not empirical populations; the near-cut set is enriched. The survey supports transfer of numerical fidelity across limited samples, not calibration, discrimination, clinical utility, subgroup safety or treatment decisions. We did not open an additional NHANES cycle or acquire endpoint data. CRIC would require institutional and data-use authorization, endpoint and compute approvals, and attention to its overlap with original PREVENT validation. Mortality linkage is not an ASCVD endpoint substitute. Neither external clinical or statistical expert review nor formal reporting-checklist compliance is claimed. TRIPOD+AI and PROBAST+AI informed adapted traceability and applicability checks; clinical event-outcome items do not apply to software imitation [@tripodai; @probastai].

# Conclusions

One jointly trained model emulated all 32 studied calculators across their different endpoints and eligible patient populations. Compared with separate learned models, it used much less checkpoint storage and had lower average error in the original broad synthetic panel. Coverage across tasks is not clinical validation: large errors and band disagreements remained, and exact scoring was faster and smaller under the historical contract. The model is not for patient care or live clinical use.

## Code and data availability {.unnumbered}

The [companion repository](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper) contains the manuscript source, aggregate tables, and code for the separate three-task synthetic experiment. The [historical aggregate ledger](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/blob/main/paper/tables/historical-ledger.csv) records coverage, errors, band disagreements, refits, timing, and footprint. The historical 32-task checkpoint, exact teacher and calibrations, original prepared inputs and their provenance, and individual-level NHANES data and predictions are not included. The aggregate record does not support full historical replay.
