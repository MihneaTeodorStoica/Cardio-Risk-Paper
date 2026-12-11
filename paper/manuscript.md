---
title: "Neural Emulation of Cardiovascular Risk Calculators: Fidelity, Failure Modes, and End-to-End Cost."
author: Mihnea-Teodor Stoica
subtitle: "Independent Researcher — Correspondence: stoicamihnea2009@gmail.com"
date: December 11, 2026
lang: en
csl: biomed-central.csl
---

# Abstract {.unnumbered}

We tested whether one neural network shared across cardiovascular risk calculators reduces cost relative to exact calculation or only relative to separate learned models. We compared all three routes for 32 named 10-year calculators, using frozen calculator outputs rather than observed events as targets. A separate three-task synthetic experiment tested learned routes that did not call the reference at inference.

Historical warm P95 for 1,024 mixed requests was 120.06/151.21/411.03 ms (exact/shared/independent). Both learned routes still ran exact scoring and had larger installations, despite shared checkpoints occupying 1.59 MiB versus 41.03 MiB for independent checkpoints. In the original broad panel, maximum errors were 37.393 percentage points on 9,450 QRISK3 rows and 23.899 on 9,469 SMART2 rows. Base PREVENT-ASCVD bands disagreed on 29/2,920 eligible NHANES 2013-2014 observations. Under the simpler synthetic contract, mixed-batch P95 favored both learned routes, but numerical discrepancies remained. Exact calculation was preferable under the historical interface. Neither comparison establishes clinical validity.

# Introduction

Exact software can already expose many cardiovascular risk equations behind one interface. A shared approximation must therefore show an advantage beyond interface convenience or compression relative to other learned models. We test three related questions: whether the whole route is faster or smaller than exact evaluation, which tasks contribute large approximation errors, and how much band disagreement reflects changing the underlying equation rather than emulating a fixed one.

An explicitly named task determines its endpoint, horizon and eligibility. PREVENT distinguishes first atherosclerotic cardiovascular disease (ASCVD), incident heart failure and total cardiovascular disease; SMART2 estimates recurrent ASCVD in people with established vascular disease [@prevent; @smart2]. An emulator neither selects nor combines equations. We examine unrounded 3%, 5% and 10% cuts for base 10-year PREVENT-ASCVD [@dyslipidemia2026]. These are score bands, not treatment assignments; software eligibility does not establish guideline eligibility.

## Related work

Distillation learns teacher outputs, but the teachers here are fixed software equations rather than trained ensembles [@compression; @distillation]. PyCVDRisk and preventr demonstrate exact comparators with named functions, examples and provenance [@pycvdrisk; @preventr]. Input units, accepted ranges, and rejection behavior must match before a runtime comparison is informative. Shaktah and colleagues illustrate how to report a negative efficiency benchmark and separate external datasets from runnable code [@shaktah; @shaktahrepo]. TabArena illustrates explicit workloads, runtime reporting and a quickstart distinct from a full benchmark [@tabarena; @tabarenarepo]. Neither benchmark supplies a numerical result for this study. Neuen and colleagues measured calibration and discrimination with observed events across cohorts; no such validation is part of this study [@neuen].

Our contribution is an empirical comparison, not a new architecture. We measure how much sharing amortizes checkpoint storage across tasks and whether those savings translate to lower end-to-end software cost. Tail errors and agreement at decision-band cuts are separate constraints, regardless of savings in time or space.

# Methods

## Historical reference, models and timing

The reference was the unrounded 10-year percentage returned by hash-matched `cardioscore` for a named task. The source and regional calibration resources were frozen by SHA-256. Unsupported inputs did not receive a risk value. The audit agreed on tested PREVENT variants, including corrected HbA1c terms in the add-on and full equations; that correction did not change the base equation [@preventcorrection; @preventupdate].

**SMART2 reference:** Raw systolic blood pressure (SBP) is entered in mmHg; Hageman et al.'s [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9312860/#ehac056-T2) labels the effect per 10 mmHg [@smart2]. The historical audit documented that the coefficient row in Supplementary Table 2 (`SMART2_supplement_20211230.docx` in `ehac056_supplementary_data.zip`) lacks that scale label. A literal reading omitted the divisor and disagreed in both audit cases. The frozen teacher and the independent PyCVDRisk port both divide the raw input by ten [@pycvdrisk], but they are different implementations. Parity with the original authors' calculator was not established. The historical SMART2 errors quantify fidelity to the frozen teacher only.

Development used NHANES 2017–March 2020 covariates and synthetic cases. The incumbent seed-0 model used a width-256 backbone, three residual blocks, task and category embeddings, a signed-log basis and one bounded percentage output. It minimized squared error, with a 150-epoch cap, patience 20 and batch size 2,048. Matched independent models used CatBoost with fixed budgets [@catboost]. The historical checkpoint stayed representative unless a candidate cleared held-out development thresholds for real error, synthetic tails and band disagreement in at least four of five seeds including seed 0, plus strict median improvement in the band count or worst-task P99. Neither confirmation panel could promote a candidate.

The follow-on benchmark compared the exact-only route, the shared representative, and matched independent models. The full route started with request preparation, ran exact eligibility and scoring, and returned results; learned routes additionally prepared features and inferred a prediction. Named batches used base PREVENT-ASCVD at 1, 32 and 1,024; mixed batches of 32 and 1,024 used all tasks in the same lexical order. The Intel Core i9-13980HX (Linux x86-64, Python 3.13.15) ran one thread, with 30 warm calls or three fresh cold starts per condition. A separate cached-kernel boundary excluded routing and preparation; it does not measure service performance. Installed bytes sum regular dependency files and checkpoints in matched fresh environments, excluding common bootstrap, bytecode and caches. No network or disk request transport was timed.

## Historical confirmation and refits

We used public-use NHANES data for secondary analysis under NCHS terms [@nhanesdua]. We did not recruit or contact participants. No institutional ethics determination was obtained, and no exemption is claimed. Neither the paper nor the public repository provides individual-level NHANES data or predictions.

NHANES 2013–2014 supplied one row per eligible participant for the primary base PREVENT-ASCVD comparison [@nhanes2013]. Domain limits in source units were age 30–79 years, SBP 90–200 mm Hg, total cholesterol 130–320 and HDL cholesterol 20–100 mg/dL, and body mass index at least 18.5 and below 40 kg/m². NHANES 2021–2023 used oscillometric pressure and did not release medication names, so we limited that comparison to documented prescription nonuse [@nhanes2021]. Unknown medication and disease histories did not count as absence. The two cycles evaluate transfer on observed covariates, not outcomes or national representativeness. We report unweighted disagreement and participant-component percentile intervals (2,000 draws, seed 20261130). Equality at a cut entered the upper band. For a common measured-lab subset, we compared exact base to exact full and then compared emulated full to exact full; social deprivation index used the frozen missing-value policy.

Two broad synthetic panels (seeds 20261130 and 20261201) assessed the locked model after selection. The second started with 66,667 candidates per task and excluded prior task-feature and lineage overlap before capping at 10,000 scored cases per task. Neither panel filled shortfalls. We report P99, observed maxima and inclusive error counts at or above 1, 5 and 10 percentage points (pp); pooled summaries within an individual panel weight task rows, not people. Historical and representative predictions were identical, so each contributed once. The panels differ in synthetic inputs and are not pooled. Edge fixtures are outside these denominators.

Paired follow-on refits used identical held-out validation rows over five seeds. For each of QRISK3 and base PREVENT-ASCVD, the targeted arm replaced two equal strata, each 10% of the task's synthetic training slots rounded down. One comprised unused high-error training cases; the other came from a train-only stream emphasizing QRISK3 extremes or exact PREVENT scores within 0.25 pp of the nearest cut. The pairwise gate required lower QRISK3 P99 without worse real macro-MAE, worst-task synthetic P99 or primary band disagreement, plus the historical-relative absolute gates.

## Independent three-task synthetic experiment

A post-study protocol fixed new PCG64 train/test streams (seeds 20261212/20261213), a separate near-cut stream, the selected tasks and analyses before any new outputs. PyCVDRisk 2.1.2 supplied PREVENT base ASCVD, QRISK3 and SMART2 targets, not the historical teacher [@pycvdrisk]. We generated distinct task-defined synthetic inputs, with 16,384 training and 10,000 broad test rows per task. These are engineering envelopes, not clinical support criteria or population priors. For PREVENT, we retained the first up to 1,000 per nearest cut from 100,000 distinct candidates within 0.25 pp of that cut, without filling deficits.

We fit two-hidden-layer (64, 64) ReLU networks with Adam for 40 epochs, using matched hyperparameters and training-only scaling. The shared model used a task one-hot indicator and task-local feature blocks; each independent model used only its own task's block. Seed 0 was fixed as representative; seeds 1–2 measure fit sensitivity. Each seed used 7,680 updates for the shared fit and 2,560 for each independent fit, with different input widths. NumPy exports matched the fitting library within $10^{-8}$ pp on separately generated fixtures. We report the equally weighted shared-minus-independent task MAE contrast with a 2,000-draw paired within-task percentile interval. Wilson intervals describe broad ≥5 pp and PREVENT band disagreements under the synthetic sampling design; near-cut frequencies and maxima are descriptive.

All routes parsed the same ordered synthetic records, rejected unknown tasks and out-of-contract values, and returned ordered results. Exact dispatched once per task batch; learned routes never called it at inference. The same pinned CPU and single thread handled warm timing from deserialized records to ordered results (5 warmups and 30 rounds per workload in each of 10 fresh processes; rotated route order). Paired process-median differences use 2,000 bootstrap draws. Fresh matched environments included NumPy for all arms, PyCVDRisk only for exact, and numeric model files only for learned arms. Training tools and bytecode were excluded. This is a controlled-domain warm comparison, not production or all-32-task evidence.

AI-assisted tools supported code development, verification, and manuscript drafting. The author takes responsibility for the final work [@agentskills].

# Results

## Exact was faster and smaller under the historical contract

On 1,024 mixed requests, warm P95 was **120.06 ms exact, 151.21 ms shared and 411.03 ms independent**. Exact also had the lowest warm P95 on each smaller or named workload. Both learned routes ran exact scoring before inference. A fast cached kernel did not eliminate that work. The shared and independent checkpoints occupied 1.59 and 41.03 MiB (25.78-fold difference), but installed totals were 97,631,099 bytes exact, 1,020,600,208 shared and 658,846,956 independent. The shared installation was 10.45 times the exact installation.

![Historical warm full-route P95 and installed bytes by route. Exact led all workloads.](tables/clinical-v3/historical-engineering.svg){width=98%}

## Averages did not capture QRISK3 and SMART2 tails

In the original broad panel the shared model had lower equal-task MAE than matched independents (0.250 versus 0.752 pp across 32 tasks); 306,636 task rows contributed. The new frozen confirmation panel contributed 306,769 task rows. In each, 21 tasks reached 10,000; all 32 had retained rows. NHANES 2013–2014 supported 15 of 32 tasks. Source and coverage differences limit cross-panel comparisons.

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

The independent checkpoints occupied 25.78× the bytes of the shared checkpoint, yet the historical shared installation occupied 10.45× the bytes of the exact route. For 1,024 warm mixed requests, P95 was 120.06/151.21/411.03 ms (exact/shared/independent). Both learned routes still ran exact scoring: compressing the checkpoints did not remove that work.

On the restricted synthetic contract, warm P95 for the same batch size was 3.96/3.08/2.98 ms, respectively, but the shared route disagreed with the reference PREVENT band on 568/10,000 broad synthetic cases. An independently validated input contract can change the cost ranking if it removes the need to call the reference at inference. The measured speed and size gains do not establish that the outputs are interchangeable.

Wide tails can persist even when average error is low. The follow-on SMART2 panel had a lower P99 but a larger observed maximum; the reference audit did not test the cause of those emulator errors. Base-to-full PREVENT changes were more frequent than emulation disagreements on the matched lab subset, so approximation error should be assessed with the equation held fixed. Before replacing exact software, pin reference and runtime versions, check that units, supported inputs and rejections match, test prespecified tail and threshold limits, and measure cost end to end.

## Limitations

The original and public synthetic references share equation lineage in some tasks but are not interchangeable. Main-article support for the SMART2 SBP scale does not establish parity with the author calculator. The synthetic panels are stress tests, not empirical populations; the near-cut set is enriched. The survey supports transfer of numerical fidelity across limited samples, not calibration, discrimination, clinical utility, subgroup safety or treatment decisions. We did not open an additional NHANES cycle or acquire endpoint data. CRIC would require institutional and data-use authorization, endpoint and compute approvals, and attention to its overlap with original PREVENT validation. Mortality linkage is not an ASCVD endpoint substitute. Neither external clinical or statistical expert review nor formal reporting-checklist compliance is claimed. TRIPOD+AI and PROBAST+AI informed adapted traceability and applicability checks; clinical event-outcome items do not apply to software imitation [@tripodai; @probastai].

# Conclusions

Exact evaluation was preferable under the measured historical contract. Sharing reduced learned checkpoint size, not total deployment cost. A separate, smaller synthetic contract reduced measured cost for most workloads without preserving all calculator outputs or bands. This is not for patient care or live clinical use.

## Code and data availability {.unnumbered}

The [Cardio-Risk-Paper repository](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper) provides the published experiment resource at the immutable [v1.0.0 release](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/tag/v1.0.0): code for the separate three-task synthetic experiment, lockfiles, manuscript source, aggregate tables and render scripts. See the [historical aggregate ledger](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/blob/v1.0.0/paper/tables/historical-ledger.csv) and [public synthetic tables and run manifest](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/tree/v1.0.0/paper/tables/public-synthetic).

The exact historical teacher and calibrations, original prepared inputs and their lineage, fitted checkpoints, and individual-level NHANES data and predictions are not included. The aggregate record does not enable replay of the historical 32-task runs, including their timings and refits. Access to historical materials depends on applicable authorization and is not guaranteed.
