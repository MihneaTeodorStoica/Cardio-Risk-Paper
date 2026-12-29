---
title: 'What does a matching score verify? A protocol for auditing 32 cardiovascular risk calculator variants'
author: Mihnea-Teodor STOICA
subtitle: 'Protocol draft — no confirmatory results'
lang: en-US
csl: nlm-citation-sequence-brackets-year-only-no-issue.csl
---

# Introduction

A maintainer installs a corrected cardiovascular risk equation. The program still gives the expected score on every published example. Would the previous version have passed the same tests? If so, the examples cannot verify the update.

An update from 4.99% to 5.01% changes ten-year risk by just 0.02 percentage points (pp). Both values display as 5.0%, yet they fall on opposite sides of a 5% cutoff.

Australian primary care programs included the Framingham predictors but omitted conditions that identify high-risk patients [@skewes]. Studies have compared implementations [@liqrisk; @pelletier] and tested medical calculators against specifications [@rahscores]. PyCVDRisk documents discrepancies in several cardiovascular scores [@pyaudit]. In European cohorts, the SCORE2 chart and online calculation gave different estimates of treatment eligibility [@hagemanchart].

We ask which examples can distinguish a specified update from its predecessor. We then ask how often the implementation agrees with a developer reference on new inputs and how many of 32 variants meet all verification criteria. The study assesses software, not prediction of clinical events [@egeraat].

# Materials and Methods

## Study design and sources

Our [earlier study](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/tag/ami-submission-r4) tested whether one neural network could reproduce calculator outputs. Here we test the calculators themselves. We retained the 32 ten-year variants, not the fitted models or predictions. Each specifies a population, outcome, version and predictors. PREVENT contributes 15 variants: three outcomes and five predictor sets.

We compared cvd-risk 2.1.2 [@pycvdrisk] with developer programs, workbooks, archived displays, charts and published examples. We matched inputs and units but kept each source’s answer, version, corrections and precision separate.

We screened the first 50 records from each of PubMed and Crossref on December 24, 2026, then followed citations and corrections. This targeted search was not systematic. We used simulation reporting guidance [@morris] and adapted a prediction-model checklist [@tripodai]. We selected the panels after inspecting existing evidence. Those analyses are exploratory. We have not drawn the new inputs.

## Defining agreement

A calculator may accept an input despite missing history needed to determine eligibility. We record refusals by the validator, implementation and reference separately. A one-sided refusal is not a numerical error.

Unrounded values must agree within 0.000001 pp, an engineering tolerance. For displays, we apply the documented rule or allow half a display unit either side. An undocumented tie is indeterminate. A display tests an update only if it fits the revised calculation and excludes the earlier one. An interval touching a cutoff cannot establish the category. We check chart numbers and colors separately.

## Planned reference audit

**Access.** We have executable developer references for six variants. We excluded both Globorisk variants because permission to reuse calibration data remains unresolved. We plan no manual collection.

**New comparisons.** After authorized publication of the protocol and file hashes, we plan 10,000 synthetic checks per reference: Framingham (body mass index and lipid workbooks), local QRISK3 C code and the SCORE2-Diabetes workbook. Uniform sampling within supported ranges excludes known profiles. Framingham shares inputs, giving 40,000 checks on 30,000 profiles. At a hypothetical mismatch probability of 1 in 10,000 per independent draw, one panel has a 63.2% chance of detecting a mismatch.

We will report mismatches per 10,000 pairs for each complete panel, not a pooled rate. We will give attempts, comparable pairs, matches, mismatches, refusals, indeterminate answers and the largest absolute difference when available. We will not replace missing pairs or assign a rate to incomplete panels. We will count fully matched panels out of four.

**Verification coverage.** The primary count out of 32 requires a fully matched panel and passing controls. Any unresolved conflict, earlier same-version mismatch or indeterminate answer precludes a pass. **At most three variants can pass.** Twenty-six lack an executable reference here and two are excluded. Earlier conflicts rule out SCORE2-Diabetes even if its workbook agrees throughout. Missing evidence is not a numerical failure.

Suppose all four panels are complete and earlier evidence and controls stay unchanged. If both Framingham variants and QRISK3 match throughout, the count is three whether SCORE2-Diabetes matches every pair or none (Supplement S1).

If at least two variants meet the additional eligibility criteria, we will compare shared and independent neural networks (Supplement S5). This measures approximation error, not implementation correctness.

# Exploratory checks on existing evidence

## What the sources establish

**We could compare 31 of 32 variants, but only 15 had an unrounded developer value** (Table 1). All 42,125 unrounded pairs agreed. Globorisk supplied 41,952 and the four planned variants only 155.

Table 1. Variants with a same-version comparison (Any), an unrounded developer value (Full) or at least one mismatch. Counts overlap. Refusals are separate.

| Family | Outcome | Any | Full | Mismatch | Limitation |
|:------------------|:------------------------|-------:|-------:|--------------:|:-------------------------|
| Framingham [@framingham] | First general cardiovascular event | 2 | 2 | 0 | The display hides values above 30%. |
| Globorisk [@globorisk] | Fatal coronary disease or stroke, nonfatal infarction or stroke | 2 | 2 | 0 | Both programs use the same calibration data. |
| MESA [@mesachdcac] | First coronary event | 2 | 0 | 1 | Zero calcium cannot test its coefficient. |
| Pooled Cohort Equations [@pce] | First atherosclerotic event | 1 | 0 | 1 | The example uses an intermediate sum. |
| PREVENT [@prevent; @preventcorrection] | Atherosclerotic or total cardiovascular disease, or heart failure | 15 | 9 | 0 | Some displays fit both versions. |
| QRISK3 [@qrisk3] | First coronary event, ischemic stroke or transient ischemic attack | 1 | 1 | 0 | C does not check eligibility. |
| Reynolds [@reynoldsmen; @reynoldswomen; @reynoldsfix] | First major cardiovascular event | 2 | 0 | 2 | Only two predictors vary in the women’s examples. |
| SCORE2 [@score2; @score2diabetes; @score2op] | Cardiovascular death, myocardial infarction or stroke | 3 | 1 | 3 | One chart cell represents many inputs. |
| SMART and SMART2 [@smart; @smart2] | Recurrent vascular event | 1 | 0 | 0 | Only SMART2 could be tested. |
| WHO [@whocvd2019] | First myocardial infarction or stroke | 2 | 0 | 0 | Charts report integers and colors. |
| All families | 32 variants | 31 | 15 | 7 | Original SMART unavailable. |

MESA: Multi-Ethnic Study of Atherosclerosis; PREVENT: Predicting Risk of Cardiovascular Disease Events; SCORE2: Systematic Coronary Risk Evaluation 2; SMART: Second Manifestations of Arterial Disease; WHO: World Health Organization.

**Seven variants had mismatches; six conflicts remain.** The Pooled Cohort equation gives 5.38442%, or 5.4%. The printed intermediate sum of 60.69 gives the reported 5.3% [@pce]. We retained this mismatch. Evidence was partial for 25 variants and unavailable for one (Table S1).

Six variants matched separate calculations but missed reported answers on the same inputs (Table S2). PyCVDRisk had identified five conflicts [@pyaudit].

The printed Reynolds equation for women matched 14 of 16 examples to the nearest tenth [@reynoldswomen]. With the archived coefficients, survival of 0.989057 matched none [@pyaudit]. The published ten-year value of 0.98634 and a constant-hazard extrapolation both matched all 16. The displays cannot distinguish them (Supplement S3).

**The panels will not retest these discrepancies.** Six unselected variants accounted for 184 of 188 mismatches. The other four involved SCORE2-Diabetes prose and archived displays, not the workbook. All 39 recalculations matched, yet one graphic shows 7.6% where the text says 7.9% [@score2diabetes].

## Which examples can verify an update?

We reversed the correction of two glycated hemoglobin (HbA1c) terms in PREVENT [@preventcorrection; @preventupdate]. Ten female profiles without deprivation data each supplied three outcomes. **All 30 archived answers fit the correction, but 13 also fit the earlier calculation.**

In case 18, both heart failure estimates round to 1.5%. For total cardiovascular disease, 4.046% rounds to the archived 4.0%, but the earlier 4.068% rounds to 4.1%. Eight of ten profiles distinguished the versions on at least one outcome.

Complete inputs could not detect a PooledCohort update allowing missing body mass index for two outcomes [@pooledbmi]. Agreement also cannot establish eligibility. Python and C agreed on six QRISK3 controls with type 1 diabetes, a use excluded by UK guidance [@nice238].

With five paired calls per entry point, generated tests exposed nine of 12 changes known during design, versus three with the original tests. All six gains required new inputs. Both strategies exposed the same two of four later changes (Supplement S2).

## Does rounding preserve the risk category?

Four percentages differed between the SCORE2 and SCORE2-OP charts and the European guideline [@score2; @score2op; @escprevention]. All 2,560 colors agreed. Only the guideline reversed the order of eight SCORE2 profile pairs between regions. Increasing regional transformations and monotone rounding preserve a common ranking at fixed inputs (Supplement S1).

Two adjacent guideline cells for nonsmoking women aged 40–44 in high-risk countries show 2%, one green and one orange. Figure 1A uses the orange cell at age 42 with total and high-density lipoprotein (HDL) cholesterol of 5.9 and 1.4 mmol/L. At 170 mmHg, 2.478% displays as 2.5% and changes band.

We evaluated each whole year of age, integer pressure and tenth of a mmol/L of non-HDL cholesterol on the grid, fixing HDL by sex. We assigned equality to the upper band and paired crossings by cell, cutoff and pressure step before and after rounding half up to tenths.

![A. Arrows mark the step across 2.5%. We show unrounded scores to three decimals. B. Each bar counts 1 mmHg crossings in SCORE2 and SCORE2-OP. “One rule only” means no matching crossing in that cell at fixed age and cholesterol.](tables/audit-development/threshold.svg){width=100%}

Table 2. Inputs in a higher band after rounding to one decimal, by cutoff crossed. None moved down or skipped a band.

| Age (years) | Cutoffs (%) | Inputs | Lower cut | Upper cut | Higher, n (%) |
|:-----------|:-----------|------------:|------------:|------------:|----------------:|
| 40–49 | 2.5, 7.5 | 505,600 | 4,091 | 1,404 | 5,495 (1.087) |
| 50–69 | 5, 10 | 1,011,200 | 3,576 | 2,926 | 6,502 (0.643) |
| 70–89 | 7.5, 15 | 1,011,200 | 327 | 999 | 1,326 (0.131) |
| All ages | By age | 2,528,000 | 7,994 | 5,329 | 13,323 (0.527) |

**Rounding changed the band for 0.527% of inputs** (Table 2), compared with 2.974% for whole percentages and 0.052% for hundredths (Table S3). Of 19,673 unrounded crossings, 11,758 (59.8%) did not recur on the same step (Figure 1B). At 2, 5 and 10 mmHg this fell to 32.4%, 13.1% and 6.7%: wider intervals can contain both crossings. Neither measure estimates a patient frequency.

Each cutoff is a multiple of 0.1 pp. Rounding to tenths can therefore raise a category but cannot lower one. Similar totals can conceal different crossing points (Supplements S3 and S4).

# Limitations {.unnumbered}

The four panels cannot estimate error prevalence across calculators. Shared code can hide errors. Displays cannot identify a build. We inferred some chart inputs. Counts depend on precision and pressure spacing. Variants and steps are dependent. We knew the first 12 changes and read later patches to adapt calls. Four later changes cannot estimate detection rates. We tested functions, not applications, clinical validity, safety, fairness or treatment eligibility. No clinical error limit is established.

# Ethics Statement {.unnumbered}

We used public examples and synthetic inputs, separate from the earlier National Health and Nutrition Examination Survey analysis [@nhanesdua]. We claim no approval or exemption. No recruitment or public involvement is recorded.

# Data Availability Statement {.unnumbered}

The [protocol tag](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/tree/audit-protocol-v1) contains the methods, development comparisons and replay code. Numerical evidence is for noncommercial verification with source notices. Some answers are omitted and workbooks remain external (Supplement S6). No prospective dataset or registration exists.

# Acknowledgments {.unnumbered}

OpenAI Codex (gpt-6.3-astra, December 24–29, 2026) assisted with design, searches, programming, analysis, tests, critical review, figure design, drafting, editing and formatting. Scientific Agent Skills provided procedural guidance [@agentskills], not independent review. Human verification and final declarations are pending.
