---
title: 'Technical supplement: What does a matching score verify? A protocol for auditing 32 cardiovascular risk calculator variants'
author: Mihnea-Teodor STOICA
subtitle: 'Protocol draft — no confirmatory results'
lang: en-US
csl: nlm-citation-sequence-brackets-year-only-no-issue.csl
---

# S1. Evidence for each calculator variant {.unnumbered}

Table S1. Mismatches / comparisons for the target version. Best identifies the strongest evidence. Full (n) counts only unrounded comparisons with developer code or workbooks. A dash means no pair.

| Task identifier | Best | All | Accepted | Status | Planned |
|:--------------------------|:--------------|-----------:|-----------:|:-------------|---------:|
| Framingham-CVD-BMI | Full (4) | 0/4 | 0/4 | Partial | 10,000 |
| Framingham-CVD-labs | Full (4) | 0/6 | 0/6 | Partial | 10,000 |
| Globorisk-lab | Full (20,976) | 0/20,976 | 0/339 | Partial | 0 |
| Globorisk-office | Full (20,976) | 0/20,976 | 0/318 | Partial | 0 |
| MESA-CHD | Paper | 1/33 | 1/32 | Conflicted | 0 |
| MESA-CHD-CAC | Paper | 0/33 | 0/32 | Partial | 0 |
| PCE-2013 | Paper | 1/4 | 1/4 | Partial | 0 |
| PREVENT-ASCVD | Full (2) | 0/20 | 0/20 | Partial | 0 |
| PREVENT-ASCVD-HbA1c | Display | 0/5 | 0/5 | Partial | 0 |
| PREVENT-ASCVD-SDI | Full (2) | 0/2 | 0/2 | Partial | 0 |
| PREVENT-ASCVD-UACR | Full (2) | 0/8 | 0/8 | Partial | 0 |
| PREVENT-ASCVD-full | Display | 0/5 | 0/5 | Partial | 0 |
| PREVENT-CVD | Full (2) | 0/20 | 0/20 | Partial | 0 |
| PREVENT-CVD-HbA1c | Display | 0/5 | 0/5 | Partial | 0 |
| PREVENT-CVD-SDI | Full (2) | 0/2 | 0/2 | Partial | 0 |
| PREVENT-CVD-UACR | Full (2) | 0/8 | 0/8 | Partial | 0 |
| PREVENT-CVD-full | Display | 0/5 | 0/5 | Partial | 0 |
| PREVENT-HF | Full (2) | 0/20 | 0/20 | Partial | 0 |
| PREVENT-HF-HbA1c | Display | 0/5 | 0/5 | Partial | 0 |
| PREVENT-HF-SDI | Full (2) | 0/2 | 0/2 | Partial | 0 |
| PREVENT-HF-UACR | Full (2) | 0/8 | 0/8 | Partial | 0 |
| PREVENT-HF-full | Display | 0/5 | 0/5 | Partial | 0 |
| QRISK3 | Full (107) | 0/107 | 0/107 | Partial | 10,000 |
| Reynolds-Men | Paper | 1/2 | 1/2 | Conflicted | 0 |
| Reynolds-Women | Paper | 2/16 | 2/14 | Conflicted | 0 |
| SCORE2 | Chart | 7/1,540 | 0/4 | Conflicted | 0 |
| SCORE2-Diabetes | Full (40) | 4/86 | 4/84 | Conflicted | 10,000 |
| SCORE2-OP | Chart | 172/1,024 | — | Conflicted | 0 |
| SMART | None | — | — | Unavailable | 0 |
| SMART2 | Display | 0/50 | 0/47 | Partial | 0 |
| WHO-2019-lab | Chart | 0/29,400 | — | Partial | 0 |
| WHO-2019-nonlab | Chart | 0/14,700 | — | Partial | 0 |

Each row specifies a ten-year outcome, equation and predictor set. The task register gives populations, units, software limits, corrections and source versions. We tested cvd-risk 2.1.2 [@pycvdrisk]. Its verification reports [@pyaudit] are prior evidence, not independent references.

**How to read Tables 1 and S1.** Each variant with a numerical or chart comparison contributes once to the Any column in the article. Full requires at least one unrounded comparison with developer code or a workbook. Mismatch requires at least one incompatible answer from any included source. The columns overlap. SCORE2-Diabetes contributes to all three.

Best reports the strongest source, not the source of every comparison in the row. Display denotes an archived rounded answer, Chart an integer cell and Paper a published example. Some rows also include independent implementations. Accepted includes only inputs the study validator accepted. Planned counts future comparisons. Partial means evidence exists but the combined criterion is unmet. A conflict takes precedence over a match elsewhere. Original SMART lacks an implementation under test.

## What can the new panels establish? {.unnumbered}

**Selection.** We grouped the existing comparisons by the reference plan after inspecting the evidence. Of the 26 variants without an executable developer reference in this project, nine PREVENT variants have two unrounded workbook comparisons each. Those 18 saved answers cannot score new inputs. The two excluded Globorisk variants account for 41,952 unrounded pairs. The four selected variants account for the remaining 155: four per Framingham variant, 107 for QRISK3 and 40 for SCORE2-Diabetes. The Framingham reference uses the underlying fraction even when the workbook displays only “risk>30%”.

**Which sources disagree?** Of 188 mismatches, 179 involve European chart cells. Five more involve MESA, Pooled Cohort and Reynolds examples. These six variants have no planned panel. The four remaining mismatches concern prose and form answers for SCORE2-Diabetes, not the Appendix 2 workbook (Table S2). The proposed checks test whether agreement with the selected programs and workbooks extends to new inputs. They cannot establish which earlier display, equation or chart is correct.

**Why report both counts?** Suppose all four panels yield 10,000 determinate pairs each and earlier evidence and controls stay fixed. If the combined count is three, all 30,000 pairs on the two Framingham variants and QRISK3 must have matched. Anything from zero to 10,000 mismatches on SCORE2-Diabetes would give that same count. Only this variant can match every pair without contributing to the combined count. These are logical possibilities, not observations.

**Analysis order.** First describe access and give the numerical results for every planned panel. Then give the primary count meeting the combined criterion out of the original 32, with reasons for all other classifications. The 32 are a fixed inventory. We will not calculate a confidence interval or test a hypothesis about other calculators. The earlier examples and searches remain exploratory.

**Numerical agreement.** We will compare percentages on the same input before rounding. For each complete panel, report the number of absolute differences above 0.000001 pp divided by 10,000. Equality meets the tolerance. Retain the maximum absolute difference and the original pair for each mismatch. Count fully matched panels out of all four planned. Do not pool the pairs: the Framingham variants share inputs and each reference answers a different question.

**Incomplete checks.** Report attempts, determinate pairs, matches, mismatches, refusals and indeterminate answers separately. Retain observed counts but give no complete-panel fraction for a shortfall. No unrounded pair means no maximum, not a maximum of zero. We will not impute answers, replace failures or extend a panel after seeing results. Missing required engine output or a failed integrity check stops the run. A stopped run is not an incomplete study result.

**If every pair matches.** Report that no mismatch was observed on these inputs at this tolerance. This cannot establish equivalence elsewhere. To illustrate sensitivity, suppose independent draws from one generator each reveal a discrepancy with probability $p$. The probability of seeing at least one in $n$ draws is $1-(1-p)^n$. At one in 10,000, detection is 63.2% in 10,000 draws. Reaching 95% would require 29,956 draws. At the planned size, 95% detection corresponds to about 0.030% per draw. These are hypothetical design calculations, not estimates of clinical or software error rates.

BMI denotes body mass index; CVD, cardiovascular disease; CHD, coronary heart disease; CAC, coronary artery calcium; MESA, Multi-Ethnic Study of Atherosclerosis; PREVENT, Predicting Risk of Cardiovascular Disease Events; SCORE2, Systematic Coronary Risk Evaluation 2; SMART, Second Manifestations of Arterial Disease; PCE, Pooled Cohort Equations; ASCVD, atherosclerotic cardiovascular disease; HF, heart failure; HbA1c, glycated hemoglobin; SDI, social deprivation index; UACR, urinary albumin-to-creatinine ratio; OP, older persons. The PREVENT base model has no suffix. The full model uses all three optional predictors.

## How the choice of evidence changes the count {.unnumbered}

Table S1 contains 89,077 comparisons with 188 mismatches across seven variants. Excluding archived displays leaves 88,903 comparisons and 185 mismatches, still in seven variants. Also excluding charts leaves 42,243 comparisons and six mismatches across five variants. Restricting the sources to unrounded developer values leaves 42,125 comparisons across 15 variants and no numerical mismatch. Of these, 41,952 are from just two Globorisk variants. The totals describe the composition of the evidence, not the probability of a software error.

Acceptance is a different restriction. All 46,660 chart inputs use fractional ages, outside the validator’s whole-year rule. It also excludes 41,295 numerical Globorisk comparisons and nine other pairs. Of the 1,113 accepted comparisons, 829 have unrounded developer values. The nine accepted mismatches involve MESA without CAC, PCE, both Reynolds variants and SCORE2-Diabetes. Keeping the original and restricted counts prevents a change of input rules from silently resolving a discrepancy.

Refusals are separate. On 103 requests for each Globorisk variant, both sides refused. The archived SCORE2-Diabetes form refused ten requests that the implementation scored. Seven passed our validator. Neither the 206 joint refusals nor the ten one-sided refusals enter the numerical denominators.

**Eligibility.** Of 119 population conditions, 48 required information absent from the scoring inputs and one concerned original SMART. We could test violations of 70. The implementation blocked 58, the validator alone blocked 11 and neither blocked one. For that last condition, Python and C agreed on all six QRISK3 controls with type 1 diabetes. The equation includes that predictor, but the selected UK guidance excludes this use [@nice238]. The counts concern distinct rules, not 119 people.

**PCE intermediate precision.** Appendix 7, Table A [@pce] gives four examples at age 55. For the White male equation, the six displayed products sum to 60.70, the reported sum is 60.69 and the unrounded calculation gives 60.699546 to six decimals. Substituting only 60.69, without changing survival or centering, changes 5.38442% to 5.33466%. Dropping digits toward zero at two decimals fits all four printed sums, including the negative one. Nearest rounding fits one. This is a compatible explanation, not evidence of the original calculation procedure. It does not convert the mismatch into agreement.

**PREVENT and the information in a display.** The archived series with ZIP code blank contains 102 answers for 34 profiles. Only ten profiles use one of the two predictor sets affected by the HbA1c correction [@preventcorrection; @preventupdate]. Each has a measured HbA1c value. None supplies a measured deprivation index. We compared each displayed tenth with both calculations using a half-width of 0.05 percentage points (pp). No tie required adjudication.

With HbA1c alone, the corrected calculation was the only compatible version for four of five ASCVD answers, five of five total CVD answers and no heart failure answers. For the full model the corresponding counts were two, three and three of five. Cases 23 and 29 did not distinguish versions on any outcome. Of 24 combinations of predictor set, outcome, sex and diabetes, the series covered 12 and separated the versions in ten. Each profile contributes three outcomes. The 30 comparisons are not independent observations.

The reconstruction is not a replay of a licensed calculator. In a separate comparison of preventr releases [@preventr], strict input checking excluded case 27 at 187 mmHg, removing three distinguishing answers. Of the 27 remaining pairs, 14 distinguished the assignments. Section S2 describes controls for all branches.

## What a successful calculation can miss {.unnumbered}

We matched the complete entered predictors and units within a task. We compared the implementation first with a separate calculation from the printed equation or developer workbook, then with the reported value for the same input. We kept each publication, chart edition and recorded interface separate. For figures showing more than one example, we matched the figure and example as well as the predictors.

Table S1 counts source comparisons. For SCORE2-Diabetes these comprise 39 recalculations, one cached workbook entry, eight prose examples, 16 graphical examples and 22 numerical form displays. Table S2 links reported answers to the same recalculations rather than adding them.

Table S2. Original development checks. The middle column counts all arithmetic checks. The last column counts only linked numerical outputs from the specified source. A match in one column does not resolve a discrepancy in the other.

| Task | Calculation mismatches / checks | Reported outputs not reproduced |
|:---------------------|:------------------|:----------------------------------------|
| MESA without CAC | 0/32 | Figure 2: 1/1. The figure shows 9.3%; the equation gives 8.61%. |
| MESA with CAC | 0/32 | Figure 2: 0/1. This is a control, not a conflict. |
| Reynolds men | 0/1 | One of one: 20.4% versus 20.48956% before rounding. |
| Reynolds women | 0/16 | Two of 16 at the nearest tenth. Only two predictors vary across examples. |
| SCORE2 | 0/1,536 | 7/1,536 guideline cells. Four labels differ between publications. |
| SCORE2-OP | 0/1,024 | 172/1,024 guideline cells. One remains after changing the predictor and regional scales. |
| SCORE2-Diabetes | 0/39 | One of eight prose examples, none of 16 graphical examples and three of 22 accepted displays. |

The 2,625 linked numerical outputs correspond to 2,617 distinct task and calculation identifiers. Eight diabetes examples in the text reuse inputs from the graphic. Thus 38 of the 39 diabetes calculations have a linked display. Ten form refusals supply no numerical answer. Of the 2,680 arithmetic checks, 63 have no link in this comparison: 29 answer-free examples and two later illustrations of unspecified build for each MESA equation, plus one cached diabetes example. The six tasks with a reported discrepancy all passed their arithmetic checks. These are not independent patients or a pooled mismatch rate.

## Which explanations can the displays rule out? {.unnumbered}

After inspecting the discrepancies, we tested which rules could reproduce several displays together. A contradiction excludes a specific explanation. A match neither identifies a build nor changes Table S1.

**Eliminating baseline risk.** For percentage $p$, the MESA and Reynolds equations express $z(p)=\ln[-\ln(1-p/100)]$ as predictor terms plus a constant. For nearest rounding the interval extends 0.05 percentage points (pp) either side of the display. For truncation it runs from the display to the next tenth. Subtracting two transformed intervals cancels the constant. We bounded each slope’s contribution to the uncertainty by half its last digit times the absolute predictor difference, then summed the bounds. We required strict separation for exclusion and an interior solution for compatibility.

**MESA without calcium.** The 2015 example gives 8.61% from Table 2 but shows 9.3% [@mesachdcac]. With slopes fixed, the first display requires baseline survival between 0.999596775 and 0.999601303. The two later examples together require 0.999626263 to 0.999629025 [@mesadisplays]. Rounding survival to four decimals fits the first figure but not the later readings.

We compared the three published displays and 11 age-eligible archived answers [@mesaarchive]. We excluded an unversioned service response that repeated the first input. With nearest rounding, 13 of 91 pairs were incompatible even with a free constant and joint slope uncertainty. All involved the first figure. The other 13 fit one constant at the printed slopes. With calcium, all 14 fit the printed equation. These sources need not share a build. Zero calcium cannot test its slope.

**Reynolds.** The single male example [@reynoldsmen] gives 20.48956%. Truncation to one decimal gives the reported 20.4%; nearest rounding gives 20.5%. The example does not identify the rule. Changing the constant can also make nearest rounding fit. For women [@reynoldswomen; @reynoldsfix], nearest rounding permits all 16 displays for every combination of slopes within printing precision if the constant can change with the combination.

Truncation cannot explain the entire women’s table under those conditions. With the printed equation it resolves two discrepancies but creates two others. From example 4 to 7, high-sensitivity C-reactive protein rises from 1 to 3 mg/L and parental history changes from absent to present. Everything else stays fixed. The smallest possible increase in $z$ is $0.1795\ln(3)+0.4375$. If the first score truncates to 7.4%, the second must be at least 13.5006%. It cannot truncate to the reported 13.4%. Only these two predictors vary across the table.

**SCORE2.** We translated the authors’ Stata programs rather than running Stata [@score2stata; @whostata]. With six-decimal regional scales we reproduced all 1,536 article labels [@score2]. Four guideline labels remained outside the ranges obtained by varying every printed slope, regional scale and baseline survival by half its last digit at the inferred midpoints [@escprevention; @pyaudit].

We matched age, smoking, pressure and non-HDL bands across regions. We compared every same-sex pair of profiles in every pair of regions, without choosing coefficients. Of 220,032 guideline comparisons, 200,925 were untied in both regions. Three reversed in women and five in men. No order reversed in the SCORE2 article or either SCORE2-OP chart.

At 120–139 mmHg, compare a nonsmoking woman aged 65–69 with non-HDL cholesterol of 3.0–3.9 mmol/L and a smoker aged 55–59 with 4.0–4.9. The low-risk region gives 5% versus 6%; the high-risk region gives 10% versus 9%. Increasing regional transformations and monotone rounding cannot reverse a common ranking. This requires the same inputs across regions, not specific midpoints. The comparisons reuse cells.

**SCORE2-OP.** Changing the predictor and regional scales together reduced 172 integer mismatches to one [@score2op]. In cell 686 the translated program gives 48.500012% versus 48% printed. Storing intermediate results in single precision still gave more than 48.5%. Under direct nearest rounding, varying all program constants except the regional intercept by half their last digits gave a minimum of 48.500004%. Changing the intercept alone by less than half its last digit could reproduce all 128 male labels in that region.

A second explanation needed no change in coefficients. We rounded the translated percentages half up to one through six decimal places, then to integers with ties up, down or to even. At three or four decimals only cell 686 became a half-integer in SCORE2-OP. Rounding 48.5 to even or down reproduced all 1,024 labels and retained every SCORE2 article match. Neither rule is documented as the production method.

**SCORE2-Diabetes.** For the same woman, graphical example 3 shows 7.6% and prose example 2 gives 7.9% [@score2diabetes]. The workbook and three alternatives, changing the predictor, regional scales or both, give 7.587–7.589%. No rule that chooses an adjacent tenth can give 7.9%. Of 46 numerical statements, seven repeated the same input and answer. The 39 distinct claims refer to 38 inputs.

Rounding half up to hundredths and then tenths fit all 22 accepted form answers under each alternative. Could one rule also fit the 16 graphic labels? Direct rounding switches 0.050 pp above each lower tenth; two-stage rounding switches at 0.045 pp. Even choosing among the four calculations per answer, form case 17 requires a switch by 0.047154 pp and graphic case 13 no earlier than 0.048808 pp. The best fixed switch matched 37 of 38. Other monotone rules remain possible. The ten refusals are not scores. Clinical guidance [@escdiabetes2023] requires facts absent from these inputs.

## Comparing a chart number, its color and the calculated band {.unnumbered}

We read the circle fills in the European guideline [@escprevention] and the background colors in the original SCORE2 [@score2] and SCORE2-OP [@score2op] images (Figure 3 in each). We used the order of the legend, not the printed numbers. A second extraction rendered all six pages at 144 dots per inch and compared each cell background with the local legend. Guideline digit positions came from the text boxes. Both extractions agreed on all 2,560 categories.

We numbered cells from zero in the order of the guideline transcription. In high-risk countries, the row for nonsmoking women aged 40–44 with systolic pressure 160–179 mmHg contains adjacent labels of 2% at non-HDL cholesterol 3.0–3.9 and 4.0–4.9 mmol/L (cells 1856 and 1857). The first has the lower color, the second the middle color. Only the second differs from the band implied by its guideline number. The corresponding article labels are 2% and 3%. The publications do not explain how the second color was assigned.

**Midpoints.** We added 2.5 years, 10 mmHg and 0.5 mmol/L to the lower ends of the age, pressure and non-HDL ranges. We assumed HDL of 1.4 mmol/L for women and 1.2 for men and added it to non-HDL to obtain total cholesterol. We set diabetes to absent. These are assumptions about how to reproduce a chart, not recorded patient measurements. We used the age-specific cutoffs in the article’s Table 2, not treatment rules. The bands are not intended for people with established cardiovascular disease, diabetes, chronic kidney disease or relevant genetic disorders.

Against the unrounded printed equation, the guideline integers imply 85 higher bands and one lower. Reading the colors gives 85 higher and none lower. Of these 85, 37 occurred at 5%, 35 at 10% and 13 at 15%. All 85 whole-percent intervals touch a cutoff. Color differed in 82 of 2,381 cells with matching integers and three of 179 cells with different integers. Thus a test of the printed number alone overlooks most color differences. We cannot recover the unrounded values, if any, used to choose the colors.

The translated European program parameters reduced the number of integer mismatches from 179 to five. They still gave 85 differences from the observed colors, 84 on the same cells as before. In all 85 the calculated number rounded to the guideline integer. The two calculations exchanged cells 113 and 892 at the 15% cutoff.

**Printed ranges.** We held sex, smoking, region and HDL fixed. For each cell we used the eight combinations of the two printed endpoints for completed age, integer pressure and non-HDL cholesterol. For example, the upper endpoints in cell 1857 were 44, 179 and 4.9, not 45, 180 and 5.0. With the other variables fixed, the predictor is affine in each of these inputs separately, including the age interactions. Its extrema occur at corners. The monotone risk transformation preserves their order.

The calculated band matched the displayed color at some corner in every cell. In 686 cells a lower band was also possible; in 296 a higher band was possible. No cell spanned both cutoffs. The counts spanning one cutoff were 275/512 at ages 40–49, 513/1,024 at 50–69 and 194/1,024 at 70–89. The 982 include all 85 midpoint differences and 897 midpoint matches. With the program parameters, 983 cells spanned a cutoff, 980 in common. This is a limit of grouping measurements, not evidence that the underlying calculator is wrong.

## Identifying exactly which pressure step crosses a cutoff {.unnumbered}

This post hoc calculation uses only measurements inside each printed cell that also pass the study validator. With HDL fixed, non-HDL of 6.9 mmol/L in the female equation gives total cholesterol of 8.3 mmol/L. This exceeds the upper limit of 319 mg/dL (8.24934 mmol/L). In 320 cells we therefore used nine rather than ten lipid tenths. Four of the 982 cells no longer spanned a cutoff (595, 1107, 2467 and 2515). In all 978 remaining cells, varying pressure alone could move the calculation across a cutoff.

Within each cell we held completed age and non-HDL fixed in turn at every permitted combination. Each pressure line contained 20 consecutive integer pressures and 19 adjacent pairs. There were $5(2240\times 10+320\times 9)=126400$ lines and 2,401,600 pairs. A line ends at the cell boundary; we did not count the step into the next cell. This is a finite calculation on the equations, not new reference calls or an independent sample.

For a cutoff $c$ in percent, an upward crossing on the step from $b$ to $b+1$ requires $p(b)<c\le p(b+1)$. With half-up rounding to one decimal, replace $c$ by $c-0.05$. At fixed age and cholesterol the transformed predictor is affine in pressure with a positive slope. We used binary search for the first integer pressure reaching each boundary. No downward crossing was possible. We matched on cell, age, lipid value, cutoff and both pressures, not simply on the number of changes.

With the printed equation, 7,915 crossings stayed on the same step. For ages 40–49, 50–69 and 70–89 respectively, the counts before rounding were 5,949, 10,556 and 3,168. After rounding they were 5,909, 10,517 and 3,150. Of these, 1,636, 4,376 and 1,903 stayed on the same step. Of the 11,758 other unrounded crossings, 11,047 occurred earlier after rounding: 10,196 by one mmHg and 851 by two. The other 711 had no corresponding displayed crossing within the line. Conversely, 614 lines had a displayed crossing only. Thus rounding removed a crossing from 11,758 steps and introduced one on 11,661 steps. Counting each moved crossing as two unrelated problems would be misleading.

Both scores rounded to the same tenth on 5,864 crossing steps in 427 cells. The other hidden crossings gave different displayed scores on the same side of the cutoff. With the translated parameters, 19,672 steps crossed before rounding, 19,568 after rounding and 7,914 on the same step under both rules. The two parameter sets agreed on 17,834 unrounded crossing steps. In 396 cells both gave identical displayed tenths within at least one common crossing pair. These counts depend on the input grid, the coefficients and the assumed HDL values.

## How often does the same input change bands? {.unnumbered}

The 126,400 lines of 20 pressures give 2,528,000 distinct inputs. We counted each input once, not once for each neighboring pair. Each had equal weight. Equality placed the score in the higher band.

**One input.** Rounding to tenths moved 7,994 inputs from the lowest to the middle band and 5,329 from the middle to the highest. The other 2,514,677 stayed in their original band. The translated program parameters gave 13,306 changes, only 17 fewer than the printed equations, but just 12,156 inputs changed under both.

**Precision.** Rounding to tenths changes bands from 0.05 pp below a cutoff up to but excluding the cutoff. For hundredths the width is 0.005 pp. Whole percentages preserved every band at ages 40–49: rounding switches to 3% and 8% exactly at the 2.5% and 7.5% cutoffs. At integer cutoffs it switches 0.5 pp earlier. Whole rounding changed 65,334 categories at ages 50–69 and 9,838 at ages 70–89.

Table S3. Sensitivity of the printed equations. “Higher” uses all inputs in the row. “Not retained” uses only unrounded crossings on 1 mmHg steps within a cell. Cholesterol comparisons use one decimal. HDL offsets are in mmol/L.

| Assumption | Inputs | Higher, n (%) | Crossings | Not retained, n (%) |
|:-------------------|-----------:|------------------:|-----------:|--------------------:|
| Whole percent | 2,528,000 | 75,172 (2.974) | 19,673 | 13,213 (67.2) |
| One decimal | 2,528,000 | 13,323 (0.527) | 19,673 | 11,758 (59.8) |
| Two decimals | 2,528,000 | 1,325 (0.052) | 19,673 | 1,262 (6.4) |
| Midpoints | 256,000 | 1,382 (0.540) | 1,984 | 1,206 (60.8) |
| HDL −0.4 | 2,304,000 | 10,976 (0.476) | 16,949 | 9,798 (57.8) |
| HDL −0.2 | 2,304,000 | 11,752 (0.510) | 17,585 | 10,424 (59.3) |
| HDL unchanged | 2,304,000 | 12,299 (0.534) | 18,050 | 10,836 (60.0) |
| HDL +0.2 | 2,304,000 | 12,802 (0.556) | 18,412 | 11,273 (61.2) |
| HDL +0.4 | 2,304,000 | 13,255 (0.575) | 18,610 | 11,586 (62.3) |

**Cholesterol.** Non-HDL midpoints were 3.5, 4.5, 5.5 and 6.5 mmol/L. In the last five rows we shifted HDL and total cholesterol equally, preserving non-HDL. We retained only non-HDL tenths supported at every offset: 3.0–6.4 mmol/L for women and 3.0–6.6 for men. We matched age, sex, region, smoking, pressure and non-HDL. At the original HDL, rounding changed 12,299 bands. After each nonzero offset, rounding still changed bands, but never at those same positions.

**Pressure spacing.** For each spacing we paired every integer starting pressure with its higher endpoint in the same cell. The fraction of unrounded crossings not retained on the same pair was 12,084/37,302 at 2 mmHg, 10,197/77,754 at 5 mmHg and 6,932/103,630 at 10 mmHg. An interval can overlap its neighbors. Counting the ten possible starting offsets separately at 10 mmHg gave 6.4–6.9%. Changing the spacing changes which transitions we count, not the band at any individual pressure.

**Chart edges.** We joined the four pressure rows to form 31,600 lines from 100 through 179 mmHg. For each cutoff we found the first pressure reaching it before and after rounding. We compared locations only when both crossings were observable. Joining the rows recovered counterparts for 481 of 711 previously unpaired unrounded crossings and 508 of 614 rounded ones. Of 20,487 unrounded crossings, 8,259 stayed on the same step, 11,998 occurred one or two mmHg earlier after rounding and 230 had no rounded crossing in range. Another 106 crossings occurred only after rounding. Thus 59.7% did not stay on the same 1 mmHg step even without internal cell boundaries.

## Which inputs do printed examples represent? {.unnumbered}

We made separate post hoc comparisons on published or archived inputs. They do not add observations to Table S2. We did not query a calculator website.

**World Health Organization (WHO).** We compared all 29,400 laboratory and 14,700 nonlaboratory labels in the WHO website PDFs with the existing appendix transcription. All agreed. A correction states that the appendix changed but does not identify any values [@whocorrection]. The labels give whole percentages. Colors follow the rounded numbers. Compared with the unrounded calculation, the color was one band higher in 1,831 laboratory and 1,048 nonlaboratory cells, never lower.

The article [@whocvd2019] gives five regional percentages for smokers aged 60 without diabetes, with systolic pressure 140 mmHg and total cholesterol 5 mmol/L. For example, the calculation for a man in central Asia gives 19.60%, but the text and chart both give 30%. All five text values match the cells. None matches the literal calculation rounded to the nearest percent.

We read the line coordinates in Figure 2 at seven ages for eight groups in each of 21 regions. Across 1,176 positions, median absolute distance from the plot was 3.33 percentage points (pp) at the labeled values, 2.03 pp after adding 2.5 years and 0.21 pp at the inferred midpoints of all three bands (also 150 mmHg and 5.5 mmol/L). At the final settings, 1,140 positions were within 0.5 pp and all were within 1 pp. These distances describe artwork, not unrounded answers. They support, but cannot prove, a midpoint interpretation.

**SCORE2.** All four examples for smokers aged 50 in the article [@score2] agree with the literal calculation to tenths. None equals the corresponding Figure 3 cell. For men in the lowest and highest risk regions, the text gives 5.9% and 14.0%, versus cells of 8% and 19%. For women it gives 4.2% and 13.7%, versus 5% and 18%. The grouped inputs are ages 50–54, pressure 140–159 mmHg and non-HDL cholesterol 4.0–4.9 mmol/L. This is a software check, not an estimate of the effect in cohorts [@hagemanchart].

**SCORE2-Diabetes.** Appendix 1 [@score2diabetes] describes its point estimate as differing by up to 4 pp from the online calculation. We used the authors’ Appendix 2 workbook as a local comparator, not as evidence of what a live service would return. Among the original 39 cases, four absolute gaps exceeded 4 pp. All four exceeded 4.5 pp. The same four also differed by more than 4 pp from the corresponding graphic or archived display even allowing 0.5 pp for the integer and 0.05 pp for the display. They were graphical cases 6 and 7 and form cases 23 and 28. We retained form case 13, which falls below our kidney function limit.

For example, consider the published 60-year-old nonsmoking woman in the very-high-risk region, diagnosed at 60. Systolic pressure is 140 mmHg, total and HDL cholesterol are 5.5 and 1.3 mmol/L, HbA1c is 50 mmol/mol and estimated glomerular filtration rate is 90 mL/min/1.73 m². On page 5 the seven terms give $-3+11+2-1+0+3+0=12$ points, or 26%. The workbook gives 20.62619% and the graphic 20.6%.

Of the ten archived form refusals below age 55, seven passed the study validator. The other three had diagnosis after current age, diagnosis at 25 or a filtration rate of 44. We recalculated the seven separately. All seven implementation scores agreed with the workbook within 0.000001 pp. The points chart differed from the workbook by more than 4 pp in two cases and by more than 4.5 pp in one. In case 20, aged 49, three points gave 9% versus 15.82% in the workbook. All ten refusals remain in the original record.

**Other limits.** The 2008 Framingham workbooks [@framingham] retain a numerical result behind the upper display limit. The Globorisk reference [@globorisk] shares calibration data with the implementation; unresolved redistribution terms exclude new panels.

We did not substitute SMART2 for original SMART [@smart; @smart2]. Five of 13 published examples lacked disease duration. For the other eight, the available clinical model A formula [@smartthesis; @smartroutine] gave values 6.81 to 16.03 pp below the displays after unit conversion. Neither tested concentration convention reproduced the displays. For SMART2, dividing systolic pressure by ten has support in the article. The additional centering shift that helped reproduce the 30 and 20 archived European displays is an inference. The rounds share a control; they are not 50 independent observations.

# S2. Which software changes did the tests reach? {.unnumbered}

## Two targeted searches {.unnumbered}

We required an explicit account of a repair, an identifiable parent and revised version, comparable ten-year functionality and a locally runnable path under the applicable terms. The first search examined eleven repository histories and twenty additional commit queries. We kept 12 changes from seven repositories. The original tests were specified before this search. We knew the changes when we developed the generator.

Before the second search we recorded the generator, its software and input digests, the earlier comparisons and exclusions. We excluded 171 repositories and 174 commit identifiers already reviewed. Across 25 commit queries, two of which failed, and five history pages, we identified 777 distinct commits in 279 repositories. We excluded 165 commits under prior rules and recorded explicit decisions for 44 plausible leads. We stopped after the first completed batch with four qualifying repositories. We read the patches to identify callable functions. The local timestamps document sequence, not blinding or registration.

Each comparison used the same translated input in the parent and revised functions. Unsupported fields were removed consistently across strategies. We did not test complete applications. An absolute change greater than 0.000001 pp, a different reported class or a change between a score and documented refusal counted as an alarm. We retained the native precision. A missing result, unsupported translation, timeout or harness error did not count as a numerical match or a detection.

## Original selection and generated requests {.unnumbered}

For each sex, let $u$ and $v$ be age and systolic pressure minus their respective interior values. We calculated the rank of the rows $(u,v,uv)$, then summed the two ranks. This measures independent changes in those three terms, not independence of people. Coverage counted distinct flag values, categories, units and optional-input states by sex. At each budget we divided rank and coverage by their respective attainable maxima. A zero maximum counted as satisfied. We maximized the smaller fraction, then their sum. All remaining ties received equal weight.

The generator instead varied pairs of inputs, flag combinations, adjacent boundary values and the forms in which a field could be absent. It kept omitted fields, explicit nulls and measured zero distinct. It constructed 20,107 requests across 31 runnable tasks. The study validator accepted 16,661. A further 560 checks concerned population facts. Cases were reserved against later sampling even if the final test sequence did not use them.

We selected 16 distinct requests in order. We cycled through the largest gain in within-sex pair coverage, the closest approach to an applicable cutoff and the largest separation between specified equation versions. A missing or repeated objective reverted to coverage. For interfaces with input validation, even positions cycled through supported stress cases. We supplied only valid inputs to pure equations. The unrestricted valid searches used 12,708 local calculations for 33 cutoff and 14 version objectives. These design costs are additional to the paired calls.

## Changes reached within five paired calls {.unnumbered}

Table S4. Changes known during design. Original: balanced selection. Ordered: generated inputs including supported stress tests. Separate examples earn no credit.

| Change and source | Original | Ordered | Why the distinction matters |
|:-------------------------------|:---------|:----------|:-------------------------------------|
| [PCE female terms](https://github.com/cyhuang76/alice-gamma-net/commit/5b05f58476ac94cd4b9ff3b4396a6873133e2315) | Yes | Yes | Three log terms were missing. |
| [PCE cutoff equality](https://github.com/Aabyyss/PulseIQ-/commit/76296c51deeb1886f1c910f20583818efd40610b) | No | Yes | A displayed score had to fall exactly on a cutoff. |
| [SCORE2 steps and centers](https://github.com/laurapiro17/medikquantis/commit/9b45ec720c856fccb87f448d64e12ece5f3b407a) | Yes | Yes | Both age branches changed; only the younger one matched the specified equation on all 40 checks. |
| [SCORE2 regional scales](https://github.com/dvicencio/RiskScorescvd/commit/55660d2fa6a19c23bab024deeb45edc581c06a38) | Yes | Yes | The developer favored a table over a conflicting example. |
| [SCORE2 fractional age](https://github.com/dvicencio/RiskScorescvd/commit/ccaaaa3b8b820194af65ef0f1150ddd060d2a777) | No | Yes | Integer ages could not test the gap at 69.5 years. |
| [PREVENT heart failure](https://github.com/vlmurthylab/vmtools/commit/ce5792854ad3567b2bb6224153f92ba1227ec28c) | No | Yes | The corrected age product is active only above BMI 30. |
| [PREVENT batch indexing](https://github.com/vlmurthylab/vmtools/commit/cf2294b41247588a436407fdd4b6b831a53e3958) | No | No | A mixed vector exposed the problem. A scalar call could not. |
| [Framingham pressure](https://github.com/clay-good/sophiewell.com/commit/0affb200c789f012182d69ab2a59996bd55005c3) | No | No | A later stress request reached the guard. |
| [Framingham age](https://github.com/clay-good/sophiewell.com/commit/66253ffb37ca4954761bfa5f0df62ed2e9696019) | No | Yes | The revision refused an out-of-range age. |
| [Framingham lipid order](https://github.com/clay-good/sophiewell.com/commit/740ec599c7f7c488956626c7506f6f4ff1e84b57) | No | Yes | HDL exceeded total cholesterol. |
| [PCE positive lipids](https://github.com/clay-good/sophiewell.com/commit/b92bf889dcede0cf55e3e930bb912016c170fa6f) | No | No | A later stress request used negative HDL. |
| [QRISK3 diabetes types](https://github.com/ohtf/clincalc/commit/49e3599bcb8f6fc6a83757af505360a2834c3c81) | No | Yes | Two indicators could encode a contradiction that one category could not. |

Table S5. Repositories first examined after recording the generator. Counts refer to the full 16-request sequence, not the five-call detection budget. The diagnostic inputs were kept separate.

| Revised source | Changes in generated calls | Separate check |
|:-------------------------|:---------------------|:---------------------------------------|
| [Framingham default](https://github.com/abusuraihsakhri/framingham-risk-calculator/commit/c09c0170b038ab53c67976b0a2ea6536dc3c553d) | 16/16, including five new refusals | The comparable point output changed from 15% to 8.6%. The default also changed to a continuous model. |
| [SCORE2 age products](https://github.com/djibe/recommandations-medicales/commit/839352777516cfbe4a5433dd4f09d7ba67cbb4c8) | 16/16 | With centered predictors at zero, 3.9% became 3.29%. The previous code used fixed products. |
| [Framingham HDL table](https://github.com/nerdocs/medimetry/commit/d9cd170b0bcf8d3c5e01c605385c4e79779cddad) | 0/16 | At HDL 47 mg/dL the [published example](https://pmc.ncbi.nlm.nih.gov/articles/PMC3673738/#T5) changed from 7.3% to 8.6%. |
| [SCORE2 availability](https://github.com/xino00/Calculadora_Lipidos/commit/29cfd58ca98796540c0930c1800348974ad9d224) | 0/16 in each age branch | Setting an additional history flag restored a score at ages 55 and 75. The underlying calculation did not change. |

## Selection, cost and uncertainty {.unnumbered}

**Could selection matter?** Of $b$ requests, suppose $h$ raise an alarm. No choice of five exposes a change if $h=0$. Every choice exposes it if fewer than five are quiet. Only the remaining changes can distinguish selection rules on this set. We classified each entry point separately. Those for the same change agreed.

Table S6. Which five-request sets expose the change? “Selected” uses the original balanced rule or generated order. “Random” gives mean detection probability for uniform selection without replacement.

| Search and input set | No set | Some sets | Every set | Selected | Random |
|:-------------------------------|-------:|--------:|--------:|---------:|---------:|
| Known: original | 9 | 2 | 1 | 3/12 | 24.79% |
| Known: generated, valid only | 7 | 3 | 2 | 5/12 | 36.10% |
| Known: generated, with input checks | 1 | 9 | 2 | 9/12 | 57.45% |
| Later: original | 1 | 1 | 2 | 2/4 | 52.72% |
| Later: generated, valid only | 2 | 0 | 2 | 2/4 | 50.00% |
| Later: generated, with input checks | 2 | 0 | 2 | 2/4 | 50.00% |

On the same generated inputs with input checks, the specified order detected 75.00% of known changes, versus 57.45% for uniform selection and 36.86% for the balanced rule averaged over ties. Those changes informed the design. On later changes the three rules had to agree, so the comparison provides no independent evidence for the ordering rule.

For a set of $b$ requests with $h$ alarms, random ordering gives probability $\binom{b-h}{k}/\binom{b}{k}$ of no alarm in the first $k$ calls. With at least one alarm the mean first position is $(b+1)/(h+1)$. Otherwise we charged the full budget. We enumerated tied sets and averaged within each entry point, then within each patch. We weighted patches equally. The generator used its specified order.

Reach means that at least one available input raised an alarm. The full sets differ in size. All six gains over the original selection required new inputs. One changed a numerical answer, three changed acceptance and two changed a category or its return type. Among the four changes classified as arithmetic before this comparison, the original rule detected three and the generated order detected four. Four gains over the valid-only sequence involved fractional age, an age limit, lipid ordering and incompatible diabetes flags. All three selections exposed the same two later changes (Table S6). A change with two entry points received up to ten paired calls.

For the 12 known repairs the original balanced strategy used 4.07 paired calls on average before alarm or exhaustion, compared with 2.58 for generated order. In the later group both used 3.00. The four-call comparison gave the same detection counts as five calls. Giving repositories equal weight changed detection on the known repairs to 35.71% and 85.71%, respectively. Omitting one later repository at a time left either one or two detections in three for both rules. These are finite comparisons, not estimates of a population rate.

An original bank contained one affected Framingham point-table request among 46. Uniform selection had a 5/46 chance to include it. This accounts for its slightly higher mean detection in the later group (52.72% versus 50.00%). Neither generated set included a changed entry. The five original unaffected comparisons had 204 paired calls. The enlarged control set included those calls and covered 284 distinct combinations of comparison and input. The two later controls were the younger and older numerical branches of the same SCORE2 patch, 62 paired inputs each. No control raised an alarm.

**Change versus correctness.** The older SCORE2 calculation in Table S4 changed on 40/40 inputs but still differed on 40/40 at tenths. Omitting the subtraction of the sex-specific mean reproduced all 20 female and four male revised answers. Substituting three male coefficients reproduced the other 16. This post hoc calculation did not change the alarm labels. For the separate availability patch in Table S5, using the program’s cholesterol conversion (division by 38.67 rather than multiplication by 0.02586) reproduced all 124 valid scores in both revisions. A stable numerical difference need not be the subject of the repair.

## A correction to an equation is not a programming defect {.unnumbered}

The American Heart Association corrected the ten-year PREVENT terms for HbA1c in two predictor sets [@prevent; @preventcorrection; @preventupdate]. We compared preventr 0.12.0 with 0.12.1 and 0.12.2 [@preventr]. We did not run licensed Association software. Four complete inputs per affected model, one per sex and diabetes combination, exposed all 24 numerical changes across three outcomes and two models. Rounding hid one. Omitting the add-ons exposed none. Age extremes alone detected a change but covered only two of four branches per task. The 780 paired base, SDI and UACR outputs did not change.

Separately, a repair to the PREVENT calculation in PooledCohort [@pooledbmi] allowed omitted BMI for ASCVD and total CVD. Both revisions still required BMI for heart failure. Complete age-extreme inputs missed the repair. Neither this case nor the preventr correction contributed to the two repair searches.

# S3. What can be learned from partial answers? {.unnumbered}

## Relationships and numerical anchors {.unnumbered}

A relationship test checks a necessary consequence of an equation rather than a known answer [@chenmetamorphic]. For each sex we made 15 Framingham lipid calls: a central input, eight continuous endpoints, three single flag changes, one combined high input and two equivalent-unit calls. We required acceptance of 30 requests and checked 30 relationships. Four compared units, 16 compared ordering and ten checked the equation’s structure. We used mmol/L = mg/dL × 0.02586 for cholesterol and percent = 0.09148 × mmol/mol + 2.152 for HbA1c [@ngsp].

For percentage $p$ strictly between 0 and 100 define $z(p)=\log[-\log(1-p/100)]$. At fixed sex and flags the Framingham equation [@framingham] makes this quantity affine in the logarithm of each continuous predictor. We used endpoint values to reconstruct the interior and the individual effects to reconstruct a combined high input. A common shift of all transformed scores within a sex preserves these relationships while changing absolute risk.

The checks exposed 17 of 18 deliberately introduced single faults. Applying the same wrong conversion on both paths escaped detection. In a separate experiment, reversing the sex labels or exchanging the smoking and diabetes fields each triggered two alarms. Together the changes restored the expected ordering [@wongmutants]. All 60 checks passed even though all 30 scores changed, by up to 13.33 pp. We introduced the faults; we did not observe them in the released calculator.

For both missed scenarios, every one of the 26 direct workbook comparisons detected the error with unrounded answers. At tenths only seven of the 26 detected both. Testing a mathematical relationship and testing an absolute value answer different questions.

An anchor is a direct numerical comparison on one standard-unit request. With exact identities and answers, the interior, one endpoint per continuous variable and three flag changes determine the remaining answers per sex. This requires 16 anchors for lipids and 14 for BMI across both sexes. At tolerance $\tau=0.000001$ pp, residuals can accumulate. On the fixed panels we constructed responses that violated only the omitted comparison for 25 of 26 lipid calls and 21 of 22 BMI calls. For the remaining female interior, interval propagation bounded the error by $0.845\tau$ and $0.914\tau$, respectively. These are minima for those panels and identities, not counts sufficient to verify the whole equation.

Choosing tests to expose known faults also has a cost. On 52 Framingham lipid calls, the 576 five-call sets that caught all seven original faults caught 6.10 of eleven later faults on average. All 74 sets maximizing flag and unit coverage caught ten later faults but averaged only 5.14 original faults. We already knew the faults; these counts do not estimate prospective performance.

## Two-input changes {.unnumbered}

For two positive predictors write $u_i=\log(x_i/x_{i0})$, where the subscript 0 denotes the center. Consider adding $\sum_{i<j}\beta_{ij}u_i u_j$ to the transformed score, leaving all other terms unchanged. A change to one centered predictor alone gives zero for every added product. For a common sex and flags, evaluate the center, each low input alone and both together. The contrast

$$z_{11}-z_{10}-z_{01}+z_{00}=\beta_{ij}u_i u_j$$

isolates that pair under the stated model. Additive errors cancel too. A nonzero contrast rejects additivity at those four inputs; it does not identify a unique cause. At the 36 development inputs, both workbooks agreed with the port within tolerance. The 18 four-corner tests reuse those answers.

With shared interaction coefficients across sexes, the earlier exact comparisons identify two of three BMI terms and four of six lipid terms. Each new pair can add at most one independent row. Varying pressure with BMI, and separately age with HDL and pressure with HDL, completes the two designs. With finite tolerance, two additional BMI and five additional lipid comparisons are necessary and sufficient to constrain all the proposed low pairs. With printed tenths the two rank-completing lipid inputs could still miss a 2.08 pp error elsewhere. Across 144 simulated single interactions, the four-corner checks raised 144 alarms before rounding, 49 at tenths and 12 at whole percentages.

## Identifying compatible calculations from displays {.unnumbered}

We required one version, increment and display rule per source. Each equation branch had its own coefficients, shared across all observations on that branch. Under nearest rounding with ties upward, a displayed value $y$ at step $s$ requires $p$ in $[y-s/2,y+s/2)$. Under truncation it requires $[y,y+s)$. We intersected these intervals with attainable percentages. When either rule was possible, each had to explain the entire set of answers. We did not choose a rule separately for each input. A numerical enclosure spanning a rounding edge remained indeterminate. The main audit does not assume the tie rule of an undocumented display.

For a slope change $d$ and transformed input $x$, the shift in $z$ is $xd$. Transform the display bounds, subtract the original $z$, divide by $x$ and intersect all rows with the allowed half-unit of the last printed digit. Reverse the endpoints for negative $x$. At zero the unchanged calculation must fit. We report feasibility only after one common change reproduces all displays. Allowing all printed terms to vary at once gives a separate exclusion test: a row outside the resulting bounds rejects the whole explanation, whereas overlap on each row does not imply a common solution.

For survival $S$ and centering constant $C$, only the offset $\log(-\log S)-C$ is observable. No number of scores can distinguish changes that leave it fixed. For the two later MESA examples without CAC, five individual parameter changes fit. Among 244 synthetic questions, one leaves at most three of these five after any answer. This is a predicted separation, not a new observed display.

For each question we minimize the largest number of candidates consistent with any one answer. We break ties by most disjoint pairs, then first request identifier in lexical order. This optimizes one question, not the whole sequence. No separation on a finite set does not establish mathematical identity. Table S7 counts questions until no further distinction is possible.

Table S7. Calculations distinguished to tenths on 1,464 valid generated inputs. Reynolds inputs exclude diabetes.

| Task | Inputs | Calculations | Pairs separated | Questions at most |
|:---------------------|-------:|-------------:|--------------:|--------------------:|
| MESA without calcium | 244 | 2 | 1/1 | 1 |
| MESA with calcium | 308 | 2 | 1/1 | 1 |
| PCE | 732 | 3 | 3/3 | 2 |
| Reynolds men | 92 | 1 | No distinct pair | 0 |
| Reynolds women | 88 | 4 | 5/6 | 1 |

**Pooled Cohort Equations.** The printed constants [@pce], Estimator Plus constants and Omnibus constants [@omnibus] give three numerical calculations. The first selected input gives 27.1% for Plus and 27.2% for the other two. In the latter case the next input gives 6.5% for the printed calculation and 6.6% for Omnibus. Allowing truncation as well as nearest rounding gives six candidates and requires up to three questions.

No single original question separated all three versions at tenths. In contrast, 313 of 4,081 accepted archived inputs did. We therefore specified a separate follow-up. For $H=\exp(z)$ the derivative of the score with respect to $z$ is $100H\exp(-H)$, at most $100/e$. Where the slopes agree, multiplying the span of the offsets by this upper bound limits the score span to less than 0.06254 pp for White women, 0.05887 pp for White men and 0.09197 pp for Black men. Three distinct nearest-tenth displays require a span greater than 0.1 pp. These are historical equation labels, not recommendations for risk assessment.

Only the equation for Black women also differs in its slopes. With total cholesterol 225 mg/dL, HDL 60 mg/dL, no smoking, diabetes or blood pressure treatment, we tested ages 40, 49, 59, 69 and 79 at every even systolic pressure from 90 to 200 mmHg. Of these 280 positions, 42 gave three distinct displays. The largest minimum distance from a rounding edge exceeded 0.02546 pp, at age 79 and 180 mmHg. The calculated answers were 35.2% (printed), 34.8% (Plus) and 34.9% (Omnibus). These local calculations were not product queries. We did not add this question to the original comparison.

**Reynolds.** The published men’s equation and the archived arithmetic coincide here [@reynoldsmen; @cookcode]. For women, the study compared observed and predicted outcomes at eight years. The Model B Box specifies baseline survival of 0.98634 for ten-year prediction [@reynoldswomen; @reynoldsfix]. We used that equation as printed. We transcribed the arithmetic of the 2014 program [@cookcode] without running SAS. Its baseline of 0.989057 is not the published ten-year value.

Holding the program’s slopes and centering value fixed, we compared two reconstructions. The first uses 0.98634 directly. The second extrapolates from eight to ten years at constant hazard: $0.989057^{10/8}=0.986340012$ to nine decimals. Both reproduce all 16 Table 6 displays to the nearest tenth, whereas the unmodified program arithmetic reproduces none. The displays cannot tell us the exact calculation used. Neither reconstruction replaces the published equation.

The derivative bound limits the difference between those two reconstructions to less than 0.00003324 pp. None of the 88 original inputs distinguished them at tenths or hundredths. On a separate pressure line for a 62-year-old woman we inverted each intervening rounding edge. No pressure on the integer, tenth or hundredth grids gave different tenths. Six of 110,001 thousandth-grid pressures did. At 111.037 mmHg the two answers display as 2.3% and 2.2%. This tests numerical resolution, not the precision of a clinical measurement.

# S4. Scores between tested inputs {.unnumbered}

## Crossing a cutoff {.unnumbered}

We assigned equality to the upper category. We compared the unrounded scores first and then rounded both independently, half up. Rounding can hide an existing crossing or create a new one. These operations are distinct from interpreting an existing display. We used only endpoint-specific cutoffs, including the historical 7.5% PCE illustration, the PREVENT ASCVD cuts of 3%, 5% and 10% [@dyslipidemia2026], the QRISK3 cut of 10% [@nice238], age-specific European cutoffs [@escprevention] and World Health Organization chart bands [@whocvd2019].

On 4,081 accepted archived inputs, Plus gave lower scores than the printed PCE equation on 2,067 female inputs and higher scores on 2,014 male inputs. The three calculations disagreed across 7.5% on four inputs before rounding and four at tenths. Only one input recurred. The farthest original disagreement was 0.04517 pp above the cut. For the Black women’s equation, bounding the log-hazard shift at all predictor extremes restricted possible disagreement to printed scores from 7.500000% to below 7.600586%. This post hoc bound concerns the equations, not undocumented software.

The PREVENT correction moved 3/73 paired HbA1c-model estimates and 12/128 full-model estimates down an ASCVD category. None moved up before rounding; at tenths the full model gained one upward crossing. For SCORE2-OP two continuous calculations switched sides of 15% in opposite directions. Rounding hid both. Counts concern synthetic cases and chart inputs, not people at risk.

## Lower bounds without training {.unnumbered}

We evaluated five ages on each of 60 age lines, giving 300 existing scores on 31 runnable tasks. A quadratic with one shared age-squared coefficient has the same second difference at equally spaced ages for both sexes. In the Framingham lipid example, hold untreated systolic pressure at 145 mmHg, total cholesterol at 225 mg/dL and HDL at 60 mg/dL, with no diabetes or smoking. At ages 30, 52 and 74 the female and male second differences are 3.33808 and 9.24092 pp. An error bounded by $e$ per score changes each difference by at most $4e$. The gap therefore requires a maximum error of at least $(9.24092-3.33808)/8$, about 0.73785 pp. All six values are sufficiently far from zero and 100 for clipping not to avoid the bound.

Including ages 31 and 73, the smallest attainable worst error falls to 0.01016 pp when the two curvatures can differ. This relaxation helped on 27 of 29 tasks with both sexes. It concerns a restriction within a calculator, not shared weights across calculators. These are optima on finite controls, not fitted model errors.

For a polynomial of degree $d$, the difference of order $r=d+1$ on equally spaced inputs is zero. Its absolute weights sum to $2^r$. Dividing the absolute reference contrast by that sum bounds the maximum error from below. For clipped scores, cap this bound by the minimum distance of the reference values from zero or 100. Below that distance clipping cannot be active on the tested nodes.

At age 74 on the male line above, vary HDL alone from 21 to 99 mg/dL. The four scores at 21, 47, 73 and 99 mg/dL are approximately 60.22405%, 35.26646%, 25.05595% and 19.51424%. Weights $(1,-3,3,-1)$ give a lower bound of 1.2597 pp for any quadratic in HDL. The argument does not apply to a logarithmic input or nonlinear response transformation.

## Straight lines and adaptive spacing {.unnumbered}

On an interval of length $L$, if $|f''|\le M$, the error of the line joining the endpoint scores is at most $ML^2/8$. Conversely, if curvature has one sign and magnitude at least $m$, the midpoint contrast gives a lower bound $mL^2/16$ for any affine approximation. Disjoint blocks give lower bounds on the number of internal breakpoints when clipping cannot be active. On the HDL line above, a continuous piecewise linear score needs at least 2,065 pieces to remain within 0.000001 pp and 3,894 chords suffice. At 0.1 pp the respective counts are six and 18. These counts do not specify a network architecture.

We kept the original QRISK3 model C [@qrisk3] scores at 10 mmHg intervals and connected adjacent scores by straight lines. The 120 lines cover each completed age from 25 through 84 in each sex. Other predictors were fixed at the interior settings: BMI 31.75 kg/m², cholesterol ratio 5.5, pressure standard deviation 14 mmHg, Townsend index 1.5, reference categories and no risk flags. We varied systolic pressure from 90 to 200 mmHg. The calculations concern real equations with the specified decimal constants. They do not certify a floating-point program.

Let $p$ be the unrounded reference, $e$ an upper bound on approximation error and $c$ the category cutoff. For a display step $s>0$, the approximation reaches the upper category at the raw value $t=(\lceil c/s\rceil-1/2)s$. Without rounding, $t=c$. Agreement is guaranteed if $p<\min(c,t-e)$ or $p\ge\max(c,t+e)$. Failure of this test leaves the interval undecided.

For each undecided one-mmHg interval we bracketed the reference crossing of 10% and the original chord crossing of 10%, 9.95% or 9.5%. Only the approximation was rounded in this comparison. We used 64-digit outward arithmetic and bisected to a switch-edge resolution of $10^{-18}$ mmHg. We clipped both switching locations to the interval. Their distance gives the width of disagreement because the two functions have the same direction of monotonicity. We also checked both closed endpoints and verified a witness for every disagreement. We did not replace the original chord with shorter ones during this test.

Table S8. Classification of 13,200 closed one-mmHg intervals per display rule. No downward disagreement or undecided interval remained. A shared endpoint counts only once among the 13,320 line–integer readings.

| Approximation | Initially undecided | Agree throughout | Up somewhere | Distinct integer disagreements |
|:---------------------|--------------:|---------------:|-------------:|-------------------:|
| Unrounded | 40 | 13,169 | 31 | 1 |
| Nearest tenth | 50 | 13,153 | 47 | 17 |
| Whole percent | 188 | 13,013 | 187 | 157 |

For the unrounded chord, nine of the 40 intervals agreed throughout. The other 31 span 30 lines. On the male age-49 line, the chord crosses near 172.981636 mmHg and the reference near 173.093597 mmHg. Thus the same integer reading of 173 is part of two affected intervals. The total width of disagreement over all lines is approximately 2.334135 mmHg. Neither width nor interval count estimates a population frequency.

For the adaptive comparison let $H=\exp(z)$ and let $b$ be the slope of $z$ in pressure. We bounded $|f''|=100b^2|H(1-H)\exp(-H)|$ using the two hazard endpoints of each unit interval and any enclosed extrema at $(3\pm\sqrt{5})/2$. We rounded the bounds upward. On a block from integer $i$ to $j$ with largest cell bound $M$, the following number of equal chords suffices:

$$K(i,j)=\max\left(1,\left\lceil (j-i)\sqrt{M/(8e)}\right\rceil\right).$$

Uniform spacing uses one block. The adaptive cost is the minimum over last-block starts $i$ of the preceding optimal cost plus $K(i,j)$, starting with zero at 90 mmHg. Add one endpoint per line. This minimizes the count only for the specified class of certificates. At the original line-specific limits it required 1,287 instead of 1,440 knots, saving 153 on 89 lines and tying on 31. At a common 0.01 pp limit the totals were 1,359 versus 1,548. With positions shared across lines, taking the maximum cell curvature over lines required 15 instead of 17 positions. Each line still needs its own values. A score-error guarantee does not guarantee identical categories.

**ClinRisk Ltd., 2017.** Retain the [original warning](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/src/cvd_risk/qrisk3/qrisk3.py#L3-L15) with QRISK3 scores. The user must verify the implementation against the original. Inaccurate scores can lead to incorrect treatment. No calculator website was queried.

# S5. Secondary experiment: approximation after verification {.unnumbered}

## Scope and separation of profiles {.unnumbered}

The audit compares an implementation with a developer reference. This separate, conditional experiment will compare an approximation with that implementation. A network could reproduce a software error exactly. Its predictions cannot resolve a source conflict or count toward the primary audit. Exact calculation remains the default.

We will ask whether sharing weights increases or decreases approximation error relative to separate networks [@standley]. Before fitting, the reviewed task list, exclusions and evidence hashes must be published under the protocol. Each task requires a defined domain, unrounded same-version developer agreement, no unresolved conflicts and permission for the proposed uses. Training labels will come only from the local implementation.

The two Framingham variants and QRISK3 are candidates, not an approved training set. Printed PCE and MESA with measured CAC lack qualifying unrounded evidence. SCORE2-Diabetes has a noncommercial comparison only. With fewer than two eligible tasks, we will report the reference audit alone. Base PREVENT-ASCVD is unavailable for its primary band analysis, named timing and distance figure. We will not substitute QRISK3, which has a secondary cutoff.

We will sample uniformly within the intersection of supported ranges, except for log-uniform positive UACR and high-sensitivity C-reactive protein. Age will be an integer. Category labels, sex, disease flags, age at diagnosis and applicable missingness must satisfy the task specification. Unknown clinical history is not proof of eligibility. The study ranges are engineering choices, not estimates of a population distribution.

We will split each family’s underlying profiles before projecting them into related variants. We will exclude development examples, reserved reference cases and duplicate underlying or projected profiles across partitions. Each task will have 16,384 training, 10,000 broad evaluation and 32 export-check inputs. Separately, we will take at most 100,000 candidates per eligible group and keep the first 500 per side within 0.25 pp of the nearest applicable cutoff. The lower cutoff wins ties. We will report shortfalls without refilling. At a hypothetical yield of 0.5%, the probability of filling a 500-case slice in 100,000 independent draws is only 50.6%.

## Matched networks and training budgets {.unnumbered}

We will use Python 3.13, NumPy 2.5.4 and scikit-learn 1.9.1. All arms will use identical input widths, task and category indicators, explicit missingness masks and aligned predictor definitions. We will standardize observed training values within task, use divisor one for constant fields and set missing or inapplicable standardized values to zero. Two hidden layers of 64 rectified linear units will predict fractions. Adam will minimize squared error at learning rate 0.001 without regularization, tuning or early stopping. We will retain raw percentages, count clipping to 0–100% and evaluate clipped values. Exported numerical predictions must agree within 0.00000001 pp.

For each seed from 0 to 4, networks will share initial weights, per-task inputs and permutations. Each independent fit will take 64 batches of 256 profiles per epoch for 40 epochs, or 2,560 optimizer updates. For $K$ tasks, the update-matched network combines one batch per task in each step, using $256K$ examples. The batch-matched sensitivity uses batches of 256 in shuffled task order for $2,560K$ updates. Both schedules equalize exposure; they do not equalize compute. We will check the optimizer counters and keep all seeds.

## Partner effects, training size and alternatives {.unnumbered}

For a target, let $E(S)$ denote its absolute error on one input with the other tasks in subset $S$ included. At fixed width and update count we will fit every nonempty task subset and reuse independent and full shared fits. For each of $m$ possible partners, we will average its incremental error over all orders of entry [@datashapley]. A subset of size $k$ not containing that partner receives weight $1/[m\binom{m-1}{k}]$. The contributions must sum to the shared minus independent error for every input and seed. Adding a task changes batch size. Swapping one partner for another at the same size is a separate contrast.

We will repeat training from initialization on nested prefixes of 256, 1,024, 4,096 and 16,384 inputs, fitting preprocessing on each prefix. Each task contributes 655,360 presentations at every size. We will compare five deterministic ridge regressions [@ridgedocs]: linear; quadratic with pair products; quadratic with separate age curvature by sex; additive cubic splines by sex; and equation-informed terms. Splines use fixed knots at 0.25, 0.50 and 0.75 of the input range. The equation-informed alternative uses known transformations but learns its intercept and slopes, not the published coefficients. It predicts log cumulative hazard for the candidate equations. We will add 0.0001 times the sum of squared slopes to mean squared error on each response scale. The intercept is unpenalized.

We will report errors at every size and the earliest tested size matching or improving on full independent mean absolute error (MAE) at that and every larger size. We will leave the entry blank if none qualifies. Four further disjoint training samples plus the original will be crossed with the five paired fit seeds on fixed broad inputs. A deterministic regression contributes one fit per training sample and size. We will report the spread of marginal sample and seed means and the root mean square residual after removing both effects. These are descriptive differences, not independent replications of the evaluation sample.

## Errors, uncertainty and resource use {.unnumbered}

Signed error is approximation minus implementation, in pp. With a compatible unrounded reference, approximation minus reference equals approximation minus implementation plus implementation minus reference. Absolute errors do not add. We will keep post-fit discrepancies even if they would have changed initial eligibility. We will report refusals, bias, tails, the largest error with its sign and each crossing direction. At extreme errors we will vary one input at a time and examine valid ages at the raw and clipped maxima.

Within this secondary experiment, the main contrast is shared minus independent absolute error on the broad inputs under matched updates. We will average over the five paired fits for each profile, then over profiles, tasks within each family and represented families equally. With all three candidates QRISK3 receives one half and each Framingham task one quarter. We will also report equal task weights, each task and seed, the fit range and the alternative budget. Negative values favor sharing on this metric only.

These comparisons are descriptive. A single represented family supports a within-family contrast only. We will not select an arm, a seed or a subgroup on the basis of its results. Contrasts by partner, sample size, alternative model, subgroup or threshold are secondary descriptions, not separate tests of superiority. An empty slice has no estimable rate. No comparison changes the primary verification count.

We will resample underlying profiles 2,000 times within family and eligibility stratum. Each resample preserves related variants and all paired predictions. Pointwise 2.5th and 97.5th percentiles reflect input variation conditional on the fitted models. On 10,000 independent broad profiles, one binary proportion has standard error at most 0.50 pp and a pointwise 95% Wilson half-width at most 0.98 pp [@morris; @browninterval]. Neither figure applies to MAE, simultaneous comparisons or smaller subgroups. We will count one category movement per broad input and report enriched counts by cutoff and original side, separately. No clinical pass criterion is established.

We will time the first paired seed only, including validation and restoration of output order. Ten single-thread processes will run five warmups and 30 rotated rounds for exact, independent and update-matched shared scoring on identical mixed batches of 32 and 1,024. We will report median and 95th-percentile latency, paired differences from 2,000 resamples of process medians, training time and installed and model bytes, including inactive weights. Timing and subgroup findings are hardware- and design-specific. A speed difference would not establish a reason to replace an exact calculation.

# S6. Reproducing the development evidence {.unnumbered}

Following Kim and Kim [@kimbenchmark], we provide machine-readable tables separately from the article. From the project root, follow the README for setup and replay. Paths below are relative to `experiments/audit/`; tables are in `development/`.

**Start with a disagreement.** From the project root, run `python3 -S -m experiments.audit.demo` with Python 3.13. This offline example compares the calculation and the reported answer on the same input. It includes the two different values printed for one SCORE2-Diabetes input. Successful replay means the discrepancies recur, not that every score agrees.

**Inventory.** Join `tasks.csv` and `coverage.csv` by task identifier. `comparisons.csv` records source, precision and outcome, with identifiers and digests for restricted bulk inputs. `reconciliation.csv` and `reference-pairs.csv` separate arithmetic from reported answers. `contribution-index.csv` identifies prior reports. `eligibility-rules.csv` and `eligibility-probes.csv` separate population criteria from software refusals. `readiness.csv` records plans, not completed checks.

**Which answers are available?** The shared ledger keeps decisions but omits 223 archived answers, 155 fixed reference values and their residuals. The version table gives numerical pairs only for constructed inputs. Offline tools retain limited controls with source notices for noncommercial verification, separate from the article. An omitted answer is not a refusal. Ten diabetes form requests were refused. Two SMART2 treatments were unsupported.

**Limits of offline replay.** For the PREVENT version test, a recorded match strictly inside a rounding interval identifies one possible displayed tenth. Offline replay asks whether the earlier calculation also falls in that interval. It does not independently verify the archived answer. The full development calculation uses the original observations. Separate source notices apply to numerical examples and to the fixed workbook and C results that remain in the archive.

**Original workbooks.** The two Framingham 2008 workbooks and SCORE2-Diabetes 2023 Appendix 2 remain external. The optional `preflight --check-workbooks` command checks their hashes and recalculates the fixed controls in temporary copies with LibreOffice Calc. It compares all three records with `fixtures/engine-controls.csv`, including the digests of the answers. These controls are not additional observations. The development command checks the local ClinRisk 2017 C reference separately. No calculator website is used.

**Source and version checks.** Run `python -m experiments.audit.evidence_scope` to rebuild `evidence-scope.csv` (Table S1), `panel-scope.csv` (the four selection groups and their member variants), `pce-intermediates.csv` (four printed sums), `prevent-resolution.csv` (including branches without displays) and `probe-choice.csv` (Table S6). The selection groups describe existing evidence, not new results.

**Conflict checks.** The development command writes `display-contrasts.csv` for MESA and Reynolds and `diabetes-displays.csv` for the different sources of tenths. The switch position in pp is 0.05 minus the bias in that file. For the European charts, `score2-order.csv` identifies reversed pairs by cell number, `score2-precision.csv` bounds the five remaining discrepancies and `score2-presentation.csv` compares rounding rules. The figure command in the README regenerates Figure 1 and its data from the three chart tables below.

**European charts.** `esc-cell-bands.csv` compares colors, percentages and calculated bands. `esc-color-cases.csv` gives the three-pressure example. `esc-pressure-steps.csv` pairs crossings by age and parameter set. To repeat the color extraction rather than check a digest, `experiments.audit.esc_figure` reads three local PDFs with Poppler and compares the readings with `fixtures/esc-colors.json`.

**Rounding sensitivity.** Run `python -m experiments.audit.esc_sensitivity` offline to recompute the printed-equation rows. `esc-profile-bands.csv` cross-tabulates bands 0–2 before (rows) and after rounding (columns). `esc-step-sensitivity.csv` pairs intervals; the combined counts already include each offset. `esc-boundary-shifts.csv` matches crossings across the full pressure range. The development command also reconstructs the program calculations. Do not pool scenarios.

**Chart follow-up.** The separate source list is `fixtures/chart-sources.json`. The ordinary run checks the stored `fixtures/chart-replay.json` and the digest of `fixtures/diabetes-points.csv`. Only the direct run retrieves the pinned PDFs, reads the plotted lines and points tables, and recalculates Appendix 2 in LibreOffice Calc. The four SCORE2 comparisons use the existing Figure 3 transcription. The original workbooks and charts are not in the archive.

**Repairs.** The two search records are `fixtures/repair-screen.json` and `fixtures/probe-screen.json`. Their companion source records identify both revisions, provenance and terms. `probe-contrasts.csv` gives paired changes by repair; `probe-means.csv` gives full-set reach, costs, alternative selectors and repository weights. `probe-witnesses.csv` is separate from the scored requests. The offline replay reads recorded outcomes. Only the native replay executes historical code.

**Partial references and bounds.** `relation-summary.csv`, `anchor-omissions.csv`, `interaction-menu.csv` and `rectangle-trials.csv` record the finite tests. `fingerprint-questions.csv` and `fingerprint-pairs.csv` concern the original inputs. `fingerprint-branch.json` and `fingerprint-resolution.json` contain the separate PCE and Reynolds calculations. `band-changes.csv` records direction. `pressure-crossings.csv` gives the switch brackets and witnesses; `pressure-grids.csv` records the partitions. The ClinRisk and SCORE2-Diabetes notices accompany the numerical evidence.

**Status.** The protocol was frozen on December 29, 2026, before new observations. The verification terms cover the included development evidence only. The offline checks do not authorize a new panel. A software smoke test uses separate inputs and seeds and cannot populate study tables. No weights, predictions or outcome data from the earlier studies enter the planned comparison. The article’s disclosure of analytical and writing assistance also applies to this supplement; human verification remains pending.
