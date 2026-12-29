# What does a matching score verify? A protocol for auditing 32 cardiovascular risk calculator variants

**Protocol frozen 29 December 2026. No confirmatory results. Not for patient care.** If the previous version of a calculator also gives the expected answer, that example cannot verify an update. The [article](paper/manuscript.md) asks how many of 32 variants can be checked against a developer reference for the same version. The [supplement](paper/supplement.md) gives the individual comparisons, source conflicts and test inputs. A separate neural approximation experiment is conditional on the reference audit. It cannot verify a calculator.

**[Protocol tag](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/tree/audit-protocol-v1) · [Scientific file hashes](experiments/audit/protocol-lock.json).** The freeze fixes the methods before new observations. It is not registration or a study result. The article remains a pre-results draft.

**Before copying evidence:** the project’s numerical development evidence is available for noncommercial research verification. Retain the [verification terms and source notices](docs/third-party.md#verification-terms), credit the sources and identify changes. This permission does not extend to training or future outputs.

**What could we check?** Existing evidence covers [31 of 32 variants](experiments/audit/development/evidence-scope.csv). Only 15 have any unrounded developer comparison. Seven have a mismatch at some precision. Six conflicts remain open; the seventh mismatch is consistent with the published intermediate sum in a Pooled Cohort example. These are exploratory checks. [Four new panels are planned](#frozen-scope), and at most three variants can meet the combined criterion. Lack of access does not imply a faulty calculation.

**What will the new checks test?** [Cross-tabulating the existing evidence with the plan](experiments/audit/development/panel-scope.csv) shows that six variants without new panels account for 184 of 188 mismatches. The other four are from SCORE2-Diabetes prose and archived displays, not the workbook selected for comparison. The four panels will test new inputs against named developer references. They cannot settle the earlier source conflicts.

**Can the example detect a correction?** All 30 archived PREVENT outputs for the two affected predictor sets fit the correction. [Thirteen also fit the earlier calculation](experiments/audit/development/prevent-resolution.csv). Among five heart failure answers with HbA1c as the sole optional predictor, none could distinguish the versions. All ten profiles used female equations.

**Does the category agree?** In [one SCORE2 example](paper/tables/audit-development/threshold.pdf), the unrounded score reached 2.5% at 171 mmHg but the displayed tenth reached it at 170. Across the two European charts, rounding raised the band on [13,323 of 2,528,000 inputs](experiments/audit/development/esc-profile-bands.csv) (0.527%). Of 19,673 unrounded [within-cell crossings](experiments/audit/development/esc-pressure-steps.csv), 59.8% did not recur on the same 1 mmHg step. One measure counts inputs, the other counts crossings. Neither estimates a patient frequency.

[Replay a discrepancy offline](#offline-reviewer-demonstration) · [Check a local implementation](#check-your-calculator-offline) · [Build the paper](#draft-paper)

[Inventory](experiments/audit/tasks.csv) · [Frozen protocol](experiments/audit/protocol.json) · [Development coverage](experiments/audit/development/coverage.csv) · [Paired checks](experiments/audit/development/comparisons.csv) ([QRISK3 warning](docs/third-party.md#qrisk3-clinrisk-disclaimer)) · [SMART2 sensitivities](experiments/audit/development/smart2.csv) · [Version differences](experiments/audit/development/versions.csv) · [Author decisions and limitations](docs/audit-review.md) · [Targeted search](paper/related-work.csv)

## Check your calculator offline

**Portcheck** sends synthetic requests to a local calculator and reports differences from recorded development cases. Python 3.13 is sufficient. The checker needs no installed packages, services, workbooks or patient records. It covers 31 variants. Original SMART has no executable baseline. This is a regression test, not a clinical validation or a comparison with an official calculator for every task.

From the project root, try the [working Framingham adapter](experiments/audit/framingham_example.py). It calculates both 2008 equations from the [published coefficients](https://www.framinghamheartstudy.org/fhs-for-researchers/fhs-risk-functions/cardiovascular-disease-10-year-risk/), without reading the answers.

```sh
python3 -S -m experiments.audit.portcheck --demo --intake
python3 -S -m experiments.audit.portcheck
python3 -S -m experiments.audit.portcheck Framingham-CVD-labs --schema
python3 -S -m experiments.audit.portcheck Framingham-CVD-labs --intake --json \
  --run python3 -S experiments/audit/framingham_example.py > report.json
```

1. **Select the exact task.** With no arguments the checker lists the variants. Inspect `TASK --schema` for the version, fields, accepted units, categories, rules and cutoffs. The input ranges belong to the study wrapper. They are not medical limits.
2. **Connect your implementation.** Read one UTF-8 JSON object from standard input. For each `requests` entry use its `kind`, `inputs` and `units`. The task ID is at the top level. Do not repair invalid inputs or fill missing fields. Return one JSON object mapping every request ID to an unrounded percentage from 0 to 100 or the string `"refused"`. Do not send fractions, logs or `null` as scores. Send logs to standard error. Use `--step 0.1` or `--step 1` for displayed percentages only.
3. **Test population rules separately.** With `--intake`, the same batch includes `kind: "intake"` requests. Return `"eligible"`, `"ineligible"` or `"unknown"` for the listed conditions. Missing history is unknown, not absence of disease. Without this option the report still checks input acceptance but marks intake as untested.
4. **Review and replay.** Put all checker options before `--run`. It runs the supplied program once, without a shell, with a 30-second timeout (`--timeout SECONDS`). Run only trusted local code: this is not a sandbox. The checker never calls a website. Do not connect it to calculator services. To avoid launching a program, export the requests and check the returned file instead.

```sh
python3 -S -m experiments.audit.portcheck Framingham-CVD-BMI > requests.json
python3 -S experiments/audit/framingham_example.py < requests.json > answers.json
python3 -S -m experiments.audit.portcheck Framingham-CVD-BMI --check < answers.json
```

**Reproduce one failure.** This example deliberately returns a score when the measured-calcium equation has no calcium input. The command should exit **1**, not accept zero as a missing measurement.

```sh
printf '%s\n' '{"MESA-CHD-CAC/omitted:cac":0}' | \
  python3 -S -m experiments.audit.portcheck MESA-CHD-CAC --only missing/omitted:cac --check
```

Use `--only CHECK_ID` to export or rerun one assertion. A single answer tests a refusal, score, eligibility decision or band; two test equivalent units; four test an interaction. For file exchange, regenerate the small request batch with the same options and return only those answers. Keep the original batch if the failure depends on order or state.

Exit **0** means all selected checks matched, **1** means at least one difference, blocked test or indeterminate comparison, and **2** means malformed data, unavailable task or adapter failure. `--json` includes the full batch, expected and observed responses, individual checks keyed by ID and summary. Counts of checks are not counts of independent profiles. A refusal blocks a numerical comparison; it is never a score of zero.

[How to interpret the report](docs/audit-review.md#interpreting-a-portcheck-report) · [Control bank](experiments/audit/development/port-controls.json) · [Use restrictions and notices](docs/third-party.md#audit-inputs-and-outputs)

## Two errors that pass together

We reversed sex labels and exchanged the smoking and diabetes fields in synthetic Framingham lipid cases. **Each error alone triggered two alarms. Together they passed all 60 checks that used no reference scores.** All 30 scores changed, by as much as 13.33 percentage points. Comparisons with the workbook still caught the errors. This is a deliberately altered example, not a defect observed in the calculator.

Run the example with Python 3.13 from the project root. It needs no installed packages, workbook, network or patient data.

```sh
python3 -S -m experiments.audit.relations --demo
```

To test another implementation, omit `--demo` to print the [30 requests](experiments/audit/development/relation-panel.json). Run each as specified. Pipe a single JSON object into `python3 -S -m experiments.audit.relations --check`. Use the request IDs as keys and unrounded percentages or `"refused"` as values. Exit 0 means the relationships held, not that the scores were correct. Exit 1 indicates an alarm or unresolved check; exit 2 indicates invalid input. Only the demo reads [recorded port outputs](experiments/audit/development/relation-example.json).

[Why the two errors mask each other](docs/audit-review.md#what-checks-without-reference-scores-can-miss) · [Single errors](experiments/audit/development/relation-summary.csv) · [Paired errors](experiments/audit/development/interaction-summary.csv) · [All software routes](experiments/audit/development/route-relations.csv) · [ClinRisk notice](experiments/audit/development/ClinRisk.md) · [SCORE2-Diabetes notice](experiments/audit/development/SCORE2-Diabetes.md)

## How many reference answers are enough?

**One unrounded answer caught both errors that escaped the relationship checks.** Any of the 26 standard-unit calls worked. With simulated rounding to tenths, only seven choices caught both. With whole percentages none did. This concerns two known failures, not arbitrary software errors.

The [numerical analysis](docs/audit-review.md#how-many-reference-answers-are-enough) distinguishes catching those failures from constraining all the answers. On the fixed lipid panel, 16 well-chosen comparisons suffice with exact equalities. At the usual numerical tolerance, 25 of the 26 standard-unit comparisons are necessary to guarantee agreement on all 26. The four alternative-unit responses require separate attention.

```sh
python3 -S -m experiments.audit.anchor_check
python3 -S -m experiments.audit.anchor_check --check < experiments/audit/development/relation-example.json
```

Replace the example file with the same unrounded JSON used by `relations --check`. The [offline checker](experiments/audit/anchor_check.py) first tries 16 comparisons and all 60 relationship and acceptance checks at a stricter tolerance. It reports which other responses follow from those checks. If that screen is inconclusive, it compares all 30 responses at the original tolerance. Add `--direct` to skip the screen. Exit 1 means a numerical or structural exception; exit 2 means invalid input. All 30 calculator responses are still required. Every one of the 18 single changes and 153 pairs in this experiment triggered the full comparison. The bounds depend on earlier checks against the workbook, not on treating the port as a reference.

## Testing two inputs together

A simulated Framingham error involving age, pressure and body mass index (BMI) escaped all 36 earlier BMI examples. **Lowering pressure and BMI together exposes it.** At age 52 with all flags off, change pressure from 145 to 90 mmHg and BMI from 29.25 to 18.5 kg/m². The center and each single change alone miss this error.

For interactions between pairs of continuous log inputs, [one extra BMI and two extra lipid comparisons](experiments/audit/development/interaction-minima.csv) identify all coefficients with exact earlier answers and effects shared between sexes. To imply agreement on every proposed joint input at 0.000001 percentage points (pp), [two BMI and five lipid comparisons](experiments/audit/development/interaction-menu.csv) are necessary and sufficient from this menu. With separate effects, use two and five **per sex**. These counts assume the other terms are correct and use the unrounded high-case answer.

Without a reference score, the [rectangle checker](experiments/audit/rectangles.py) compares both changes together with each change alone and the center. Its 18 checks share 36 requests. On 144 deliberate single changes it raised 144 alarms with unrounded answers, 49 at tenths and 12 at whole percentages. It cannot detect arbitrary errors in the individual effects.

```sh
python3 -S -m experiments.audit.rectangles --demo
python3 -S -m experiments.audit.rectangles --demo --step 1
python3 -S -m experiments.audit.rectangles --check < experiments/audit/development/rectangle-example.json
```

Omit the arguments to print the [requests](experiments/audit/development/rectangle-panel.json). For `--check`, supply one JSON object with all request IDs and percentages or `"refused"`. For displays use `--step 0.1` or `--step 1`; add `--cap` for the category `">30"`. Exit 0 means every interval is bounded and compatible with zero interaction. Exit 1 means at least one alarm, blocked check or unbounded interval. Exit 2 means invalid input. A compatible response need not be correct.

[Proof and counterexamples](docs/audit-review.md#which-extra-framingham-inputs-close-the-gap) · [Workbook replay](experiments/audit/fixtures/rectangle-replay.csv) · [Historical changes](docs/audit-review.md#do-the-checks-detect-documented-changes)

## When rounding changes which cases disagree

**Four disagreements before rounding, four after it. Only one involved the same input.** We compared three calculations of the 2013 Pooled Cohort Equations on 4,081 accepted inputs at the historical 7.5% cutoff. Rounding each answer to tenths hid three disagreements and created three others. The count alone missed that change.

The [paired results](experiments/audit/development/band-changes.csv) separate raw and rounded comparisons, both directions and chart categories. The [numerical contrasts](experiments/audit/development/band-shifts.csv) list strict refusals separately. The [distance analysis](docs/audit-review.md#when-do-scores-cross-a-cutoff) separates the farthest observed crossing from a bound derived from the equations. Neither gives a treatment rule.

## Does one testing rule work across calculators?

We used five calls to cover as many input states as possible, separately by sex. Every tied selection caught both earlier challenges on QRISK3, SCORE2-Diabetes and PREVENT with urinary albumin-to-creatinine ratio (UACR). **The same selections caught only one or two of six new QRISK3 challenges.** The full pool lacked a joint change in age and systolic pressure. The rule also skipped every case that exposed a pressure-only change.

Run the exact counts from the project root without site packages or network access:
 
```sh
python3 -S -m experiments.audit.transfer_check
python3 -S -m experiments.audit.transfer_check --all
```

The second command also shows the four-call comparison and the historical preventr correction and negative control. The replay uses [input states](experiments/audit/development/transfer-inputs.json) and separate [alarm IDs](experiments/audit/development/transfer-alarms.json), not calculator code. `develop` regenerates both records. See [methods and limitations](docs/audit-review.md#does-the-test-selection-rule-transfer), [per-target counts](experiments/audit/development/transfer-targets.csv), [the ClinRisk notice](experiments/audit/development/ClinRisk.md) and [SCORE2-Diabetes terms](docs/third-party.md#score2-diabetes-attribution).

## Which historical repairs did the tests expose?

The test rules were set before a targeted search. We replayed **12 documented patches in seven public repositories**. The fixed input banks exposed three. Separate examples reproduced all twelve changes but did not count as detections. Five unaffected comparisons produced no false alarms in 204 paired requests. These are selected revisions and synthetic inputs, not an estimate of defect prevalence.

With five requests, balancing categorical coverage against independent changes in age and systolic pressure found the same three patches as boundary testing and coverage alone. Uniform selection detected 24.79% on average versus 25% for each of those rules. The distinction mattered more on the six simulated QRISK3 changes: the balanced rule averaged 3.51 on the original pool and 5.38 after adding eight joint inputs. Boundary testing caught all six on the enlarged pool. The balanced rule lost coverage of other faults on two calculators.

Run the paired analysis offline with the Python standard library. `--all` includes the individual comparisons and four-request results.

```sh
python3 -S -m experiments.audit.repair_check
python3 -S -m experiments.audit.repair_check --all
```

[Search and exclusions](experiments/audit/fixtures/repair-screen.json) · [Source pairs, separate witnesses and limits](docs/audit-review.md#which-historical-repairs-did-the-tests-expose) · [Selection method](docs/audit-review.md#how-do-rank-and-coverage-compare) · [First alarms](experiments/audit/development/repair-prefixes.csv) · [Simulated changes](experiments/audit/development/rank-summary.csv) · [Repeat the native runs](#replay-the-historical-repairs)

## Do generated tests find unfamiliar repairs?

**The later comparison cannot establish that the ordering helped or that the methods are equivalent.** In five paired calls, the generator and the earlier balanced rule each detected the same two: a Framingham calculation replacement and a SCORE2 interaction correction. Neither found the other Framingham point-table repair or the SCORE2 change that required a separate history flag. Separate examples reproduced both misses. No alarm occurred in 124 new unaffected pairs.

On the 12 changes used for development, the generator exposed nine versus three for the original rule. None of the six extra changes could be exposed by **any** input in the original set. Full sets differ in size. On the same generated set, the specified order found 75% in five paired calls per entry point versus [57.45% on average under uniform selection](experiments/audit/development/probe-means.csv). We fixed the method before the new search and the translations before execution, but read patches. An alarm establishes a changed answer, not a verified correction.

Of the six additional detections on known changes, only one was a numerical difference between two scores. Three were new refusals, one was a change of category and one replaced a function object with a category. On the later generated inputs the first two changes affected every request; the other two affected none. The original set gave a choice on only one change: a single revealing input among 46 for the Framingham point table.

```sh
python3 -S -m experiments.audit.probe_check
python3 -S -m experiments.audit.probe_check --all
```

The offline replay verifies the stored inputs and outcomes, then counts every tied selection at four and five calls. To generate your own test files for a named variant, use the [study environment](#development-and-replay):

```sh
"$py" -m experiments.audit.probe_plan MESA-CHD-CAC --output "$tmp/calcium-probes"
```

`catalog.json` keeps missing, explicit null, zero and measured values separate. `valid.json` and `stress.json` give ordered menus of 16 calls with units and objectives. Use only inputs the target interface can represent. `eligibility.json` checks population facts, not whether the software returns a number. The same command works for [31 variants](experiments/audit/development/probe-inventory.csv); original SMART has no executable specification.

[Design and misses](docs/audit-review.md#did-generated-tests-find-unfamiliar-repairs) · [Paired changes](experiments/audit/development/probe-contrasts.csv) · [Results and costs](experiments/audit/development/probe-means.csv) · [Source pairs](experiments/audit/fixtures/probe-sources.json) · [Repeat the native comparison](#regenerate-the-test-menus-and-replay-the-new-repairs)

## Which versions fit displayed scores?

**One synthetic input can distinguish three Pooled Cohort calculations at tenths.** Use the equation for a Black woman aged 79, untreated systolic pressure 180 mmHg, total cholesterol 225 mg/dL, HDL 60 mg/dL, no smoking and no diabetes. With nearest-tenth rounding the printed constants give **35.2%**, Estimator Plus **34.8%** and Omnibus **34.9%**. These are local calculations, not product queries. Another implementation could give the same answer.

From the project root, run the standard-library checker. The first command shows the separate diagnostic. The second gives it a simulated answer. The third starts with the original synthetic menu, where the three calculations need up to two questions.

```sh
python3 -S -m experiments.audit.fingerprint PCE-2013 --refine
printf '%s\n' '{"refined":34.8}' | python3 -S -m experiments.audit.fingerprint PCE-2013 --check
python3 -S -m experiments.audit.fingerprint PCE-2013
printf '%s\n' '{"0:edge:age:79:-1":27.2}' | python3 -S -m experiments.audit.fingerprint PCE-2013 --check --json
python3 -S -m experiments.audit.fingerprint Reynolds-Women --refine
python3 -S -m experiments.audit.fingerprint --verify
```

Use `MESA-CHD`, `MESA-CHD-CAC`, `PCE-2013`, `Reynolds-Men` or `Reynolds-Women`. Use only non-diabetic Reynolds inputs. `--schema` lists units, labels and limits. `--menu` exports the requests. Give `--check` one JSON object with all answers from one build. Each key is a menu ID with a numerical percentage or a new ID with `{"inputs": {...}, "display_pp": 4.2}`. `refined` names the supplemental PCE or female Reynolds input. Use percentages, not fractions. Do not send patient data or query a service.

Set `--step` to `1`, `0.1` (default), `0.01`, `0.0001` or `0.000001`. Use `--rule nearest` (half up), `truncate` or `either`. One rule must fit the whole transcript. The report separates fixed calculations from changes within printing precision. It chooses the next unused input that leaves the fewest candidates in the worst case, separately for each set. No match means the catalog cannot explain the answers. No separating question means the available menu cannot guarantee a distinction. Neither conclusion identifies a software defect.

[Method and limits](docs/audit-review.md#which-versions-can-displays-distinguish) · [Known sources](experiments/audit/development/fingerprint-sources.csv) · [Pair separations](experiments/audit/development/fingerprint-pairs.csv) · [Adaptive paths](experiments/audit/development/fingerprint-paths.csv) · [Supplemental PCE calculation](experiments/audit/development/fingerprint-branch.json)

## Offline reviewer demonstration

**An equation can agree with the software and disagree with the example in its own paper.** For MESA without calcium, both calculations give 8.61365%, outside the interval for the published 9.3%. With measured calcium of zero, the separate equation gives 3.05898%, compatible with 3.1%.

From the project root, run this with Python 3.13 and no installed packages:

```sh
python3 -S -m experiments.audit.demo
```

The [demo](experiments/audit/demo.py) recalculates five MESA and Reynolds examples. It then checks a single SCORE2-Diabetes input against three recorded answers and compares changes in continuous scores and printed labels in three chart cells. It needs no network, workbook, calculator installation or training. Successful replay means the **disagreements also reproduce**. See the [case inputs and source identifiers](experiments/audit/development/reviewer-cases.json) and retain the [SCORE2-Diabetes notice](experiments/audit/development/SCORE2-Diabetes.md) for noncommercial verification.

The [exploratory source comparison](docs/audit-review.md#how-reference-selection-changes-the-conclusion) separates [all 32 tasks by reference type](experiments/audit/development/reference-sensitivity.csv) from [comparisons on identical inputs](experiments/audit/development/reference-pairs.csv). Five conflicted tasks matched the printed equations on the cases examined. The sixth matched the recalculated workbook. None of those matches cancels the conflicting outputs.

## Frozen scope

**29 December 2026: all four comparisons retained.** The author kept both Framingham workbooks, local QRISK3 and SCORE2-Diabetes Appendix 2. The last is for noncommercial comparison only. This decision does not authorize collection, distribution of paired outputs or model fitting.

**Which files can travel together?** The [file review](docs/third-party.md#protocol-distribution) separates project code, study evidence, material with conditions and external originals. The archive is not a single MIT or CC BY deposit. The [case ledger](experiments/audit/development/comparisons.csv) retains outcomes but omits some recorded answers. See [what offline replay can establish](paper/supplement.md#s6-reproducing-the-development-evidence) before interpreting a blank field.

**Four reference audits and five local modeling decisions cover six of the [32 tasks](experiments/audit/development/readiness.csv).** Only Framingham 2008 (BMI and lipids) and local QRISK3 2017 have both. These three candidates represent two families. No training roster has been selected.

**At most three of 32 can meet the combined criterion under this protocol.** Twenty-six variants have no executable developer reference in this project and two are excluded. The four planned panels use 40,000 task checks on 30,000 underlying profiles because Framingham shares inputs. Count fully matched panels out of all four. Keep the primary count out of 32: even perfect workbook agreement cannot remove the prior SCORE2-Diabetes conflict. No prospective checks have been run. See the [pre-freeze review](docs/audit-review.md#pre-freeze-review--25-december-2026).

- **Audit only:** SCORE2-Diabetes 2023. The noncommercial comparison uses the authors' local Appendix 2. The conflicting prose and form results still prevent a pass.
- **Local modeling only:** PCE-2013 at printed precision and MESA with measured coronary calcium. Neither has an unrounded match with developer code or a developer workbook for the specified version. MESA needs a match at positive calcium.
- **Development only:** [both Globorisk variants](docs/third-party.md#globorisk-calibration) remain in the denominator but are excluded from new panels. Six tasks have executable comparisons, including these two. The [engine controls](experiments/audit/fixtures/engine-controls.csv) use fixed development inputs, not new audit cases.

These [task decisions](docs/audit-review.md#executable-reference-review) do not start collection or fitting. The primary PREVENT-ASCVD band analysis is unavailable. QRISK3 is secondary, not a replacement. The [scientific self-review](docs/audit-review.md#scientific-self-review--24-december-2026) is internal. No new manual entries or clinical acceptability tests are planned. All [32 clinical limits](experiments/audit/limits.csv) remain unestablished.

The [statistical design audit](docs/audit-review.md#statistical-design-audit--decisions-before-freezing) retains **10,000 broad synthetic profiles per eligible task** for descriptive comparisons. At that denominator the worst-case standard error of one binary rate is 0.50 percentage points and the maximum pointwise 95% Wilson half-width is 0.98 points under independent sampling. Smaller subgroups have less precision. This is not a power guarantee for mean absolute error or rare failures. The separate 10,000-input reference check would detect a discrepancy occurring once per 10,000 inputs only 63.2% of the time. See [sample size](experiments/audit/development/design.json), [precision](experiments/audit/development/precision.csv), [hypothetical power](experiments/audit/development/power.csv) and [near-cut yield](experiments/audit/development/near-yield.csv).

## What this adds to earlier verification

[PyCVDRisk 2.1.2](https://github.com/m-aljasem/PyCVDRisk/tree/98024bea88a9bbc2898c8900f3082e1e47b3b293/reference) already reported the PCE crossings, Reynolds examples, SCORE2 chart misses and the SCORE2-Diabetes prose discrepancy. It also tested coefficient changes. We do not claim these as discoveries. The [claim register](experiments/audit/fixtures/contributions.csv) separates reproduction, added explanations, additional observations and unresolved questions. The [case index](experiments/audit/development/contribution-index.csv) links all 32 tasks to the pinned reports.

For example, the four previously flagged SCORE2 cells are exactly the four that differ between the article and guideline. At one cell the printed label changes sides of 2.5% while the continuous calculations stay on the same side. For MESA without calcium, one survival value at the printed slopes cannot explain both sets of screenshots. These comparisons narrow the explanations without identifying an authoritative build.

**Which mistakes escaped the checks?** We introduced nine faults one at a time in disposable scoring inputs or outputs. The existing checks we exercised flagged eight. The ninth treated explicit `null` calcium as zero. The earlier routing test omitted the field, so it did not exercise that path. The expanded test rejects both forms and accepts measured zero. Equivalent-unit checks alone also missed a wrong conversion applied to both paths; the workbook comparison caught it.

These are deliberately chosen development challenges, not observed software defects or an estimated detection rate. See [methods and results](docs/audit-review.md#fault-detection-on-fixed-inputs), [counts](experiments/audit/development/fault-summary.csv) and [individual checks](experiments/audit/development/fault-cases.csv). Neither experiment changes the study denominator or qualifications.

## Four Framingham checks

Four of the 52 lipid checks suffice to detect all seven **selected** Framingham faults. No three suffice. There are 576 such sets. Even all 52 pass/fail results cannot distinguish a common conversion error from premature rounding. Keeping the direction of each discrepancy and recording refusals separately distinguishes all seven faults from one another and the clean run in 344 of the 576 sets.

To try a [portable version](experiments/audit/lipid_check.py) without the workbook or installed calculator, run this from the project root with Python 3.13:

```sh
python3 -S -m experiments.audit.lipid_check
```

It lists five inputs for four checks and replays the recorded scores. The first check compares two calls in different units. The others use a published display, one cached Framingham Heart Study answer at age 30, and **acceptance only** at age 74. Without any workbook-derived answer, the paper, unit and endpoint checks detect five of seven faults. The shared conversion error and premature rounding escape.

To check another implementation, repeat the command with `--scores MG MMOL PAPER AGE30 AGE74`. Replace the five names with its unrounded percentages on the listed inputs, in order, or `refused`. An alarm or unresolved comparison exits with status 1. A matching pattern suggests where to look, not a proven cause. Keep the full regression tests. See [the minimum proof and diagnostic limits](docs/audit-review.md#which-framingham-checks-are-essential) and [all minimum sets](experiments/audit/development/fault-suites.csv).

## Do the four checks catch different faults?

**Five of eleven, compared with eleven of eleven for all 52 checks.** We defined the [next faults and comparisons](experiments/audit/fixtures/challenge-design.json) before running them, with the old cases and results already known. We kept the four checks unchanged. They missed both smoking omissions, two other sex-specific omissions, early HDL rounding and a 30% cap. Reversing sex labels gave the same alarm pattern as swapping the pressure terms. The four checks are useful for diagnosis only among the original alternatives.

None of the 576 earlier minimum sets caught all eleven new faults. Every set checked just one lipid in alternative units. In a separate PREVENT example, four checks chosen by age and sex all had urine measurements. They could not detect refusal of a missing measurement. See [the transfer analysis](docs/audit-review.md#how-the-checks-performed-on-new-faults) and [fault-level results](experiments/audit/development/challenge-summary.csv).

**A fair cost comparison counts calls, not assertions.** With five calls and access to all the reference evidence, the 576 sets optimized for seven original faults caught 6.10 of the next eleven on average. All 74 sets that covered the most binary predictor states and lipid units by sex caught ten. They traded away some original coverage, averaging 5.14 of seven. The strategies were compared after we knew the faults.

[Selection methods and access limits](docs/audit-review.md#comparing-tests-at-the-same-cost) · [All call budgets](experiments/audit/development/budgets.csv) · [Individual call attributes](experiments/audit/development/budget-calls.csv)

## Can the inputs establish eligibility?

**No runnable task could establish every reviewed population condition from its inputs.** The 30 primary-prevention tasks lack the relevant disease history. SMART2 checks for established disease but not clinical stability. Original SMART was unavailable.

For 58 of 70 observable task–rule combinations, the port rejected every tested violation. The study validator alone did so for 11. Neither did so for one. These counts include 59 age boundaries. On all six type 1 diabetes controls, QRISK3 agreed with the 2017 C code even though [NICE NG238, 1.1.9](https://www.nice.org.uk/guidance/NG238/chapter/recommendations#full-formal-risk-assessment) excludes that use. This is a difference between equation support and a particular guideline, not an arithmetic defect.

See the [32-task summary](experiments/audit/development/eligibility-summary.csv), [sources and individual rules](experiments/audit/development/eligibility-rules.csv), [paired controls](experiments/audit/development/eligibility-probes.csv) and [interpretation](docs/audit-review.md#which-population-rules-can-the-software-check). These development checks do not change the study roster or clinical limits.

### Check selected population rules offline

The [population checker](experiments/audit/population_check.py) reports `eligible`, `ineligible` or `unknown` **for the selected conditions only**. It does not validate scoring inputs, recommend care or admit tasks to the study. Use synthetic facts only. List tasks by omitting the task ID. Inspect the schema before submitting a JSON object.

```sh
python3 -S -m experiments.audit.population_check Framingham-CVD-labs --schema
printf '%s\n' '{"age":52}' | python3 -S -m experiments.audit.population_check Framingham-CVD-labs
printf '%s\n' '{"age":52,"prior_cvd":0}' | python3 -S -m experiments.audit.population_check Framingham-CVD-labs
printf '%s\n' '{"age":75}' | python3 -S -m experiments.audit.population_check Framingham-CVD-labs
```

The three decisions are `unknown`, `eligible` and `ineligible`. Missing history is not a negative history. Read `status` in the output: all three are successful evaluations. Unknown fields, invalid types and duplicate keys are errors. See [field requirements by task](experiments/audit/development/population-fields.csv), [predicates and sources](experiments/audit/development/population-spec.json) and [scope](docs/audit-review.md#using-the-population-checklist).

## What the known cases show

Of the fixed 32 tasks, **25 have partial evidence, six have unresolved conflicts and one lacks a usable implementation (original SMART)**. These are development classifications, not a prospective pass count.

A mismatch means that at least one pair disagreed under the specified comparison, even if an intermediate calculation reproduced the published answer. Of the 31 variants with a score, display or chart comparison, 24 still have one without captured web outputs and 21 without those outputs or chart cells. Fifteen have at least one unrounded comparison with developer code or a workbook. These nested views of the original ledger do not reclassify a variant. [Post hoc source and input restrictions](experiments/audit/development/evidence-scope.csv) · [PCE intermediate sums](experiments/audit/development/pce-intermediates.csv)

The [archived PREVENT comparison](experiments/audit/development/prevent-resolution.csv) holds the input and endpoint fixed while reversing only the two HbA1c term assignments. Seventeen of 30 recorded tenths fit only the corrected assignment; 13 fit both. These are ten profiles, not 30 independent observations. One profile was outside the strict R pressure range. Among the 27 outputs with an R pair, 14 distinguish the assignments. No current Association program was executed.

Of 89,077 numerical or chart comparisons, 1,113 used inputs that passed the study validator. All 46,660 inferred chart midpoints use fractional ages. In the validator-accepted subset there were nine mismatches in five of 28 variants. [Table S1](paper/supplement.md) gives both sets of counts. The validator is an engineering filter, not a population definition.

In [2,680 arithmetic checks](experiments/audit/development/reconciliation.csv), none exceeded 0.000001 percentage points against our separate calculations from the printed equations or the authors' recalculated workbook. These checks cover known inputs only. They neither prove which constants produced a display nor cancel a disagreement.

The [linked comparisons](experiments/audit/development/reference-pairs.csv) cover 2,625 numerical outputs but only 2,617 distinct calculation identifiers. Eight diabetes examples reuse graphical inputs. Another 63 calculations had no paired output in this comparison. The [chart follow-up](#reading-the-original-charts) is separate. Neither source counts nor repeated readings are independent observations.

| Task | What we can reproduce | What remains different |
|:-----|:----------------------|:-----------------------|
| [MESA-CHD](https://www.jacc.org/doi/10.1016/j.jacc.2015.08.035) | Table 2 gives 8.61365% without calcium and 3.05898% with measured zero. All three published displays with measured calcium agree to the nearest tenth. | Without calcium the first figure says 9.3%. Rounding survival to four decimals fits the first screenshot but none of the four [later readings](https://pmc.ncbi.nlm.nih.gov/articles/PMC5117817/figure/F6/). |
| [Reynolds-Men](https://pmc.ncbi.nlm.nih.gov/articles/PMC2752381/) | Appendix C and Cook give 20.48956%. | The example says 20.4%. Truncation and several possible coefficient precisions fit. One example cannot identify the rule. |
| [Reynolds-Women](https://doi.org/10.1001/jama.297.6.611) | Ten-year Model B specifies baseline survival 0.98634. Its printed equation matches 14/16 Table 6 displays to the nearest tenth. | The [archived program](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/reference/reynolds/source/cook_sas/risk_score_code.sas) uses 0.989057 and matches none. Its slopes and center with 0.98634 match all 16. This does not identify the original precision or display rule. |
| [SCORE2](https://doi.org/10.1093/eurheartj/ehab309) | The six-decimal regional scales reproduce all 1,536 article cells instead of missing three. | Four [guideline](https://doi.org/10.1093/eurheartj/ehab484) cells still differ. In one, 3% becomes 2% across the 2.5% cutoff. |
| [SCORE2-OP](https://doi.org/10.1093/eurheartj/ehab312) | The source parameters reduce chart misses from 172 to one in 1,024. | The remaining result is 48.500012% versus 48%. Two continuous scores cross 15% in opposite directions, although both cells show 15%. Table 3 still uses different scales. |
| [SCORE2-Diabetes](https://doi.org/10.1093/eurheartj/ehad260) | The local calculation matches all 39 recalculated workbook cases. Three parameter choices with two-stage rounding fit all 22 accepted form displays. | No single switching point within each tenth fits both the graphic and the form. The graphic and prose give 7.6% and 7.9% for identical inputs. The ten form refusals are not scores. |

**Which explanations can we exclude?** We [compared displays after cancelling a common baseline](experiments/audit/development/display-contrasts.csv). Without calcium the first MESA figure conflicts with each of 13 other readings under nearest rounding. Truncation can explain the one Reynolds example for men but not the 16 for women, even with an arbitrary common offset and uncertainty in all printed slopes.

In the SCORE2 guideline, [eight pairs switched order across regions](experiments/audit/development/score2-order.csv). Increasing regional transformations and monotone rounding cannot reverse a common ranking. No pair reversed in the article. By contrast, [coefficient precision](experiments/audit/development/score2-precision.csv) and [rounding in two stages](experiments/audit/development/score2-presentation.csv) each offer an explanation for the last SCORE2-OP difference. The [diabetes analysis](experiments/audit/development/diabetes-displays.csv) tests the graphic, text and form separately before asking what one rule could explain. These are post hoc exclusions and possibilities, not identified causes. [Methods and limitations](docs/audit-review.md#which-explanations-survive-the-known-examples).

The [archived MESA cases](https://github.com/raminrzn/mesachdpexa/blob/b8ec98b7766a4da86f394c2eaa93495ec9e6c048/tests/testthat/test-mesa.R) are separate from the published examples. The implementation rejected one input at age 85. Of the 11 numerical pairs per equation, 11 agreed to one decimal with calcium and five without it. Eight had positive calcium, seven within the study limits. These are rounded displays of an unidentified build, not new service calls.

See the [display bounds](experiments/audit/development/display-bounds.csv), [paired SCORE2 versions](experiments/audit/development/score2-versions.csv), [chart cases](experiments/audit/development/score2-chart-cases.csv) and [interpretation](docs/audit-review.md#what-would-resolve-the-six-source-conflicts). We translated the [authors’ source](https://github.com/skkceu/stata/tree/b7df4aa3af774ead8e50a4679375f2aafab9d2a3) in double precision; we did not run Stata. The two chart publications are paired, not independent samples. The WHO charts supply 44,100 printed values and colors, not unrounded reference scores.

### MESA and original SMART

For **each** MESA equation we checked [three published cases](experiments/audit/fixtures/mesa.json) and 29 age-eligible profiles from the [upstream input file](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/reference/mesa/fixtures/manual_entry_mesa_nhlbi.json). It contains no calculator answers. The 64 arithmetic checks are not 64 developer observations. The later case with calcium 260 gives 7.55203% versus 7.6% displayed; the calculator version is unknown. The port rejected age 85; the study wrapper also excluded a total cholesterol of 120 mg/dL that the port accepted. We did not query those profiles. The final Table 2 resolves the labeling error in the manuscript copy. Even allowing half a last digit in every printed parameter, the no-calcium result for Figure 2 lies between 8.324% and 8.912%, below the display interval for 9.3%.

For **original SMART**, [Dorresteijn's thesis](https://dspace.library.uu.nl/handle/1874/261025) and [Gunn's slides](https://www.bassconference.org/tutorials/BASS%202021%20Gunn.pdf) give the same clinical model A. Of [13 published examples](https://doi.org/10.1093/eurjpc/zwab093), five lack a numeric disease duration. For the other eight, the printed equation gave risks **6.81 to 16.03 pp lower** than displayed. Neither the specified hsCRP conversion nor leaving it in mg/L reproduced a display. This is a [source comparison](experiments/audit/fixtures/smart-original.json), not a test of the port. It has no original SMART export. We did not substitute SMART2.

### What may be shared

The [32-task register](experiments/audit/distribution.csv) separates running a reference, publishing paired answers, generating local scores, redistributing scores, training and releasing weights. The [source review](docs/third-party.md#distribution-review) explains each condition. Permission to run a calculator does not by itself grant rights to publish data or weights.

**Development evidence in audit-protocol-v1.** We excluded the unversioned MESA response and recalculated the display contrasts. The [case ledger and version diagnostics](docs/third-party.md#protocol-distribution) omit 378 recorded answers from the ledger and retain numerical version pairs only for constructed inputs. The offline tools still use limited, attributed controls. Keep the evidence separate from any journal deposit.

**Proposed terms for future outputs only:** after inspection and separate release approval, readers may download, copy and rerun the project's synthetic inputs, numerical answers, predictions and weights for research verification with attribution and notices. Only fresh local labels may supply training data. Exclude third-party programs and workbook material. Do not imply FHS endorsement. Keep the [ClinRisk warning](docs/third-party.md#qrisk3-clinrisk-disclaimer) with QRISK3 scores and display it or a prominent link beside them. For SCORE2-Diabetes, limit sharing to synthetic inputs and the two numerical answers for noncommercial verification. Retain the [article credit, license and change notice](docs/third-party.md#score2-diabetes-attribution). No model use.

## Rerunning the original calculators

The [recalculation results](experiments/audit/fixtures/source-replay.csv) cover 20 tasks. They reuse known examples and development controls. They do **not** add independent samples or increase the prospective pass count. The numerical tolerance is 0.000001 percentage points (pp).

| Source | What reproduced | Limit or discrepancy |
|:---|:---|:---|
| [Framingham](https://www.framinghamheartstudy.org/fhs-risk-functions/cardiovascular-disease-10-year-risk/) | All 26 recalculations: eight cached examples, two published cases and 16 controls covering both sexes, treatment, smoking and diabetes. | Those 26 checks were below the display cap. Separate controls verify the text above 30% against the uncapped formula. |
| [Globorisk R 1.0.2](https://github.com/boyercb/globorisk/tree/af8322eb15b24921dd534f30615a5dd4d327f6b5) | Per variant, 17,942 scores at ages 40 to under 75 and 3,034 older stress scores agreed. The same 103 South Sudan inputs had no score. | Of 503 inputs above 80, R returned 500 scores despite warning that it would return missing values. These are fractional ages below 81. No extension of the published age range is implied. |
| [PCE Omnibus](https://static.heart.org/ahamah/risk/Omnibus_Risk_Estimator.xls) | All four published profiles matched after accounting for the workbook’s slopes, baseline survivals and means. | None matched the unrounded calculation at printed precision. Both methods round to 5.4% for the White man; using the printed intermediate 60.69 gives the published 5.3%. |
| [Historical PREVENT S12](https://pmc.ncbi.nlm.nih.gov/articles/PMC10910659/) | All 162 checks of the nine unaffected variants agreed. For the six HbA1c and full variants, all 144 differed from the current implementation but matched after reconstructing the old labels. | These are 30 worked scores and 276 controls, not 306 independent people. The workbook predates the [2026 correction](https://professional.heart.org/-/media/PHD-Files/Guidelines-and-Statements/PREVENT/PREVENT-Update-FAQ-101426.pdf?sc_lang=en). It does not verify the amended workbook or licensed code. |

**Globorisk domain correction.** The 2015 ten-year comparison requires both baseline hazards (183 country codes) and population means (187). The intersection contains 182. The original draft accepted AND, DMA, MHL, PSE and TWN despite missing hazards. SSD has hazards but no means. All six remain rejection probes outside the sampler. We check the pinned age, sex, year and country data, not just the list of labels.

For **PREVENT-ASCVD-full**, three controls moved below 10%: 10.12% in the historical workbook versus 9.53% in the current implementation. They are the same female, no-diabetes profile with deprivation deciles 4, 5 and 6, which share one coefficient. This is one repeated pattern, not a population rate, treatment recommendation or result for the base model. The largest version difference across outcomes was 1.7105 pp for full heart failure. Complete-input controls cover both diabetes states and all ten deprivation deciles where relevant; they do not establish behavior with missing add-ons.

### PREVENT: what changed between R releases?

The [three-release comparison](experiments/audit/fixtures/preventr.csv) uses the same inputs for all three outcomes. It covers the five models in [preventr](https://martingmayer.com/preventr/news/index.html) before the correction (0.12.0), after it (0.12.1) and with direct deprivation deciles (0.12.2). This is an independent implementation of the same equations, not AHA verification.

Of 520 model cases inside our input limits, 461 were accepted under strict R checks. All **1,383 paired scores** matched the corresponding version within tolerance. The correction changed 567 scores with measured HbA1c, but only 522 changes were visible at one decimal. The largest change was 4.5075 pp for full heart failure. The two corrected releases agreed. These checks include repeated controls, not independent people.

For ASCVD, 15 comparisons moved down across a cutoff and none moved up. Rounding created one apparent upward crossing: the full-model female workbook example moved from 9.63894% to 9.98674%, displayed as 9.6% and 10.0%. Neither calculation reached 10%.

In strict mode, R rejected 59 model cases that the Python implementation scored: 21 for systolic pressure, 20 for kidney filtration, ten for body mass index and eight for low HbA1c. By default R flagged those eight HbA1c values and scored them as missing. We did not treat the substituted scores as matched inputs. In separate stress tests, R accepted HDL of 100 mg/dL but the Python implementation rejected it after conversion back to 100.00000000000001 mg/dL.

### What catches a real change?

**Age extremes detected the HbA1c correction, but covered only half the affected branches.** With four calls each to the HbA1c and full models, deliberately measuring HbA1c for both sexes with and without diabetes exposed all 24 changes across the six model–outcome combinations. The public outputs showed 23. With add-ons absent, none changed.

The [PooledCohort BMI fix](https://github.com/bcjaeger/PooledCohort/pull/3) addressed an input error in a separate implementation of **PREVENT**, not the 2013 Pooled Cohort Equations. Complete inputs missed it. Before the fix, omitting BMI caused an error for ASCVD and total CVD. After the fix both returned scores. Heart failure still required BMI. Numeric `NA` returned `NA` in both versions.

[Release strategies and controls](experiments/audit/development/release-tests.csv) · [BMI strategies](experiments/audit/development/bmi-tests.csv) · [Differences between sources, not confirmed defects](experiments/audit/development/source-tests.csv)

### WHO: what does a chart band mean?

The [WHO source check](experiments/audit/fixtures/who.csv) matched 64 slopes, eight baseline survival values, 195 country mappings and 26,768 calibration values against the [authors’ distribution](https://github.com/skkceu/stata/tree/b7df4aa3af774ead8e50a4679375f2aafab9d2a3). A separate double-precision calculation matched the Python scores at all 44,100 inferred chart midpoints and 138 accepted controls. This was a translation of the Stata source, not a native Stata run.

Every printed value and color agreed with the rounded score. Relative to the continuous calculation, the printed color was one band higher in **1,831 laboratory and 1,048 nonlaboratory cells** and never lower. For example, 4.99994% appeared as 5% in the 5% to <10% band. These counts describe the chart grid, not the frequency of changes in a population. See the [precision and domain checks](docs/audit-review.md#secondary-comparisons-on-existing-inputs).

### Reading the original charts

**SCORE2 and SCORE2-OP.** The 2021 guideline and the two articles used the same ordinal colors in all 2,560 cells, even where four integers differed. In the high-risk region, two adjacent cells for women who do not smoke, aged 40–44 with pressure 160–179 mmHg, both say 2% in the guideline. One is in the lower band and one is in the middle band. The original paper shows 2% and 3%. A reader who derives the color from the guideline integer alone misses that distinction.

At the inferred midpoints, 85 colors were higher than the band of the unrounded printed equation and none was lower. In 82 of the 85, rounding the equation to a whole percent reproduced the printed number. This compares a color with a calculation at one assumed input. In every cell the published color was attained at a corner of the printed ranges. See the [paired comparison](experiments/audit/development/esc-cell-bands.csv), [input assumptions](docs/audit-review.md#what-one-chart-cell-can-represent) and [direct color check](#repeat-individual-workbook-and-publication-checks).

Across the eight corners of the printed ranges, [982 cells span two bands](experiments/audit/development/esc-cell-bands.csv) at fixed HDL. After the input limits and measurement increments are applied, 978 still do. In each, a change in pressure alone can cross the cutoff without leaving the cell. The [pressure-step analysis](experiments/audit/development/esc-pressure-steps.csv) pairs each adjacent pressure with the next one before and after hypothetical half-up rounding to tenths. It makes no assumption that a website rounds this way.

**How much does the grid matter?** For [pairs separated by 2, 5 and 10 mmHg](experiments/audit/development/esc-step-sensitivity.csv), 32.4%, 13.1% and 6.7% of unrounded crossings were not retained on that pair. A longer interval can cover both crossing locations. [Joining the pressure rows](experiments/audit/development/esc-boundary-shifts.csv) instead of stopping at cell edges changed the 1 mmHg result from 59.8% to 59.7%. The [technical supplement](paper/supplement.md) gives the cholesterol and precision comparisons in Table S3. These checks do not change the 32-variant audit or identify the display policy of any service.

Which inputs produced a published example? The five percentages in the [WHO paper](https://doi.org/10.1016/S2214-109X%2819%2930318-3) match the printed cells, not the rounded calculations at the stated measurements. Across 1,176 plotted positions, the median absolute distance from Figure 2 fell from 3.33 to 0.21 percentage points when we used inferred chart midpoints. By contrast, the four [SCORE2 examples](https://doi.org/10.1093/eurheartj/ehab309) match the literal calculation to tenths, not the cells. Plotted lines do not supply unrounded developer scores.

The [SCORE2-Diabetes points chart](https://pmc-oa-opendata.s3.amazonaws.com/PMC10361012.1/appendix_1.pdf) differed from the authors’ workbook by more than four percentage points on four of the original 39 cases. Of ten archived form refusals, seven passed the validator. On those seven the implementation matched the workbook, while the chart differed from it by more than four points twice. These are [separate groups](experiments/audit/fixtures/diabetes-points.csv); all ten form refusals still count as refusals. This comparison does not establish what a live calculator returns. See the [replay record](experiments/audit/fixtures/chart-replay.json), [method](docs/audit-review.md#published-examples-and-chart-inputs) and [source terms](docs/third-party.md#published-charts-on-known-inputs).

## Other development checks
- The [PCE comparison](experiments/audit/development/pce-versions.csv) uses the same 20,000 known profiles. Cook’s separate implementation agreed with the printed equation within tolerance. Relative to the printed equation, Estimator Plus constants moved 12 profiles below 7.5%; Omnibus constants moved 15 below it. Neither moved any up. Among the 4,081 profiles accepted by the study wrapper, both moved the same four down. These are arithmetic checks of a historical cutoff, not 20,000 workbook runs or a new clinical band rule. See [what changed between editions](docs/audit-review.md#pooled-cohort-equations-which-constants-changed).
- For SMART2, only pressure per 10 mmHg **and** the inferred change in centering matched all 30 and 20 known European displays. There were 49 unique entries but only 41 predictor vectors. The display match does not prove the inferred adjustment, another region's calibration or the cause of an earlier model error.
- The released ClinRisk C code agreed on 107 validator-accepted QRISK3 probes. The 65 wrapper rejections were not sent to C. See the [ClinRisk disclaimer](docs/third-party.md#qrisk3-clinrisk-disclaimer). [Source pins](experiments/audit/sources.json) identify the exact upstream materials. Bulk comparisons retain case IDs, outcomes and hashes rather than republishing third-party grids.

The [reporting crosswalk](paper/reporting-checklist.csv) and [assistance record](paper/ai-use.csv) identify unfinished human checks. No [clinical limit](experiments/audit/limits.csv) is established.

## What the earlier studies cannot establish

The original shared model had a 37.393 percentage point maximum error on QRISK3. Under that interface exact scoring was faster and smaller. The [legacy supplement](experiments/audit/development/legacy.md) retains both 32-task panels and separately describes the later three-task experiment. They used different references. Neither is the new test set, a clinical margin or patient outcome evidence. The [original release](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/tag/ami-submission-r4) includes the [earlier AMI Word draft](https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper/releases/download/ami-submission-r4/Cardio_Risk_AMI.docx). The [old verifier](experiments/public_synthetic/README.md) checks aggregates, not saved predictions.

## What can a simpler model reproduce?

With one quadratic equation, age can have a different slope for each sex but its squared term has the same coefficient. **On ten existing Framingham lipid inputs, this restriction raises the smallest possible worst error from 0.01016 to 0.73785 percentage points.** The conclusion holds even if the output is clipped to 0–100%. The restriction concerns two age curves within a calculator, not weights shared across calculators.

We checked 300 archived implementation scores: five ages per sex for 29 tasks and five ages for each of the two sex-specific Reynolds tasks. Original SMART was unavailable. The table shows the smallest attainable maximum absolute errors on those controls for the three possible modeling candidates. Units are percentage points, rounded to five decimals.

| Calculator | Linear | Quadratic | Quadratic with separate age curvature by sex |
|:--|--:|--:|--:|
| Framingham BMI | 2.94039 | 0.74524 | 0.03167 |
| Framingham lipids | 2.39592 | 0.73785 | 0.01016 |
| QRISK3 | 1.77371 | 0.26909 | 0.25275 |

Allowing different curvature reduced the minimum for 27 of the 29 tasks with both sexes. These are **not fitted errors** or estimates for new inputs. They describe the best possible coefficients on these controls alone. See the [worked example and proof](docs/audit-review.md#a-bound-that-does-not-require-fitting), [exact minima](experiments/audit/development/age-minimax.csv), [witnesses](experiments/audit/development/approximation-bounds.csv) and [ClinRisk disclaimer](docs/third-party.md#qrisk3-clinrisk-disclaimer). Not for patient care.

Run the arithmetic check without a calculator installation, training or network access:

```sh
python3 -S -m experiments.audit.age_bounds
python3 -S -m experiments.audit.age_bounds --task Framingham-CVD-labs
```

## What changes between tested inputs?

**A quadratic must miss by more than one percentage point somewhere on a single HDL line.** Take the Framingham lipid equation for a man aged 74, untreated systolic pressure 145 mmHg, total cholesterol 225 mg/dL, no smoking or diabetes. Vary only HDL from 21 to 99 mg/dL. The lower bound is 1.2597 percentage points (pp), even after clipping. It applies to a quadratic in HDL, not to an equation using log HDL and a nonlinear output transformation.

On that line a continuous piecewise-linear score needs **at least 2,065 pieces** before clipping to keep every error within 0.000001 pp. Interpolating exact values with 3,894 pieces suffices. For 0.1 pp the corresponding bounds are six and 18. These counts describe the function on one line, not neurons or the performance of a trained network.

For QRISK3 we joined the exact scores every 10 mmHg by straight lines on 120 age and sex lines. The first error bound left 40 of 13,200 closed one-mmHg intervals undecided at 10%. **Nine agree throughout and 31 contain an upward disagreement.** The 31 intervals span 30 lines. Only one whole-number reading disagrees: 173 mmHg on the male age-49 line. Rounding just the approximation to tenths or whole percentages raises the number of affected intervals to 47 or 187. The reference stays unrounded. [ClinRisk warning](docs/third-party.md#qrisk3-clinrisk-disclaimer)

At the same line-specific error limits, adaptive spacing used **1,287 instead of 1,440 knots**. These are score-error guarantees, not guarantees of identical categories or clinical tolerances. [Proof and scope](docs/audit-review.md#which-intervals-actually-change-sides) · [Individual witnesses](experiments/audit/development/pressure-crossings.csv) · [Grid comparisons](experiments/audit/development/pressure-costs.csv)

```sh
python3 -S -m experiments.audit.domain_bounds
python3 -S -m experiments.audit.domain_bounds --curve Framingham-CVD-labs:hdl_chol:interior:male:74:000
python3 -S -m experiments.audit.pressure_check
python3 -S -m experiments.audit.pressure_check --curve QRISK3:sbp:interior:male:49:000
```

The [secondary design](docs/audit-review.md#which-tasks-help-each-other) compares matched networks with five regressions: linear, quadratic, quadratic with separate age curvature, equation-informed and additive cubic splines. It crosses five training samples with five paired fit seeds on fixed evaluation profiles, conditional on eligibility and publication gates. The shorter [smoke comparison](docs/audit-review.md#training-sample-sensitivity) checks the software, not which method wins. The planned study has not run.

## Development and replay

For the frozen methods and development evidence, clone the protocol tag rather than the moving branch:

```sh
git clone --branch audit-protocol-v1 https://github.com/MihneaTeodorStoica/Cardio-Risk-Paper.git
cd Cardio-Risk-Paper
```

Linux x86-64, CPython 3.13, uv, curl and a C99 compiler are required. Run from the repository root. Start each run with a fresh destination. Development downloads pinned public evidence into scratch; it does not query interactive calculators. Smoke uses separate seeds and four fixed tasks, **not** a study roster. Smoke and reference collection reject stale development evidence. After any change to scientific inputs, regenerate and review the development files before using them. The protocol lock also covers the resulting manifest. In coverage, new comparable pairs include disagreements but exclude rejections. In contrasts, individual tasks and both aggregate weightings use the same paired profile draws.

For byte-for-byte replay, use an x86-64-v3 or newer CPU (AVX2 and FMA) and set both CPU variables below before starting Python, including when you use the signed tag. The freeze machine used NumPy without AVX-512 and the Haswell kernel in OpenBLAS. Other paths can change the last bits of the control scores or the coefficients in `interaction-witnesses.csv`. The checks still require an exact match.

```sh
tmp=$(mktemp -d)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NPY_DISABLE_CPU_FEATURES=X86_V4,AVX512_ICL,AVX512_SPR
export OPENBLAS_CORETYPE=Haswell
uv venv --python 3.13 "$tmp/study"
py="$tmp/study/bin/python"
uv pip sync --require-hashes --only-binary :all: --python "$py" experiments/public_synthetic/requirements.lock
"$py" -m experiments.audit.evidence_scope
"$py" -m experiments.audit.esc_sensitivity
"$py" -m experiments.public_synthetic.report verify --root .
"$py" -m experiments.audit develop --output "$tmp/dev"
diff -ru experiments/audit/development "$tmp/dev"
"$py" -m experiments.audit preflight
"$py" -m experiments.audit smoke --output "$tmp/smoke"
"$py" -m experiments.audit verify --bundle "$tmp/smoke"
"$py" -m experiments.audit replay --bundle "$tmp/smoke" --output "$tmp/replay"
"$py" -m experiments.audit verify --bundle "$tmp/replay"
diff -u "$tmp/smoke/timing.csv" "$tmp/replay/timing.csv"
```

`evidence_scope` runs offline with the pinned study environment. It verifies the installed package and development receipts, then rebuilds and checks five descriptive tables, including the [comparison by planned use](experiments/audit/development/panel-scope.csv) from saved records. It does not fetch calculator answers, change a decision or sample a profile. The separate `esc_sensitivity` command checks the three rounding tables for the printed equations offline. It uses no source charts or stored score vectors. `develop` also checks the alternative program parameters and needs network access to the pinned source files.

`develop` checks the 12 pinned verification texts in scratch, joins the claim register to `comparisons.csv`, repeats the fault challenges, enumerates minimum check sets and rebuilds the four-check example, reference comparison and reviewer cases. It does not redistribute those texts or alter the port. The challenge files are separate from the evidence that determines qualification. For an independent check of the Framingham control bound, repeat the [workbook replay](#optional-direct-source-replay) and compare the lipid row of `engine-controls.csv`.

### Check the protocol without drawing profiles

`preflight` is read-only and offline. It verifies the installed port, scientific inputs and development files, then reports reference access, the combined pass ceiling and conditional learning weights. It checks neither a public tag nor the legal basis of a decision. A candidate is not an approved fit. To check the identity of the external originals without running Calc, supply paths outside the checkout:

```sh
"$py" -m experiments.audit preflight --framingham /path/to/gencardio_lipids.xls /path/to/gencardio_bmi.xls \
  --score2-diabetes /path/to/appendix_2.xlsx
```

To check the published freeze without starting the study, run this command in the tagged Git checkout with network access. It checks the public tag, the locked scientific files and the development manifest.

```sh
"$py" -c 'from experiments.audit import gates, readiness; lock = gates.check_protocol(); readiness.development(); print(lock)'
```

An omitted workbook is **not supplied**, not verified. See the [source instructions](#optional-direct-source-replay) below. Running `preflight` does not create a protocol lock, collect answers or authorize a release.

To test the calculation as well, add `--check-workbooks` to the same command. Supply all three originals and put `libreoffice` on `PATH`. Use an isolated, offline Calc installation. The command checks the hashes before starting Calc, uses temporary copies and compares the complete records for 32 BMI, 42 lipid and 66 SCORE2-Diabetes controls against [the pinned receipt](experiments/audit/fixtures/engine-controls.csv). A changed answer digest fails the check even if the mismatch count is unchanged. The `workbook_controls` object is empty unless you request recalculation. `develop` runs the local QRISK3 C checks separately. Neither command makes a new study draw.

In `coverage.csv`, `fresh_planned` is the number of new task checks selected, not a result. `fresh_result` distinguishes not planned, pending, incomplete, all matched and not all matched. Only determinate pairs count toward completeness. The future article export will put all selected variants in `reference-panels.md`, including incomplete panels and variants with earlier conflicts. It will retain the 32-row inventory even if no model qualifies. `fresh_max_abs_pp` is blank when there are no unrounded numerical pairs. `status` also includes prior observations and controls. Failed equivalent-unit checks are internal errors, not developer disagreements.

For a complete panel, report mismatches over planned pairs. Otherwise show observed counts only. No detected difference is a result for the specified inputs and tolerance, not proof of equivalence. The [analysis plan in Supplement S1](paper/supplement.md) distinguishes design sensitivity from inference. The conditional model experiment cannot change the verification count.

### Optional direct source replay

`develop` checks that the original source hashes, IDs, units, inputs, earlier observations and implementation scores match the [recalculation receipt](experiments/audit/fixtures/source-replay.csv). It does not launch R or Calc. Controls marked `separate replay` have no reference value in the primary row; read their aggregate here. To reproduce the external results, use `Rscript` (base R, tested with 4.2.2 Patched) and LibreOffice Calc (26.8.4.1). Get the two [FHS workbooks](https://www.framinghamheartstudy.org/fhs-risk-functions/cardiovascular-disease-10-year-risk/), the [NIH Supplemental Tables](https://pmc.ncbi.nlm.nih.gov/articles/instance/10910659/bin/NIHMS1953934-supplement-Supplemental_Tables.xlsx), and the [SCORE2-Diabetes Appendix 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10361012.1/appendix_2.xlsx) workbook for noncommercial checks, under their terms, outside the checkout.

```sh
"$py" -m experiments.audit recalculate --globorisk --pce /path/to/Omnibus_Risk_Estimator.xls \
  --framingham /path/to/gencardio_lipids.xls /path/to/gencardio_bmi.xls \
  --score2-diabetes /path/to/appendix_2.xlsx \
  --prevent /path/to/NIHMS1953934-supplement-Supplemental_Tables.xlsx \
  --output "$tmp/source-replay"
diff -u experiments/audit/fixtures/source-replay.csv "$tmp/source-replay/source-replay.csv"
diff -u experiments/audit/fixtures/engine-controls.csv "$tmp/source-replay/engine-controls.csv"
diff -u experiments/audit/fixtures/rectangle-replay.csv "$tmp/source-replay/rectangle-replay.csv"
```

The flags also work separately. The command checks hashes before execution. It runs unmodified Globorisk code and data with matched country and year, a ten-year horizon and `updated_lac=FALSE`. It disables macros in a fresh Calc profile, converts the FHS originals and clears formula caches on the calculation sheets in disposable copies. The initial XLS import alone can show `#VALUE!`; source formulas are not rewritten to suppress it. The NIH file is not interchangeable with the amended file.

`--pce` alone runs the four Appendix 7 inputs. Supply the [AHA original](https://static.heart.org/ahamah/risk/Omnibus_Risk_Estimator.xls) outside the checkout, not a resaved or archived copy. Calc reads `INDIRECT` references with Excel A1 syntax. The runner replaces inputs C3:C11, clears formula caches and checks that Omnibus B13 equals 100 times the underlying fraction in G29 of the ten-year sheet.

The [engine receipt](experiments/audit/fixtures/engine-controls.csv) covers accepted development controls other than equivalent-unit repeats. Its input hash binds case names, normalized rows, entered units, source inputs and local scores. It is not additive to the earlier replay. Each R call uses the selected variant only, with cholesterol in mmol/L for the laboratory model. Calc processes at most 32 copies at a time. We check D31 (lipids) or H31 (BMI) before display formatting. The two display cells must return the same fraction through 30% and the text `risk>30%` above it. A blank, stale or invalid result cannot count as agreement. For Appendix 2 both lipids enter in mmol/L and HbA1c in mmol/mol. B13 is already a percentage. Used alone, `--score2-diabetes` writes only its row in `engine-controls.csv`. The 39 known examples below are separate.

`prior_misses` compares the external result with the stored example at its own precision. `current_misses` compares with the current port. `matched_misses` uses workbook precision for PCE, reconstructed earlier terms for S12C/E and the current port otherwise. Shift IDs are `case@cut`, from external to current. Digests bind the full-precision values; different engine builds can differ in the last digits. A completed calculation is not a pass. Inspect mismatches and one-sided rejections before interpreting agreement.

### Reproduce the PREVENT and WHO comparisons

These flags work together or separately. They retrieve only hash-pinned public sources in temporary storage. The R checks used `Rscript` 4.2.2 Patched with dplyr 1.0.10 for `preventr` and glue 1.6.2 for [PooledCohort](experiments/audit/fixtures/pooled-sources.json). The latter compares two commits with the same version number. `--who` needs Poppler's `pdftotext` and `pdftoppm`, not a Stata license. None starts the prospective study.

```sh
"$py" -m experiments.audit recalculate --preventr --pooled-cohort --who --output "$tmp/comparators"
diff -u experiments/audit/fixtures/preventr.csv "$tmp/comparators/preventr.csv"
diff -u experiments/audit/fixtures/preventr-signals.csv "$tmp/comparators/preventr-signals.csv"
diff -u experiments/audit/fixtures/pooled-bmi.csv "$tmp/comparators/pooled-bmi.csv"
diff -u experiments/audit/fixtures/who.csv "$tmp/comparators/who.csv"
```

`develop` checks the paired inputs and source receipts. It reconciles the release changes with the original aggregates and local version calculations. It does not rerun these engines. The [reader's guide](docs/audit-review.md#secondary-comparisons-on-existing-inputs) defines the denominators and comparisons.

### Replay the historical repairs

First reproduce the [input-only selection](experiments/audit/fixtures/repair-selection.json) from the previous development evidence. No historical answers are needed. The second command downloads the [pinned public files](experiments/audit/fixtures/repair-sources.json) into temporary storage and executes original scoring paths. Review the sources before running them. We used the study Python environment, base R via `Rscript`, Node 26.15.1 with built-in TypeScript stripping and `rustc` 1.100.1. No browser, application server or additional language packages are needed.

```sh
"$py" -m experiments.audit.repair_banks --output "$tmp/selection"
cmp experiments/audit/fixtures/repair-selection.json "$tmp/selection/repair-selection.json"
"$py" -m experiments.audit recalculate --repairs --output "$tmp/repairs"
cmp experiments/audit/fixtures/repair-replay.json "$tmp/repairs/repair-replay.json"
```

The mixed-vector witness can emit an R replacement-length warning in the parent revision. It is not a detection. A byte difference requires inspection: platform arithmetic can change last digits. `develop` uses these stored observations, checks the selection and runs eight new synthetic QRISK3 comparisons with the same local ClinRisk C and Python implementations. Neither route opens the proposed study. See the [terms and notices](docs/third-party.md).

### Regenerate the test menus and replay the new repairs

Use the environment above. The first three commands generate inputs without fetching either target version. Compare the receipts before executing reviewed sources. The known cohort uses the same runtimes as the historical replay; the four new pairs need only the study Python and Node. These optional runs download and execute pinned third-party functions in temporary directories, not a sandbox. Review [terms and changes](experiments/audit/fixtures/probe-translation.json) and the [pinned sources](experiments/audit/fixtures/probe-sources.json) first. Noncommercial verification only.

```sh
"$py" -m experiments.audit.probe_plan --output "$tmp/before"
"$py" -m experiments.audit.probe_banks --output "$tmp/known-inputs"
"$py" -m experiments.audit.probe_history --output "$tmp/new-inputs"
fixtures=experiments/audit/fixtures
cmp "$fixtures/probe-before.json" "$tmp/before/probe-before.json"
cmp "$fixtures/probe-known-selection.json" "$tmp/known-inputs/probe-known-selection.json"
cmp "$fixtures/probe-new-selection.json" "$tmp/new-inputs/probe-new-selection.json"
"$py" -m experiments.audit.probe_banks --replay "$fixtures/probe-known-selection.json" --output "$tmp/known-pairs"
"$py" -m experiments.audit.probe_history --replay "$fixtures/probe-new-selection.json" --output "$tmp/new-pairs"
cmp "$fixtures/probe-known.json" "$tmp/known-pairs/probe-known.json"
cmp "$fixtures/probe-new.json" "$tmp/new-pairs/probe-new.json"
```

The pre-search certificate identifies the historical design. The command also writes `probe-replay.json` with the current dependency hashes. The [dated amendment](experiments/audit/protocol.json) lists the exact replacements accepted for that replay. It does not change the selected requests.

`develop` reconstructs the catalogs, selection and translated arguments and analyzes the archived observations without executing those revisions. A mismatch stops the comparison. See the [dated sequence](experiments/audit/fixtures/probe-sequence.json), [screening log](experiments/audit/fixtures/probe-screen.json) and [diagnostic examples](experiments/audit/development/probe-witnesses.csv).

### Repeat individual workbook and publication checks

To check the European chart colors without any network requests, obtain the three originals under their terms: [2021 guideline](https://avesis.hacettepe.edu.tr/publication/details/1d014141-af51-4ca3-bdba-127c8ec760f8/oai/document.pdf), [SCORE2](https://scholarlypublications.universiteitleiden.nl/download/1887/3274117/1?col=81522199330002711) and [SCORE2-OP](https://scholarlypublications.universiteitleiden.nl/download/1887/3279582/1?col=81522199330002711). Keep them outside the project. This command checks the three SHA-256 digests, reads all guideline integers and samples each background against the legend with Poppler (pdftotext and pdftoppm). It compares the ordered results with the [observations](experiments/audit/fixtures/esc-colors.json). It does not transcribe the original articles’ raster digits again.

```sh
"$py" -m experiments.audit.esc_figure --guideline /path/to/guideline.pdf --score2 /path/to/score2.pdf --op /path/to/op.pdf
```

`develop` checks that the original article labels and the age-specific rules reproduce both observed color sequences by digest. It compares the recorded colors with the two sets of equations, without reading any artwork. A digest check is not a second extraction.

`develop` checks the stored [Appendix 2 observations](experiments/audit/fixtures/diabetes-workbook.csv) against the exact input hashes. To repeat the calculation itself, use LibreOffice Calc (tested with 26.8.4.1) and the [authors' workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10361012.1/appendix_2.xlsx) under its terms. The command checks its SHA-256 before opening it, clears formula caches in temporary copies and compares recalculated B13 percentages. It does not submit forms or change the original.

```sh
"$py" -m experiments.audit.workbook /path/to/appendix_2.xlsx
```

For the separate [chart comparison](#reading-the-original-charts), use the same local workbook, `pdftotext` from Poppler and the locked study environment. The command retrieves the [four pinned PDFs](experiments/audit/fixtures/chart-sources.json) and selected archived inputs in scratch. It recalculates the original 39 cases and the seven validator-accepted inputs refused by the archived form. It does not start a new panel. Retain the [credits and terms](docs/third-party.md#published-charts-on-known-inputs).

```sh
"$py" -m experiments.audit.chart_sources --score2-diabetes /path/to/appendix_2.xlsx --output "$tmp/charts"
cmp experiments/audit/fixtures/chart-replay.json "$tmp/charts/chart-replay.json"
cmp experiments/audit/fixtures/diabetes-points.csv "$tmp/charts/diabetes-points.csv"
```

`develop` checks the source identities and the recorded points file, not the external PDFs or a new Calc run. Compare the direct run separately. A difference in a full-precision digest requires inspection of input identity, units and software versions, even when rounded answers agree.

Poppler can report a missing optional-content group list in the WHO laboratory PDF. The replay rejects incomplete pages and compares each label in order. A separate extraction by page coordinates with MuPDF also matched all 29,400 laboratory and 14,700 nonlaboratory labels.

To repeat the original SMART **source check only**, obtain [Gunn's BASS 2021 slides](https://www.bassconference.org/tutorials/BASS%202021%20Gunn.pdf) under their terms outside the checkout. With Poppler `pdftotext` installed, run:

```sh
"$py" -m experiments.audit.smart_original /path/to/Gunn.pdf
```

This checks the file hash before reading slide 34 and verifies aggregate differences and rounding bounds. No example rows are saved. The standard development run binds the receipt, not a new PDF extraction. It never calls the MESA API.

## Draft paper

Build the [article](paper/manuscript.md) and [technical supplement](paper/supplement.md) from the same bibliography and template. Use separate PDF directories because the Typst renderer writes a receipt named `render_manifest.json` in each output directory.

The [explanatory figure](paper/tables/audit-development/threshold.pdf) and [its numerical data](paper/tables/audit-development/threshold.json) use only the printed-equation rows of the three development chart tables. The command below regenerates the vector PDF and SVG, the Word PNG and their receipt. The development figure is separate from the locked study export. A moved crossing appears once in each bar, not twice in the number that moved.

```sh
uv venv --python 3.13 "$tmp/paper"
export AUDIT_PAPER_PYTHON="$tmp/paper/bin/python"
uv pip sync --require-hashes --only-binary :all: --python "$AUDIT_PAPER_PYTHON" paper/requirements.lock
"$AUDIT_PAPER_PYTHON" -m paper.threshold_figure
curl -fsSL https://ami.info.umfcluj.ro/public/public/CoverLetter/ami-template.dotx -o "$tmp/ami-template.dotx"
echo "aa026765ea9378abf137b72d9b013bc5ca42bbfc530d779b097619d54455d7e0  $tmp/ami-template.dotx" | sha256sum --check
"$AUDIT_PAPER_PYTHON" -m paper.ami_docx --draft --template "$tmp/ami-template.dotx" --output "$tmp/protocol.docx"
"$AUDIT_PAPER_PYTHON" -m paper.ami_docx --draft --input paper/supplement.md --template "$tmp/ami-template.dotx" --output "$tmp/supplement.docx"
"$AUDIT_PAPER_PYTHON" paper/render.py --format typst --output "$tmp/typst/protocol.pdf"
"$AUDIT_PAPER_PYTHON" paper/render.py --input paper/supplement.md --format typst --output "$tmp/supplement/supplement.pdf"
libreoffice -env:UserInstallation="file://$tmp/lo" --headless --convert-to pdf --outdir "$tmp" "$tmp/protocol.docx" "$tmp/supplement.docx"
```

The template digest identifies the [AMI file](https://ami.info.umfcluj.ro/public/public/CoverLetter/ami-template.dotx) used for this review. If the journal changes it, inspect the new instructions and layout before updating the pin. The marked draft intentionally lacks a results abstract and final declarations. It is not a submission file.

## Locked work is not authorized by these instructions

The author authorized publication of the protocol and its restricted development evidence only. The `references` command requires the published freeze. Obtain separate authorization before drawing new inputs. A reviewed, published reference lock is also required for `run`. Only a verified study bundle can supply `tables`; replay never converts smoke into evidence. No confirmatory bundle, clinical sign-off or final manuscript is available. See the [review and release gates](docs/audit-review.md).

After authorization, `references` and `run` use only reviewed executable routes. For selected FHS variants supply `--framingham LIPIDS_XLS BMI_XLS` with external originals in that order. For the noncommercial Appendix 2 audit, supply `--score2-diabetes XLSX` to `references` only. It is not a training or post-fit source. The pinned R source requires `Rscript`. A missing required engine stops collection before drawing. Known cases remain in `comparisons.csv`; new pairs are stored separately under `observations/` and checked against the corresponding numeric panels. Held-out checks retain rejections separately from numerical differences. Offline replay uses the recorded answers, not R, Calc or a new C execution. It verifies pairing and calculations, not the independent truth of a recorded answer.

The [license](LICENSE) covers marked source files, not study data, models or the paper. See [rights](docs/rights.tsv) and [third-party notices](docs/third-party.md).
