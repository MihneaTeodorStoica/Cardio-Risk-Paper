# Legacy supplement — not audit results

These panels measured errors against the original calculator implementation, not the current port. Signed errors cannot be recovered from the ledger. All error columns are absolute, in percentage points (pp). The original neural versus CatBoost comparison does not isolate weight sharing. Counts are synthetic profiles.

Under the historical 32-task interface, exact scoring was faster (120.06 vs 151.21 ms) and smaller (93.11 vs 973.32 MiB installed). These measurements do not transfer to the redesigned interface.

| Panel | Task | n | Shortfall | MAE | P95 | P99 | Max | ≥1 pp | ≥5 pp | ≥10 pp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| clinical-v2 | Framingham-CVD-BMI | 10000 | 0 | 0.214 | 0.526 | 0.656 | 1.082 | 2 | 0 | 0 |
| clinical-v2 | Framingham-CVD-labs | 9457 | 543 | 0.139 | 0.438 | 0.648 | 2.164 | 12 | 0 | 0 |
| clinical-v2 | Globorisk-lab | 10000 | 0 | 1.010 | 3.292 | 5.337 | 14.098 | 3491 | 122 | 8 |
| clinical-v2 | Globorisk-office | 10000 | 0 | 0.835 | 2.684 | 4.504 | 14.653 | 2826 | 68 | 6 |
| clinical-v2 | MESA-CHD | 9397 | 603 | 0.204 | 0.605 | 0.844 | 1.707 | 23 | 0 | 0 |
| clinical-v2 | MESA-CHD-CAC | 9403 | 597 | 0.135 | 0.432 | 0.611 | 1.246 | 7 | 0 | 0 |
| clinical-v2 | PCE-2013 | 10000 | 0 | 0.172 | 0.585 | 1.177 | 7.487 | 156 | 2 | 0 |
| clinical-v2 | PREVENT-ASCVD | 10000 | 0 | 0.098 | 0.336 | 0.654 | 1.353 | 18 | 0 | 0 |
| clinical-v2 | PREVENT-ASCVD-HbA1c | 10000 | 0 | 0.128 | 0.431 | 0.722 | 1.930 | 26 | 0 | 0 |
| clinical-v2 | PREVENT-ASCVD-SDI | 10000 | 0 | 0.116 | 0.367 | 0.679 | 1.790 | 24 | 0 | 0 |
| clinical-v2 | PREVENT-ASCVD-UACR | 10000 | 0 | 0.106 | 0.346 | 0.641 | 1.810 | 17 | 0 | 0 |
| clinical-v2 | PREVENT-ASCVD-full | 10000 | 0 | 0.166 | 0.529 | 0.923 | 2.063 | 71 | 0 | 0 |
| clinical-v2 | PREVENT-CVD | 10000 | 0 | 0.152 | 0.543 | 0.917 | 2.026 | 71 | 0 | 0 |
| clinical-v2 | PREVENT-CVD-HbA1c | 10000 | 0 | 0.181 | 0.578 | 0.916 | 2.154 | 68 | 0 | 0 |
| clinical-v2 | PREVENT-CVD-SDI | 10000 | 0 | 0.171 | 0.546 | 0.942 | 2.461 | 80 | 0 | 0 |
| clinical-v2 | PREVENT-CVD-UACR | 10000 | 0 | 0.159 | 0.521 | 0.883 | 1.840 | 56 | 0 | 0 |
| clinical-v2 | PREVENT-CVD-full | 10000 | 0 | 0.220 | 0.697 | 1.131 | 2.722 | 157 | 0 | 0 |
| clinical-v2 | PREVENT-HF | 10000 | 0 | 0.116 | 0.393 | 0.723 | 1.888 | 30 | 0 | 0 |
| clinical-v2 | PREVENT-HF-HbA1c | 10000 | 0 | 0.183 | 0.579 | 0.961 | 2.241 | 90 | 0 | 0 |
| clinical-v2 | PREVENT-HF-SDI | 10000 | 0 | 0.134 | 0.458 | 0.800 | 1.831 | 45 | 0 | 0 |
| clinical-v2 | PREVENT-HF-UACR | 10000 | 0 | 0.128 | 0.412 | 0.724 | 1.902 | 19 | 0 | 0 |
| clinical-v2 | PREVENT-HF-full | 10000 | 0 | 0.193 | 0.641 | 1.099 | 2.639 | 150 | 0 | 0 |
| clinical-v2 | QRISK3 | 9450 | 550 | 0.847 | 2.427 | 4.664 | 37.393 | 2827 | 76 | 13 |
| clinical-v2 | Reynolds-Men | 9466 | 534 | 0.091 | 0.251 | 0.403 | 0.960 | 0 | 0 | 0 |
| clinical-v2 | Reynolds-Women | 9430 | 570 | 0.184 | 0.635 | 0.999 | 2.245 | 94 | 0 | 0 |
| clinical-v2 | SCORE2 | 6188 | 3812 | 0.083 | 0.259 | 0.477 | 1.693 | 7 | 0 | 0 |
| clinical-v2 | SCORE2-Diabetes | 8861 | 1139 | 0.241 | 0.644 | 1.018 | 3.183 | 101 | 0 | 0 |
| clinical-v2 | SCORE2-OP | 6100 | 3900 | 0.214 | 0.602 | 1.009 | 3.051 | 62 | 0 | 0 |
| clinical-v2 | SMART | 9415 | 585 | 0.414 | 1.311 | 2.151 | 3.764 | 847 | 0 | 0 |
| clinical-v2 | SMART2 | 9469 | 531 | 0.620 | 1.886 | 3.048 | 23.899 | 1681 | 23 | 6 |
| clinical-v2 | WHO-2019-lab | 10000 | 0 | 0.173 | 0.482 | 0.795 | 4.774 | 38 | 0 | 0 |
| clinical-v2 | WHO-2019-nonlab | 10000 | 0 | 0.190 | 0.509 | 0.681 | 2.448 | 23 | 0 | 0 |
| clinical-v3 | Framingham-CVD-BMI | 10000 | 0 | 0.220 | 0.541 | 0.668 | 1.463 | 2 | 0 | 0 |
| clinical-v3 | Framingham-CVD-labs | 9434 | 566 | 0.141 | 0.442 | 0.662 | 3.014 | 17 | 0 | 0 |
| clinical-v3 | Globorisk-lab | 10000 | 0 | 1.035 | 3.280 | 5.737 | 22.602 | 3538 | 156 | 11 |
| clinical-v3 | Globorisk-office | 10000 | 0 | 0.828 | 2.680 | 4.437 | 12.563 | 2842 | 65 | 2 |
| clinical-v3 | MESA-CHD | 9459 | 541 | 0.205 | 0.617 | 0.855 | 1.288 | 19 | 0 | 0 |
| clinical-v3 | MESA-CHD-CAC | 9465 | 535 | 0.140 | 0.441 | 0.628 | 1.221 | 2 | 0 | 0 |
| clinical-v3 | PCE-2013 | 10000 | 0 | 0.175 | 0.622 | 1.245 | 3.005 | 178 | 0 | 0 |
| clinical-v3 | PREVENT-ASCVD | 10000 | 0 | 0.097 | 0.333 | 0.661 | 1.746 | 19 | 0 | 0 |
| clinical-v3 | PREVENT-ASCVD-HbA1c | 10000 | 0 | 0.126 | 0.406 | 0.701 | 1.632 | 17 | 0 | 0 |
| clinical-v3 | PREVENT-ASCVD-SDI | 10000 | 0 | 0.119 | 0.387 | 0.721 | 1.822 | 32 | 0 | 0 |
| clinical-v3 | PREVENT-ASCVD-UACR | 10000 | 0 | 0.107 | 0.349 | 0.637 | 1.896 | 21 | 0 | 0 |
| clinical-v3 | PREVENT-ASCVD-full | 10000 | 0 | 0.167 | 0.541 | 0.962 | 3.244 | 87 | 0 | 0 |
| clinical-v3 | PREVENT-CVD | 10000 | 0 | 0.152 | 0.531 | 0.919 | 2.213 | 68 | 0 | 0 |
| clinical-v3 | PREVENT-CVD-HbA1c | 10000 | 0 | 0.183 | 0.566 | 0.941 | 2.376 | 82 | 0 | 0 |
| clinical-v3 | PREVENT-CVD-SDI | 10000 | 0 | 0.174 | 0.568 | 0.990 | 2.532 | 96 | 0 | 0 |
| clinical-v3 | PREVENT-CVD-UACR | 10000 | 0 | 0.157 | 0.521 | 0.880 | 2.297 | 58 | 0 | 0 |
| clinical-v3 | PREVENT-CVD-full | 10000 | 0 | 0.223 | 0.700 | 1.181 | 2.634 | 164 | 0 | 0 |
| clinical-v3 | PREVENT-HF | 10000 | 0 | 0.115 | 0.395 | 0.703 | 1.610 | 25 | 0 | 0 |
| clinical-v3 | PREVENT-HF-HbA1c | 10000 | 0 | 0.183 | 0.570 | 0.939 | 2.662 | 85 | 0 | 0 |
| clinical-v3 | PREVENT-HF-SDI | 10000 | 0 | 0.131 | 0.430 | 0.789 | 1.653 | 41 | 0 | 0 |
| clinical-v3 | PREVENT-HF-UACR | 10000 | 0 | 0.132 | 0.434 | 0.774 | 2.123 | 44 | 0 | 0 |
| clinical-v3 | PREVENT-HF-full | 10000 | 0 | 0.193 | 0.649 | 1.103 | 2.476 | 147 | 0 | 0 |
| clinical-v3 | QRISK3 | 9464 | 536 | 0.859 | 2.438 | 4.406 | 35.077 | 2954 | 57 | 12 |
| clinical-v3 | Reynolds-Men | 9477 | 523 | 0.089 | 0.249 | 0.405 | 1.009 | 2 | 0 | 0 |
| clinical-v3 | Reynolds-Women | 9433 | 567 | 0.183 | 0.622 | 1.096 | 3.002 | 130 | 0 | 0 |
| clinical-v3 | SCORE2 | 6165 | 3835 | 0.086 | 0.270 | 0.471 | 1.495 | 3 | 0 | 0 |
| clinical-v3 | SCORE2-Diabetes | 8853 | 1147 | 0.243 | 0.652 | 1.018 | 2.361 | 92 | 0 | 0 |
| clinical-v3 | SCORE2-OP | 6129 | 3871 | 0.216 | 0.603 | 1.042 | 3.029 | 67 | 0 | 0 |
| clinical-v3 | SMART | 9472 | 528 | 0.414 | 1.289 | 2.147 | 6.387 | 839 | 3 | 0 |
| clinical-v3 | SMART2 | 9418 | 582 | 0.623 | 1.902 | 2.866 | 30.994 | 1704 | 16 | 6 |
| clinical-v3 | WHO-2019-lab | 10000 | 0 | 0.172 | 0.477 | 0.757 | 3.603 | 29 | 0 | 0 |
| clinical-v3 | WHO-2019-nonlab | 10000 | 0 | 0.188 | 0.504 | 0.701 | 1.905 | 19 | 0 | 0 |

## Later three-task benchmark — separate software and samples

PREVENT-ASCVD, shared seed 0. Broad means any band change. Enriched rows refer only to their assigned cutoff; these are neither broad estimates nor patient rates. Do not combine experiments.

| Panel | Up | Down | Changed / n |
|---|---:|---:|---:|
| Broad | 356 | 212 | 568/10000 |
| Near 3% | 234 | 109 | 343/1000 |
| Near 5% | 214 | 168 | 382/1000 |
| Near 10% | 174 | 247 | 421/1000 |

On the later mixed batch of 1,024 requests, independent was fastest (2.98 ms), then shared (3.08 ms), then exact (3.96 ms). The three-task study used unequal updates and input widths.

[ClinRisk notice for QRISK3](../../../docs/third-party.md#qrisk3-clinrisk-disclaimer)
