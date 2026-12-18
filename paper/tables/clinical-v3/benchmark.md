**Follow-on synthetic timing.** Named batches used base PREVENT-ASCVD; each mixed round used all 32 named tasks in the same lexical order. Cells show P50 / P95 wall milliseconds on one CPU thread (three cold starts or 30 warm calls). Full learned routes still ran exact eligibility and scoring before inference. Cached runs used already validated inputs and exclude routing and feature preparation; they are not end-to-end comparisons.

| Workload | Batch | Boundary | Exact | Shared | Independent |
| --- | --- | --- | --- | --- | --- |
| Named | 1 | Cold full | 219.8/220.3 | 990.6/996.7 | 752.6/756.5 |
| Named | 1 | Warm full | 9.32 / 9.49 | 26.28 / 27.33 | 27.09 / 27.45 |
| Named | 1 | Warm cached | 0.05 / 0.06 | 0.12 / 0.15 | 1.50 / 1.57 |
| Named | 32 | Cold full | 230.1/234.2 | 1006.1/1008.4 | 786.8/807.7 |
| Named | 32 | Warm full | 9.82 / 9.97 | 27.39 / 27.96 | 27.87 / 28.45 |
| Named | 32 | Warm cached | 0.05 / 0.05 | 0.37 / 0.40 | 1.53 / 1.63 |
| Named | 1,024 | Cold full | 233.8/236.4 | 1023.0/1048.8 | 785.5/793.0 |
| Named | 1,024 | Warm full | 20.02 / 20.74 | 49.90 / 50.62 | 44.95 / 45.54 |
| Named | 1,024 | Warm cached | 0.08 / 0.08 | 7.12 / 7.20 | 2.86 / 2.98 |
| Mixed | 32 | Cold full | 322.7/327.3 | 1142.1/1142.8 | 1120.0/1122.0 |
| Mixed | 32 | Warm full | 103.56 / 104.89 | 122.99 / 124.35 | 387.80 / 391.90 |
| Mixed | 32 | Warm cached | 1.57 / 1.60 | 0.37 / 0.40 | 46.60 / 47.95 |
| Mixed | 1,024 | Cold full | 333.8/340.6 | 1134.9/1136.8 | 1146.5/1147.2 |
| Mixed | 1,024 | Warm full | 117.63 / 120.06 | 148.86 / 151.21 | 406.90 / 411.03 |
| Mixed | 1,024 | Warm cached | 1.51 / 1.56 | 7.22 / 7.34 | 51.75 / 52.83 |

Maximum observed process peak RSS across completed cells:

| Route | Peak RSS, MiB |
| --- | --- |
| Exact | 107.4 |
| Shared | 338.7 |
| Independent | 350.9 |

Logical installed bytes in otherwise identical local environments. Exact requires no separate checkpoint.

| Route | Site-packages | Checkpoint | Total bytes |
| --- | --- | --- | --- |
| Exact | 97,631,099 | 0 | 97,631,099 |
| Shared | 1,018,931,047 | 1,669,161 | 1,020,600,208 |
| Independent | 615,819,986 | 43,026,970 | 658,846,956 |

No practical advantage was established under the matched full-route timing or installed-byte and fidelity gate. Use exact calculation for the measured workloads; fast cached kernels and checkpoint compression are not evidence of this advantage.
