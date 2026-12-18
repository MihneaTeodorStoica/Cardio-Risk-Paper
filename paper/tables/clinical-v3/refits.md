**Follow-on paired development refits.** The targeted and control arms used identical validation rows. Values are exploratory development metrics, not fresh test evidence. P99 and MAE are in percentage points; bands are base PREVENT-ASCVD disagreement counts.

| Seed | Arm | QRISK3 P99 | Real macro-MAE | Worst task P99 | Band count | Pair passed |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | control | 5.622 | 0.103 | 5.877 | 7 | No |
| 0 | targeted | 6.428 | 0.104 | 6.637 | 6 | No |
| 1 | control | 6.989 | 0.165 | 6.989 | 9 | No |
| 1 | targeted | 6.611 | 0.098 | 6.855 | 5 | No |
| 2 | control | 5.684 | 0.081 | 6.344 | 3 | No |
| 2 | targeted | 5.794 | 0.172 | 7.545 | 9 | No |
| 3 | control | 4.454 | 0.060 | 5.956 | 3 | No |
| 3 | targeted | 5.058 | 0.082 | 5.999 | 7 | No |
| 4 | control | 6.507 | 0.079 | 6.655 | 3 | No |
| 4 | targeted | 5.162 | 0.135 | 5.704 | 6 | No |
| — | Historical | 4.014 | 0.066 | 5.503 | 3 | — |

| Task | Replacement stratum | Requested | Realized | Original restored |
| --- | --- | --- | --- | --- |
| PREVENT-ASCVD | Original high error | 1,732 | 1,732 | 0 |
| PREVENT-ASCVD | New targeted stream | 1,732 | 1,732 | 0 |
| QRISK3 | Original high error | 2,000 | 2,000 | 0 |
| QRISK3 | New targeted stream | 2,000 | 2,000 | 0 |

The prespecified gate did not qualify the targeted model; the historical checkpoint was retained.
