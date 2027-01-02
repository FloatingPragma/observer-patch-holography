# How much must 23 remember to predict 19?

**2a · Level-indexed repair v0.1, bounded Level 202, seed 1486.** The [two readings](TWO_READINGS.md) depend on the purchases even at fixed signed currents. On all 32 settings with thresholds **(113,117)** the currents are $(A,B)=(1,0)$, yet both readings are zero. Observer 40 reports $39+2s$. The two projector formulas would give fractions 1 and ½. This confirms an independent reviewer’s counterexample with the native simulator.

## A local comparison

Use the same first probe and shift $s$. Observer 19 subtracts $40+2s$ from the report on receipt $42+2s$ to obtain $Z$. What could 23 say using its own signed contacts alone?

* Keep one bit $G$. Just after receipt $60+6s$, is the next entry another receipt? This agrees with **gap one** measured separately at 10.
* Read the four entries immediately after receipt $117+6s$. Predict one if $G$ is true and the four codes differ from `0134`. Otherwise predict zero. Code 0 pays 40, code 1 pays 10 and code 2 pays 38. Codes 3, 4 and 5 are arrivals in the three slots under the chosen priority.

This retrospective rule works on all 704 first probes in [the original fit](FIT.md), all 288 in the two-reading panel and the 32 new (113,117) controls. The original test for a payment to 40 followed by three arrivals misses 64 of the 288. At (115,118) both gaps give the same four entries at fixed priority while $Z$ changes. No reading of those four entries alone can always work.

## Why even five entries after the cut can be too few

Hold the gap at one and change just the purchase at 23. The table gives ordinary priority. Reverse priority replaces `45` by `34` in both rows.

| Thresholds at 8 and 23 | First five entries after the cut | Sixth | $Z$ |
|---|---|---|---:|
| (115,118) | `04512` | pays 40 | 1 |
| (115,120) | `04512` | receives | 0 |

**The entire signed book at 23 through the fifth entry agrees**, including $G$. Its purchase instructions would distinguish the trials and are excluded from this comparison. On gap one the sixth entry lies in the causal past of the tested receipt at 19, first reaching 19 there. On gap three it reaches 19 one receipt later and $G$ already predicts zero. The checker compares all 32 matched settings across both priorities, routes, gaps and four shifts. The newer threshold was run natively on both service traversals.

A six-entry rule suffices on the tested menu. Require $G$ and any of the following within those six entries.

* The original payment to 40 and three arrivals come first.
* 23 pays 40 twice.
* Entries two and three are codes `35`, arrivals from 10 and 40 in priority order.

This also fits all 396 forecasts on a direct, zero-shift chart grid with thresholds 110–120 at 8 and 114–122 at 23, both priorities and gaps. The grid was used to find the rule. These are fitted chart outputs. The native comparisons test the named controls. Neither the signed currents alone nor this limited decoder establishes a general probability law.

Run [`python3 -IBS thresholds.py`](thresholds.py) for the archived panels and chart. With simulator dependencies add the native comparison using `python3 -IB thresholds.py --native`. It rebuilds both new controls, checks the digest of the 64 complete settings and compares the signed books, grant logs and sponsor reports to the chart.
