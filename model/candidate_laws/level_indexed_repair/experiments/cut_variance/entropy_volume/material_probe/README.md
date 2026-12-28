# A fresh probe can read the same source event as an earlier marked ticket

On one bounded Level 202 opening, observer 45 can answer the same yes-or-no question in two ways. It can read a mark delivered by observer 26, or it can count its own later receipts during a funded probe. All eight source placements gave identical original unmarked journals across the entire boundary. The later count identified the marked event in all eight cases. The same apparatus lost that ability on a second opening. [Native measurements and local dates](readings.json) · [Selection and forecast before the probe runs](PLAN.md)

## What 45 and 66 measured

**2a · Instrument readings and 2b · Agreement.** Each trial starts with four grants on the bounded seed-1500 graph. One stays at 9. Three switches independently move the others between 0 and 3, 4 and 13, and 6 and 1. There are eight placements. The instrument exposes every one. The inner and outer sides of cut 8 have 75 distinct homes altogether. Pooling all their original compact paid journals gives one unmarked history across the eight placements. State reconstruction for forecasting finds different final routing hands only at 0, 4 and 6. The measurements below use the actual paid journals. [Original archived sources](../../README.md) · [Source reporter](../../shared/README.md)

The passive reporter marks ticket (26,0,630) only on placement 11 of this menu. Observer 26 issues it at local credit 1886. Observer 45 receives it at its own credit 1909. After source clearance, fund **eleven fresh units at 26 and ten at 144**. Neither 45 nor 66 receives a direct grant. Each counts receipts from the start of this probe through its laboratory clearance gate.

| Original placement | Mark on ticket at 45 | Fresh receipts at 45 | Fresh receipts at 66 |
|---|---|---:|---:|
| 2, 3, 6 or 10 | Absent | 26 | 22 |
| 7 or 14 | Absent | 27 | 22 |
| **11** | **Present** | **29** | **24** |
| 15 | Absent | 30 | 25 |

On placement 11, 45's local credit advances from **1911 to 1940** and 66's from **1945 to 1969**. A receipt is resolved to one credit on its owner's clock. The active yields that distinguish placement 11 from their nearest alternatives differ by one credit. Every paid door count also agrees with a separate legal serial forecast. The actual endpoint dates and local order come from new runs with batch funding. [Two-site raw probes](paired-1500.json.gz)

The tag and the subsequent probe were also operated **on the same history**. In each of eight matched controls, disabling the passive reporter erases its mark. The full sequence of post-probe door actions at every home, and both clock readings above, survive. Each tag mode also agrees with the unlabelled native probe at every home. The source placement predicts both answers on this instrument. Copying a mark into a clock reading would fail this control. [Sixteen marked and disabled continuations](tagged-paired.json.gz)

## What varies in the source?

Give even parity of the three variable switches total exposure (1+t)/2 and odd parity (1−t)/2, uniform within each parity class, with −1 ≤ t ≤ 1. Every pair of switches retains the same joint distribution. Placement 11 has even parity, so the chance that 45 reads 29, the chance that 66 reads 24 and the chance of the earlier mark are each (1+t)/8 on the registered seed-1500 preparation. Each chance changes by **1/4** between the two endpoint exposures. These exact weights are specified by the experimenter. The responses conditional on each placement come from the native histories.

| Control | Result |
|---|---|
| Release one unit from each of the 75 perimeter homes in turn | For each fixed launch the entire joint distribution of the 75 homes' projected ordered words is identical under the two parity mixtures. All 5,625 individual comparisons are also blind. With just one moving unit its route gives the full projected order. |
| Five units at 26, seed 1500 | 45 counts 8 fresh receipts on placement 2 and 11 otherwise. Both endpoints confirm four versus five payments on door 26 → 45. At four units 45 always counts 8. At eight units it always counts 16. |
| Same eleven-plus-ten funding on seed 1501 | 45 reads 27 or 30, selected by the 4 → 13 switch alone. It never reads 29. The five-at-26 control also has zero parity response. [Held two-site probes](paired-1501.json.gz) · [Held single-site funding](probes-1501.json.gz) |

The dose and detector were selected using forecasts from the original seed-1500 records before acquiring their native continuations. The eight placements form an exhaustive finite menu. This result establishes a payload-blind mechanical comparison of that higher-order source variation on one opening. Turning the count into a proper area or a fixed-volume response, or predicting the ordinary gravitational coupling, still requires a measured calibration on the same source. Physical distance between the observer homes is not used here.

## Replay

From this directory run the first command for the complete standard-library replay. It verifies both endpoints and the local hand rule for all working payments in the 88 unlabelled probe clearings, checks the serial forecasts, and compares the sixteen reporter continuations. The remaining commands reacquire the native histories with NumPy and the reference engine.

~~~sh
python3 -I -S -B read_probe.py
python3 -I -B acquire_probe.py
python3 -I -B acquire_probe.py --paired
python3 -I -B tagged_probe.py
~~~
