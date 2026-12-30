# Two observers date one released job and its reference

On bounded Level 202, observer 195 received a released job and a separately paid reference. Observer 240 could put each arrival **between two of its own clock marks**. It had already sent the earlier mark to 195 before the arrival. After the arrival, 195 sent a paid notice that reached 240 before its next mark. Both observers have the tickets for these statements.

| Original grants at 1091 | At 195, science / reference | At 240, science / reference |
| --- | --- | --- |
| 354 | 19 / 16 | 14 / 12 |
| 355 | 14 / 16 | 10 / 12 |

The numbers identify the last completed mark before each arrival, starting with bin zero at the first science return. On both preparations the reference arrived in the same bin of **each** running clock. The science return shifted by five marks at 195 and four at 240. The original job, initial buyer price and first science return were matched in the [unassisted release](../../README.md). The comparison covers this guide and the two stated preparations.

## What one clock predicts about the other

Before the release, 195 made 25 marked purchases and 240 made 19. Each purchase paid all three numbered doors. The clocks received one another’s marked payments. If each clock ticks uniformly in an affine time description of this run, unknown clock phase and the actual order of these receipts put the ratio **period at 240 / period at 195** strictly between **21/16 and 23/17**. The phase and rate used to predict a flight are constrained by that opening prefix alone. Using the later marks as a separate check narrows the range to (49/37, 51/38). The apparatus value 4/3 survives both checks.

Given the science bin at 195, the opening calibration allows bins 13–15 at 240 on the 354 preparation and 10–11 on the 355 preparation. Its allowed reference bins are 11–12 on both. The returned notices select 14, 10 and 12 respectively. The [forecast](PLAN.md) also used the supplied service opportunities and correctly selected the individual bins in advance. Calibration from reciprocal records alone has the wider stated resolution.

The observers can compare **science flight duration divided by reference flight duration** even if the tick unit changes between preparations. Both intervals start at the same first science return. Allow the start and stops to occupy any positions inside their measured bins. If each observer's marks are uniformly spaced within its run, the following strict bounds follow separately on its clock.

| Preparation | Ratio on 195’s clock | Ratio on 240’s clock |
| --- | --- | --- |
| 354 | (19/17, 19/15) | (14/13, 14/11) |
| 355 | (13/16, 15/16) | (3/4, 11/12) |

**How accurately did the reference duration transfer?** Including all handling up to the received arrival, its elapsed interval is (15,17) periods at 195 on each ordinary trial. Consequently the *difference* between the two reference durations lies in (−2,2) of those periods if their unit transfers across the two preparations. Separately, 240 brackets each reference interval in (11,13) of its periods and the corresponding difference in (−2,2). The 354 science interval is longer than the 355 science interval by (3,7) periods on 195, or (2,6) on 240, under the same respective unit assumption. Holding the reference alone adds (4,8) periods at 195 or (2,6) at 240 compared with ordinary service on each preparation. These bounds include unknown positions within each bin. At 240 they also allow the whole time between its outgoing mark and the returned notice. A source-independent duration in seconds remains undetermined. The within-run ratios in the table require no unit transfer between preparations.

The original local reading of **order** requires only the signed records. These dimensionless duration bounds additionally require uniformity of the relevant clock within that arm. For example, at 195 on 354 the three dates in tick units lie in (0,1), (19,20) and (16,17). Taking the first date in common when dividing the two durations gives the stated interval. No inter-observer synchronisation or conversion to seconds enters this calculation.

## What can change that reading?

At their own stations, 195 and 240 bought complete three-door turns at reported costs of three grants. The first receipt and each terminal arrival made 195 buy two full turns as an identifiable return notice. Collectors at the driven outlets withdrew the purchased deposits. Every full turn restores the prior door position and local spendable balance. The independent reader removes only those funded turns and their matching incoming tickets. Every remaining observer book matches the earlier science and reference experiment in the corresponding order. Reversing native service enumeration reproduced every book in all six trials.

The laboratory supplied one clock purchase per three propagation opportunities at 195 and one per four at 240. Eighteen opportunities with the reference held at 197 moved its bins from (16,12) to (22,16) while the science bins stayed fixed. Holding science at 195 instead preserved both reference bins and moved the science to (25,19) and (20,15) on the two preparations. These controls preserved the priced source and both clock programmes. A comparison of the observable histories therefore also needs the handling conditions. Converting these clocks to material proper time, identifying the one surplus with inertial mass, and obtaining a gravitational delay or freely selected clock rate remain open for OW-26/27.

Run `python3 -IBS read.py` to check all bilateral tickets, clock and report funding, the preserved science books, calibration and bounds. In the native reference environment, `python -IB acquire.py` reproduces the six trials and their reversed enumerations. [Clocked books](books.json.gz) · [Earlier common trigger and controls](../README.md)
