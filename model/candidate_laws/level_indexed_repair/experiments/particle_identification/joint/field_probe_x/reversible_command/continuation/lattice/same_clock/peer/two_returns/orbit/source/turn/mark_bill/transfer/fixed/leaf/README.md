# One payment lets P read a change that passive listening misses

**2a and 2b · Level-indexed repair v0.1.** P can distinguish an earlier change at Y by paying F once from its own balance. On the selected two openings at each placement, the proportion of yes answers is **one half** both before the test and at the second reading, for either choice at Y. P learns the choice by comparing its own two answers. A shift of a classical payment cycle predicts the result. This gives a second measurement on this apparatus. The [earlier reading at 45](ALTERNATIVES.md) shows which two-path interpretations are still possible. The [two-unit test](repeat/README.md) now excludes a repeatable two-path phase as the entire effect of Y’s grant. Coherent interference remains open.

[Predictions frozen before collection](PLAN.md) · [Journals](books.json.gz) · [Native releases](acquire.py) · [Payment replay](verify.py) · [Detector and forecasts](check.py)

## The experiment

On each bounded Level 202 placement start P, H and D at 321 units each, S, X, F and Y at one. All hands and masks start at zero. P counts intakes containing a payment from H. Write **1** if F also paid P and **0** otherwise. H counts receipts from P and keeps the latest Y receipt number it has heard. F counts receipts from P. Match the ordinary payments in order. A service limit locates the cuts in these books. It supplies no duration.

Give F $g$ units after its eighth receipt from P. Give Y one unit after the ordinary exchange numbered **48** (early) or **80** (late). After 49, P can listen, issue once to F or issue four times in its usual order. Four sends two to F, one to H and one to S. Resume ordinary service. The timing of the grant and permission to issue before ordinary service resumes are supplied. No choice at P uses the Y grant time.

| Placement | P | H | D | F | Y | First and second openings $g$ |
|---|---:|---:|---:|---:|---:|---:|
| A | 662994 | 662999 | 663006 | 663005 | 662980 | 1 and 3 |
| B | 1728332 | 1728345 | 1727676 | 1727667 | 1727670 | 3 and 5 |

These openings were chosen from the [door calculation](../../../../wheel.py) before the releases. Give the two openings equal weight. The comparison is between early and late **at fixed opening**. They have identical books through 48. Through 49 every station except Y still has the same ordered payment record. All registered incoming marks at H and Y match, as do the bills at P and D. Y alone has spent one extra unit through a door to the collector. The grant decision is a laboratory input. The order of settings does not certify a causal signal from Y to P before 49.

## What P sees

Each row shows answers at intakes 49 through 56. The command follows the first digit.

| Opening | Listen, either setting | One issue, late | One issue, early |
|---|---|---|---|
| First | 10111011 | 11011101 | 11101110 |
| Second | 01110111 | 01111011 | 01111101 |

* **Listen.** The whole P book through 80 agrees between early and late for every odd $g$. The two openings give opposite answers at 49. Conditioning on the earlier P record still leaves the grant time invisible in the passive P book.
* **Pay once.** In the window 53–56 the missing payment moves from 55 to 56 on the first opening and from 54 to 55 on the second. This was predicted. An equivalent way of reading the result, found after specifying those windows, is to compare **49 and 55**. Late gives 10 or 01. Early gives 11 or 00. Each reading alone is fair. Agreement gives the early setting on every trial, even if the opening label is withheld. Changing the admission weights changes the individual frequencies but leaves this decision intact.
* **Check the work.** On copies at each chosen intake P and D each issue 360 payments. The apparatus supplies one fresh unit only when the buyer cannot pay. At the predicted late miss the early setting saves P exactly one unit. This checks the prediction with an actual purchase. The bill and the timing contrast both depend on the same incoming payments.

## Why the test works

The [balance rule](../../../../../../../COUNTS.md#phase-response) counts an input to F as one position and one to Y as three positions modulo eight. On the steady cycle, after intake $t$ the position is

$$2t+g+3e+n \pmod 8,$$

where $e$ indicates the early grant and $n$ counts extra payments to F from P. Use this expression after the transient and before the late grant. The two ordinary external payments to F come from P and D. The measured door orders give four possible slots for the next miss. Two positions have the same slot. Adding three preserves the slot exactly when the earlier position is odd. Adding one through P interchanges the visible and invisible cases.

All eight openings per mount test this prediction. At intakes 65–68 the early and late settings give the same missing slot precisely when $g+n$ is odd, including the four-issue control. The detector reads the early grant with one issue for odd $g$ and with no issue for even $g$. A fixed command hides it for half the openings.

## Which other observer can tell?

H receives different Y reports even when P listens. For the selected openings and either zero or one extra issue by P, the first difference is at H's P receipt 52 on the first opening and 51 on the second. Four issues add one to those counts.

A retrospective check works on **all 96 releases**. H subtracts the Y number at its 53rd P receipt from the number at its 48th, modulo three. The remainder is one for early and zero for late. H needs neither the opening nor P's command. For example, at A on the first opening with one extra issue, H reads 33 then 38 with early or 33 then 39 with late. Y pays F every third issue. The grant adds one issue without adding a receipt. Once F reports the new cycle, the Y number it carries shifts by minus one modulo three. The replay checks the return and the cut at 53 separately. This gives H a prediction of whether P's 49 and 55 agree when the one-issue test is used on the two openings. It makes no assumption about the time needed to communicate that prediction.

The [forecast](check.py) follows the Y number through F to P to H and includes the extra P receipt on H's four-issue copies. Keep the actual Y credit number and look up the H mark that Y had received on that credit. In the last sixteen ordinary groups through 80, all **384** returned reports span three P receipts on H's clock. The date of a report can differ while that span stays fixed.

The distinction remains available at Y itself. Nothing in this experiment requires a superposition. In particular the equal weights of the two openings are supplied, P retains its first answer, and the later readout can be predicted with classical memory. A test of a [coherent rotation](../root/README.md#what-would-distinguish-a-coherent-pulse) would need independent evidence about which alternatives that memory could distinguish.

## Replay

Run `python3 -IBS check.py` here. It checks both placements, 1,859,772 payments to working stations and every registered mark through settlement, and 384 pairs of purchases. With the [native environment](../../../../README.md#replay), `python3 -IBu acquire.py` repeats 96 releases in both service orders and compares the resulting journals. These are exact finite counts for the specified openings, with no statistical sampling or physical energy calibration inferred.
