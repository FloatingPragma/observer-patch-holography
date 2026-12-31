# A second route times the X release

[Three receivers agree on an interval](RATE.md) even when registration depends on the other payments in the same intake. A paid change at K prevents a return from hiding the longest guide. [Two separately funded sources](DUAL.md) give the same return on disjoint pairs of books under that delay rule. With 42 separate purchases per priority, two receivers agree on a longer interval even when both previous doors can affect handling. That comparison followed inspection and uses the surrounding books. On 128 of the 768 settings, [U waits one such interval longer](DUAL.md#using-s-to-compare-an-optical-reply) from the first reply to a fixed local mark than on the empty control. On 480 the wait equals the control's and on 160 the records leave it open.

**One receipt at 33360900 tells which arm reached 33360903 first, or whether both arrived in one intake.** On 64 choices of route the guide arrived in an earlier intake 22 times, the comparison arm 22 times and both together 20 times. On copies of the straight guide the signed detector at Y read **−3** on all three sides of this comparison. After the arms met, a third observer measured one grant of recoverable work.

We also applied an earlier clock calibration on a **different** preparation, the [weighed B flight](../../../../../duration/free_turns/WEIGHED_PERIOD.md). With repeatable payment delays it gives a sharp interval for each arrival difference. Even on that assumption the records admit **every fraction of one return** inside the interval.

These are bounded Level 202 experiments under level-indexed repair v0.1. The final law remains open. [First plan](PLAN.md) · [Second launch and timing predictions](TRANSFER_PLAN.md) · [Original signed guide](../README.md)

A [change of one guide door](SWITCH.md) adds one or three measured returns to the journey **to Y itself** under the same hypothesis. X, P and Y each retain their original release words. U distinguishes the routes.

## 2a · What the receivers read

Use both original optical preparations. A release at 1940 reaches X (32676889) after 5,167 or 5,169 ordinary payments. Check the original capture and signed standard before the paid turns that prepare the guide. X then faces the comparison arm first. Give it two grants. With its resident still present it pays twice. Without the resident it pays the comparison arm alone.

The ten-payment guide runs through P (33363969) and Y (33360896) to T (33360903). The other arm takes eight payments to T through 33360898. They share only X and T. On the [six side contacts](routes.py), enable any subset of the two guide returns and four comparison returns. Each selected station pays a neighbour and receives a reply before forwarding. No further intervention occurs between launch and settlement.

Put a label of one at the first guide station and two at the first comparison station. T has a resident and pays U (33360900) first. U reads just this payment. T checks the report by looking for an intervening issue in its own book.

| U receives | What T confirms | Settings per optical preparation |
|---|---|---:|
| Guide label | Y, issue to U, then 33360898 | 22 |
| Both labels | Both receipts before the issue to U | 20 |
| Comparison label | 33360898, issue to U, then Y | 22 |

Reversing T's intake priority reversed the order within all 20 joint intakes. It preserved U's report and every other station's book. Removing the labels preserved the contact sequence. The reports share the history of the same exchange. The counts exhaust a menu of preparations.

**What the second job buys.** T pays Y again. The payment returns through P to the empty E (33363974). E then buys a job witnessed by 33363971 for one grant. Removing X's resident leaves the comparison arm operating, E silent and the price at two. Replacing the resident with a local grant restores every release and purchase word. The payment to E carries both labels. The books identify the extra job enabled by retaining X, without assigning an individual origin to either exit from T.

**Signed work on copies.** Keep the guide straight. Add zero, one or two returns in table order on the comparison arm. On separate unmarked copies stop at the receipt at Y. Match the entire prefix and isolate the signed instrument. In the latter two cases set aside the pending comparison grant at pilot 33360898 or 32674310 respectively. The [nine receivers](../single_redemption/README.md) compare one redemption with custody and a fresh deposit. All nine sums reproduce three times the respective 822-grant calibration columns at Y. The signed sum is −7398 over 2466 readings, hence −3. The four gains come from separate standards. This measures a response of the calibrated apparatus. The fresh deposit gives the same readings. Neither the sign nor the work identifies an electron.

## 2b · From B's clock to the arrival order at T

In the second experiment fund the first neighbour on each arm instead of X. Both pay X. This advances each neighbour to its onward door. The two receipts at X now give the paths a common start in the sense of the [individual payment comparison](../../../../../duration/free_turns/PAYER.md). Use the descending incoming order of the B calibration. Move the two labels one contact farther out on a control copy. Otherwise the labels would already meet at X.

Assume that the time from a receipt to the delivery of a subsequent issue repeats for the same payer, station, ordered intake, recipient, issue count and slot. The count is capped at three and we use the unmarked records. The interval includes handling. For each of the 18 earlier purchases, only differences in dates within that purchase enter the equations. No date origin transfers to X.

* **R** is the interval from credit 7 to 10 at 32674335 on purchase 194.
* **h** is the interval from credit 5 to 6 at T on the same purchase. Both receipts lead to T's third payment to Y. Subtract their passage delays to that payment. The interval from credit 5 to 8, following T's payment to 33360898 and its reply, reduces to R. Thus 0 < h < R. Credits 27 and 28 reproduce h via T's tenth payment to U.

Start at the first receipt from 32676876 at X. Withhold T, U and E. Trace each arm only to the issue entering T, excluding later replies. The [reader](timing.py) follows local contacts without the switch settings. Subtract the passage sums, guide minus comparison. For s guide returns and c comparison returns, exact elimination against the earlier B equations alone gives

    arrival from Y − arrival from 33360898 = h + nR,     n = 1 + s − c.

| n | −3 | −2 | −1 | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Settings | 1 | 6 | 15 | 20 | 15 | 6 | 1 |

So Y comes first precisely for negative n. Both optical senses confirm all 64 calls. At zero the comparison arm comes first in T's ordered book. Both payments arrive in the same intake. The latter fact has a separate explanation. The two unbranched paths advance by ordinary service until they meet. An added return requires two more payments and every intermediate has one resident. Counting those payments and applying T's priority also predicts every reading. The order test cannot select between these explanations.

## How precise is this comparison?

Here is a construction showing the exact remaining freedom. Set R to one and pick any h strictly between zero and one. Put d = (1 − h)/9. The [checker](windows.py) assigns each matched payment an integer label from the books alone. This is a witness for alternative dates. No label is used to infer a measured time.

At an odd receiving register the label is 2r and at an even one it is 2r+1. Require one step along each measured passage, allowing additional waits between issues and the next intake. Consecutive receipts can use the same label only in increasing slot order. Solve the differences by propagating the exact steps in each connected component and allowing an even shift per component. The resulting labels meet every order constraint on all 18 calibration purchases and the unmarked second launches, including their deletion controls.

| Receiver | Date of issue, in local book order for that label | Receipt dates in slot order |
|---|---|---|
| Odd | r + d/4, r + 2d/4, r + 3d/4 | r + d, r + 2d, r + 2d + h |
| Even | r + h + 3d plus d/4, 2d/4 or 3d/4 | r + h + 4d, r + h + 5d, r + h + 6d |

Each expression is affine in h. In units of 1/36 the checker evaluates both limits 0 and 1 exactly. Every required order is weak at both limits and strict at least once. Every repeated term has the same two endpoint values across the purchases and releases. Linear interpolation therefore preserves the full set of strict orders and delay equalities. R retains value one and T's credit 5 to 6 difference takes the chosen h. Thus the open interval from n to n+1 in returns is sharp for each prediction. The **same** h occurs in all predictions, so subtracting two differences cancels it.

This calibrates changes in arrival separation under the delay hypothesis. It leaves transit versus handling, the proper duration of a return, autonomous rest phase and inertial mass unresolved.

## 1 · Replay and the width control

Run `python -IBS read.py` and `python -IBS timing.py` here. With native dependencies use `python -IB acquire.py` and `python -IB trigger.py`. The two [records](books.json.gz) and [triggered releases](trigger.json.gz) have decompressed SHA-256 values `91bdd4d872415d59a4fe818fe7c2776d01e8db47542b05bb6814467707d0a3ac` and `177d1a75f6a9dde017ff8a8913489cf3e2f693a70825b2bf13d7ccd224683cc1`.

The first whole-record comparison between widths five and six failed. One spare pilot recipient, 33363990, records 33363987 in slot zero at width five and slot one at six as two neighbours enter the patch. Both records are retained. The spare has no outgoing payment and contributes to none of the nine readings. The flight and purchase books agree exactly. Widths six and seven agree in full on both experiments with opposite scans.
