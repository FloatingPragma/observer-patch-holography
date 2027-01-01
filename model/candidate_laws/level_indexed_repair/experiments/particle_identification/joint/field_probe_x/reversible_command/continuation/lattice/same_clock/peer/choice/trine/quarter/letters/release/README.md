# One free release gives J the reference and R a second answer

**2a and 2b · Level-indexed repair v0.1.** After preparation, a single release to settlement gives two readings. J records the original reference product Z. R recovers the product that the separate phase measurement M would have given on the same preparation. **All 64 forecasts on each of three placements agree.** No one reads a sign to schedule a payment, sends a comparison on request, or funds an intermediate step.

The distinction comes from a writer's receipt clock. A change in the writing order can leave **every exterior payment word and page unchanged** while changing the writer's credit delivered to R. The experiment gives a physical second measurement on a prepared apparatus. The resulting joint observations also [exclude one natural quantum calibration](CALIBRATION.md).

[Forecast](OPENING-PLAN.md) · [Level 4](opening4.json.gz) · [Level 202 width five](opening5.json.gz) · [Width six](opening6.json.gz) · [Native acquisition](opening_run.py) · [Independent replay](check_opening.py) · [Earlier controls](CONTROLS.md)

## One setting, two observers

Use the [three facing pairs](../../README.md). Each U and V has a sign on its first receipt. Fix the **straight** gate order and register the first writer E of the third V sign with the receiver R. R lies on the first branch immediately next to J. Give two units to each U as for direct Z. At this same opening give one additional, initially empty station the amount below. Release once. The two traversal orders give identical records.

| Placement | Junction J | Receiver R | Writer E | Extra grant | R reads E on receipt |
|---|---:|---:|---:|---|---:|
| Complete Level 4 | 1028 | 2051 | 90 | 51 at 1096 | 3 |
| Level 202 widths 5 and 6 | 32674306 | 32674329 | 32677266 | 33 at 32674312 | 14 |

We chose the grant sites and amounts in a preliminary search using positive U signs on Level 4 and width five. The search looked for a path that would carry the writer's credit while preserving the original Z record. Width six tests the transfer of the width-five instrument. These are supplied apparatus parameters. No minimality is claimed.

Write $a,b,u$ for the three U signs in branch order and $v$ for the third V sign. J records the same first five entries as on [direct Z](../../books.json.gz), including the three incoming signs. Their product is $z=abu$. R needs only its own second receipt, a retained page, and the credit from E on the designated receipt.

| What R sees at receipt two | What follows | $ab$ |
|---|---|---:|
| Incoming mask 3 | Both earlier signs were positive | +1 |
| Mask 7 and a page for pair 3 | Exactly one was positive | −1 |
| Mask 7 and no such page | Both were negative | +1 |

Each arm starts with unlabelled relays. A positive first sign carries mask 3, which seals the corresponding page at an empty relay. A negative one carries 7. J's first issue carries the union of the two signs and forwards missing pages. This explains the table irrespective of which arm reached J first. A page absent at receipt two can still arrive later. That happens in 16 of the 128 full-dose histories per placement including the gate controls. The [reader](check_opening.py) checks the original date and also uses the final page alone. Count it as present at receipt two only if its author is R, J or the last relay on branch B.

**The clock measurement.** E has a writing payment to make and an incoming payment to receive. On a negative sign E receives first and the issue carries credit one. On a positive sign E pays first and has no credit to report yet. With the straight gate this difference reaches the third V. Ordinary service propagates the latest known credit. R's record at the date in the table gives **1 for minus, 0 for plus**. Here zero means no stamp has arrived. Every earlier entry in that clock column is zero. R now multiplies the sign from its page comparison by this last sign. This gives $m=abv$, the forecast checked against the [separate M releases](../../books.json.gz). The observer never opens the writer's book. The replay uses paired contacts to audit every step of the inference.

For example, on Level 4 the straight instructions `000` and `400` both give J's original prefix `1b 1d 18 1c 19`. In both, R at 2051 sees mask 3 on receipt two. R's ordinary payment word is identical, `1c 1a 1b 18 3b 39`. Its three reports of E's clock are **0,0,0** on the first instruction and **0,0,1** on the second. The reference answer stays positive and the second answer reverses.

## What changes under the calibrated phase operation?

Use two copies of L+ and one of Z+ from the [earlier census](../../check.py). Compare each straight instruction with the straight instruction having the [rotated splits](../../device.py) and identical U signs. The controlled change is in the preparation. E, the gate selection, funding, receiver and scoring rule stay fixed. This comparison does not turn an already completed source in place.

| Reading per 96 tickets, each placement | Before | After |
|---|---:|---:|
| Positive Z at J | 48 | 48 |
| E credit one at R | 48 | 48 |
| Positive M inferred at R | 48 | 72 |

Thus the changed frequency is in the relation of two readings in R's own notebook. The reference books agree ticket by ticket. The census weights are supplied and repeated tickets are counted with their prescribed multiplicities.

## Three controls

* **One unit less.** With 50 or 32 extra units, R stops at receipt 2 or 13 respectively. All earlier E reports are zero. The detector has no answer, even though J still gets Z. Counting an absent receipt as a positive answer would create a false signal.
* **Other relay.** Keep E and the full grant but select the second gate relay. All 64 final credit reports per placement read zero. The first writer no longer supplies the selected sign.
* **Ignore the writer's clock.** The complete exterior payment and page histories collapse to eight possibilities, one per U triple. With E's report, the straight panel has sixteen. The [calibration test](CALIBRATION.md) spells out who may compare which records.

Run `python3 -IBS check_opening.py` here. With the [native dependencies](../../../../../two_returns/README.md#replay), run `python3 -IBu opening_run.py` to reacquire both doses on every instruction in both orders. A separate legal queue reserves journal space and checks final stock, hands and all directed totals. The native paid history determines what R actually learns. No scheduler count enters the measurement. The two receipt dates specify local events, with no asserted equality of elapsed times.
