# Two returns reverse at 8

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Use the [relay control](LEDGER.md#test-and-deliberate-violation) with zero or three extra grants to 38 after its issue 11. Can the same clock conversion for identical local histories and the same round-trip delay difference account for the two runs? The answer depends on **which reports reach the readers**.

[Original books](wait.json.gz) · [Exact check and registration replay](contrast.py)

## The sign from three observers

Numbers following a colon count local entries from one. In both trials 8:31 pays 3:13 and 8:32 pays 19:42. Match the later payments by sender, door and directed ordinal. The table compares two specific returns. Neither has to be an immediate reply.

| Issue | Ordinary receipt at 8 | Funded receipt at 8 |
|---|---:|---:|
| 3:20 | entry 45, credit 23 | entry 43, credit 22 |
| 19:55 | entry 41, credit 21 | entry 44, credit 23 |

Let $A=[31,32]_8$, $B=[13,20]_3$, $C=[42,55]_{19}$ denote local durations in comparable units. Let $D$ be the sum of both issue-to-entry delays on the route via 3 minus the sum via 19. The date at 8 of the return from 3 minus that of the return from 19 is

$$
B-A-C+D.
$$

Each observer's origin cancels. In a reconstruction preserving strict receipt order, the expression goes from positive to negative. If $A,B,C$ stay fixed, $D$ must decrease by the sum of the two arrival gaps at 8. This requires no equality of issue spacings. It includes intake waiting.

## Which prefixes really match?

Require equal elapsed intervals whenever the observer has identical local records through both ends of the interval. Register one even and one odd worker on each copy. The two receive the latest known credit of the other. For each fixed registration compare signed entries, grants and the reports delivered to the registered pair across trials. A carried mark at an unregistered observer is excluded from that local reading. If 3 can read the even partner’s mark on every copy, it distinguishes the trials by entry 19 in every registration.

* In **nine of sixteen registrations**, including the original 40 and 19, the prefixes through 8:32, 3:20 and 19:55 all match. Thus those clock conversions exclude a common $D$.
* In **seven** an earlier mark distinguishes a prefix. Either register 3 with any even worker, or register 19 with 8, 10 or 38. For each of these settings the checker constructs dates for all eight books with equal dates through every still-matching prefix, strict local order and one constant delay for all payments.

The distinction matters for the shared history. The grant attached to 38:12 lies in the recorded causal past of 8:30, 3:13 and 19:42 on the funded run. Comparing the full ancestry reveals a difference. The nine exclusions assume clocks using only the specified local information.

## Predict the sign from a carried credit

The zero- and three-grant copies give two predictors. A mark of 19 at 19 or 9 at 3 predicts the ordinary order. A mark of 20 or 10 respectively predicts the reversal. Repeat the same intervention with one and two grants to test each prediction.

| Extra grants | 19 reads 8 at credit 7 | 3 reads 10 at credit 9 | Sender entering 8 first |
|---:|---:|---:|---:|
| 0 | 19 | 9 | 19 |
| 1 | 19 | 10 | 3 |
| 2 | 20 | 10 | 3 |
| 3 | 20 | 10 | 3 |

Only 3's predictor survives both new tests. These are separate registrations. Neither predictor uses 40's return reading or needs the dose.

## What remains free?

At its own credit 8, observer 10 registered with 23 learns credit 17 or 18 respectively in the original two runs. Yet even pooling all sixteen registrations on copies leaves the duration at 23 from learning 4 to forwarding it undetermined. A joint assignment with uniform delay 200 gives 11,998 units in both trials. Moving only the funded payment 23:34 → 40:42 at both ends by one unit either way preserves every order, transfer duration and matching prefix. Thus all three signs for the wait difference fit. The units and dates exhibit possibilities. Physical calibration remains open.

Run `python3 -IBS contrast.py` for the archived comparison. With model dependencies, `python3 -IB contrast.py --native` checks all registrations against expanded journals and runs the one- and two-grant tests under both traversals.
