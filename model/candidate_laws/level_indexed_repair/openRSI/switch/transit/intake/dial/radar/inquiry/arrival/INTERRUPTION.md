# Can a payment fit inside an issue gap?

**2a and 2b · bounded Level 202, seed 1486.** Use the [work panel](THRESHOLD.md)
and the [six intake orders](../../../../../../../relay_work/SPANS.md).
Digits 0–2 are issues. At 40, 3 means a receipt from 23. At 23, use
3 for a receipt from 40, even after changing the intake order. Brackets
denote elapsed intervals along one local book. All duration statements
concern proposed common units. [Web replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=interrupted-issue) · [Run the reader](interruption.py) with
`python3 -IBS interruption.py`.

## One local comparison

40 records **20312**. Its first 2 pays 23. The incoming 3 comes from
23's issue 0. Suppose 23 issues **20** consecutively after receiving
that payment, ending at the returning 0. Write D for the sum of these
two issue-to-entry delays, including any intake waiting. Comparing
the two accounts of the exchange gives

```
[20]₄₀ + [03]₄₀ = D + [receipt to issue 2]₂₃ + [20]₂₃.
```

So even the single inequality **[20]₂₃ ≥ [20]₄₀** would force D below
[03]₄₀, hence below the interrupted issue gap [031]₄₀. With **120**
at 23 the same bound holds for D plus [12]₂₃. The link costs can vary.
No common origin enters. The inequality comparing work durations is a
premise. Equal numbers of payments do not establish it.

All 434 work preparations contain the first comparison at 23 entries
5–9 against 40 entries 9–13. Among the 378 higher-dose preparations,
the [four-credit spans](SPREAD.md) at 23 read **5203132303**, then
**3412345** or **3401345**. Thus they include a 20 and a 12 or 01.
They provide no independent elapsed duration for these operations.
Each intake order in the separate six-unit panel has a 20 comparison
on all 28 records, and a matching 012 after the request on the 20
records with at least two units early. No record there has 120.

On the work panel 104 histories have 120. In 72 of them,
$L=19+6n$ and $K\le 2$ at 38 identify the **first 120 at entry
$48+12n$** at 23. The other 362 never have that first position.
The next receipt at 38 precedes even the outgoing 2 at 40 by
recorded paths. The rule was found retrospectively.

## What if durations repeat?

Try common durations a, b, c for consecutive issues 20, 01, 12 at
both observers. At 40 allow a distinct cost B for 031, placing 3 at
r after 0. First assume r and both directional delays repeat.
In the 104 histories with 120, another exchange records 012
immediately before the next 3 at 23. The two comparisons give

```
120 before returning to 40     r − D > c
012 before the next arrival    r − D < B − b
```

For the second, the return issue at 23 precedes the incoming 3 by
D + B − r + c, and must fit b + c strictly inside it. Consequently
**B > b + c and D < B − c**.

For any positive costs obeying both bounds a single choice of r
and D works across the 434 preparations, with D fixed by those costs.
Choose positive costs satisfying both, split D into any two positive
directional delays, and take r between D + c and min(B, D + B − b).
Date 40 by these costs. This fixes every 3 and 0 at 23 by matched
transfer. Between successive 3s, extra receipts precede one burst of
at most three issues. Anchor that burst at 0 if present. Its longest
possible lead and tail are precisely 120 and 012. A burst without 0
takes at most c, less than the available period. Put the extra receipts
in the open slack. The same construction handles the truncated ending.
Every path crossing between these two chains uses their direct matches, so the
other entries can be inserted in causal order.

## Which repetitions matter?

Even if r varies, 16 histories have **120** and **201** under identical
last three receipt positions relative to the current entry and changes
in reported credit at 40. For 201, 23's 0 precedes the next arrival
by more than b, giving r − D < B + c − b. Repeating r − D on that
context with stationary link costs forces B > b.

With four receipts of context a control keeps **B = b** throughout.
Use a, b, c = 2, 8, 2 and both delays 2. At receipt i of 40, compare
the signed position and carried credit of 23 with preceding receipts.
Use r = 3 if the last credit jump is at least four. Use 7 only when the last
change is (4,3) **and** the change over three gaps is one of
(12,7), (12,8) or (15,9).
Otherwise use 5. The checker verifies the assignments on all 434
histories. These are illustrative units. A longer local memory can
explain the comparisons with stationary links. That leaves the physical
calibration open.
