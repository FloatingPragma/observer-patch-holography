# Two then one hides the choice. One then two reveals it

**2a and 2b · Bounded Level 202 · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=late-choice) · [Payment books](late.json.gz) · [Acquisition and audit](check.py)**

Someone gives one unit to 8 or 10. **Observer 0’s record from opening is identical either way.** Then 0 gets three units in two batches. Try the two possible orders on separate copies.

* **Two then one.** Both choices give the same seven entries at 0, including the same reports of 5’s clock.
* **One then two.** On entry five, 0 either pays 7 or receives a payment. In either case the question ends with the same totals on all six channels.

This closes a loophole in the [earlier test](../README.md). There, 0 could remember which preparation it had seen. Here the choice is made **after** the common history. The comparison is local to 0. The other stations need not be ignorant of the choice.

Further tests show [how 0 gets both answers in one history](again/README.md), [why four preparations need four distinguishable labels](pair/README.md) and [which constant round trips fail](clock/README.md).

## What 0 sees

Use the [held-out opening](../FORECAST.md#what-was-withheld), seed 1478. Start with B, then give 0 four units. After this clears, give one unit to either 8 or 10 and let it clear. The late payment reaches neither 0 nor 5. The laboratory supplies these preparation cuts, the sites and the funding. The observer receives no choice label.

At 0 the question starts after entry 87,718. If the first batch has two units, admit the last unit just after the sixth entry of the question. If the first batch has one, give the last two immediately after the first entry. No clearance message or specified delay is used between these two batches.

Here + means 0 receives from the indicated neighbour and − means 0 pays that neighbour. Read from left to right in 0’s book, with ordinary intake priority.

| Question | Late site | 1 | 2 | 3 | 4 | 5 | 6 | 7 | Marks from 5 on the two receipts |
|---|---:|---|---|---|---|---|---|---|---|
| 2 then 1 | 8 or 10 | −7 | −3 | +3 | −5 | +5 | −7 | −3 | 17,270 and 17,273 |
| 1 then 2 | 8 | −7 | −3 | −5 | +5 | **−7** | +3 | −3 | 17,273 and 17,273 |
| 1 then 2 | 10 | −7 | −3 | −5 | +3 | **+5** | −7 | −3 | 17,270 and 17,273 |

The fifth entry is 87,723 on this book. Reverse the intake priority and the two receipts in the last row change order. The distinction at entry five survives. Every question pays 3 and 7 twice each and 5 once. There is one receipt each from 3 and 5. With positive integer batches, three units is the smallest budget admitting two different ordered splits into two batches.

## Why order matters

Track the first question payment from 0 to 3. On B with a late grant at 10, station 3 pays straight back. With the grant at 8 it first pays 10, receives the return and then pays 0. The grant has changed the next door used by 3. The two branches of the detector can therefore reply together or separately.

In the reference question 0 pays 5 only after receiving the reply from 3. In the second question 0 pays both 3 and 5 before either replies. A direct return from 3 now arrives in the same intake as the payment from 5. With the detour, 0 has time to pay 7 before the second receipt. This is a comparison of local event order. No duration has been assigned to an empty service.

**Two controls.** Repeat on preparation C with ten extra units at 0. The question starts at entry 87,730. The site giving the detour reverses. This excludes a fixed answer attached to site 8. With equal weight on B and C, either site alone gives the same two possible second replies equally often. The earlier preparation and the fifth entry together identify the site. That weighting is a counting convention. On A with fourteen extra units at 0 the late choice also reproduces the [eight-unit contrast](../README.md) with the whole earlier record fixed. Use the same 19 and 11 entry cuts between batches.

## Checks and scope

The sites and schedules were selected by a search of cyclic payment counts on the known opening. We then tested the specified interventions on the native law. All three preparations pass with both priorities and both service traversals. These are exact comparisons on the selected cases.

The [replay](check.py) verifies the signed entries at all 22 working stations and the local funding cuts. The native check compares 0’s full payment record, funding, retained peer marks and direct registers across the two late choices. All labels are blank and no pair page is created. At fixed late site the other 21 workers have identical **ordered payment words** under the two questions. That last statement excludes additional registration data. At fixed question, 3 can distinguish its own routing directly.

The result demonstrates a second local measurement at fixed channel frequencies. It also exhibits a classical mechanism for the distinction. It does not establish coherent superposition, the Born rule or an energy conversion. Any proposed physical equivalence based on the reference reply alone fails on this intervention.

Run `python3 -IB check.py` here to audit the archive. Use `python3 -IB check.py --native` to regenerate all records, including the peer marks, and verify both service traversals.
