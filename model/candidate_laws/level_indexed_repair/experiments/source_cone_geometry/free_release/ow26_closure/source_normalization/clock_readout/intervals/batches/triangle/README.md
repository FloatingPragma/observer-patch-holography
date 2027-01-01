# Can three receipt clocks keep a common time?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** Each pair of observers can assign a constant duration to each observer's ticks. On one preparation the three observers together cannot do so, even choosing three different durations. On two other preparations they can. Their three ordinary books look identical. What changes is which payments have already reached another observer through intermediate homes.

Observer 8 can tell the three apart with two reports from C. The report difference selects a prediction for every new payment in a single-site trial and every directed count in a two-site trial. The trial at 25 gives 19, 17 or 7 payments. The comparison tests a common description of order and response on a supplied menu. Proper time, gravity and the final law remain open.

[First forecast](PLAN.md) · [Complete turns](TURNS.md) · [Third preparation](UNMARKED.md) · [Proof and sharp bounds](BOUNDS.md)

## Which information reaches 8?

Keep the [15 openings](../README.md) at neighbours A (7), B (25) and C (…788037) of 2. Clear the pulse of three units at 2, two successive single grants at W (…788144), then **25 units together** at W. Allow settlement after each grant. The 25 clear without a further intervention. The funding sequence specifies the experiment. No duration is assigned to it.

Join each home's ordinary issue and receipt records from formation through the supplied end, removing boundaries between grants. Exactly three openings agree at **all three** of 97, 101 and C. Direct A and direct B start with a unit at the named neighbour. For donor B the donor at 2 pays B. The [separate purchase](../../../../README.md) costs five units on each. Even adding the ordinary book at 8 leaves direct A and direct B tied.

Register 8 with C on new copies. On each receipt, 8 records the latest credit of C that it has learned. Read the last two reports at 8 and subtract. This cancels an unknown origin and needs no mark at the start of the batch. All ordinary books through the batch agreed with the earlier experiment under the change of registration.

| Opening | Reports at 8 | Change | Three constant clocks possible | Payments from 25 | Total over singles | Total over pairs |
|---|---|---:|:---:|---:|---:|---:|
| Direct A | 4 → 8 | 4 | No | 19 | 455 | 37,828 |
| Donor B | 4 → 5 | 1 | Yes | 17 | 455 | 37,955 |
| Direct B | 2 → 5 | 3 | Yes | 7 | 431 | 36,052 |

The [clock test](clocks.py) uses the last 9, 4 and 5 receipts at 97, 101 and C respectively. These all lie in the uninterrupted batch. It compares copies of the signed books through **all relays**. The three homes lie on the same lane. The native pair instrument here reads 8 and C. The three-way order is a calculation from the shared records.

We chose the first two openings after seeing the earlier ordinary books with the batch marked. In the first forecast 8 reads 5 or 2 relative to C's credit at the mark. When we removed the mark we found the third match. C has one fewer earlier receipt and one more in the batch on direct B. The new difference rule used the first two measured reports and predicted the third. The order comparisons reuse the old books. Each response forecast preceded its new trials.

## What follows after a fresh grant?

The [earlier calibration](../../../read.py) uses payments on blank copies to infer which of 319 sites hold a unit and which cyclic door comes next. Apply the selected opening, the pulse and the W grants using [clearance in single steps](../README.md#why-the-interval-books-compose). Each choice gives the same 79 occupied sites. Direct A and donor B differ only in the next door at 2, to 7 or to C. Direct B differs from donor B at 25 and 30. These are deductions from calibration and the law. The prediction never consults the simulator's ending holdings or door positions.

* Grant one unit on a fresh copy at each of 319 sites. The [first](predict.py) and [third](third.py) predictions match all 957 paths, including 240 empty paths per opening. Only starts at 0, 2, 7, 12 and 25 distinguish direct A and donor B. From 7 both pay 2, then 2 pays 7 or C.
* Grant a unit at each member of each unordered pair of the 79 active sites, allowing repeats. Clear both together on a fresh copy. Sequential clearance predicts every directed multiplicity on all 9,480 trials. It need not predict the order of simultaneous traffic. Direct B differs from direct A on 701 pairs and from donor B on 485.
* Direct A and donor B differ on 411 pairs. Both singles distinguish the openings in 15 cases, one does in 370, neither does in 26. For example, 8 and 15 separately give the same paths across the two preparations. Together they cost 27 payments on direct A and 25 on donor B. The extra payments go from 2 to 7 and back. Adding isolated responses without updating the opening fails on 479 and 484 pairs respectively.

The single and double forecasts require the calibrated law and the known menu as well as the reading at 8. The clock inequalities alone leave these payment counts open. A different preparation could give the same two reports. The exact separations assume complete signed records and exact credit counts.

## When identical counts hide a difference

Consider two cleared copies with identical holdings, cyclic lists and next doors except for a shift at one home with three distinct neighbours. Give them identical grants and let both clear. **Directed counts agree exactly when each copy makes a whole number of turns at that home**, including zero.

Equal counts imply equal issue totals there. Any remaining one or two issues in an incomplete turn select different recipients on the two copies. Conversely, take the total issues at every home in the first clearance. If the shifted home makes complete turns, those totals also send the same amounts along every door on the second copy. They leave it stable. By the [first excess argument](../README.md#why-the-interval-books-compose) its actual legal clearance cannot exceed those totals anywhere. Reverse the comparison using the second copy's complete turns. The bounds coincide. This argument transports counts and requires no replay of a possibly illegal order.

In the 3,160 comparisons between direct A and donor B a difference occurs exactly when 2 issues at least once. A [further test](TURNS.md) breaks that shortcut. Three units together at 2 make it issue six times on each copy. All 42 directed payments agree in multiplicity. Homes 2, 30 and C still distinguish their ordinary books. One more unit after clearance costs 18 or 14 payments. The cumulative counts match four together on the corresponding copy, 60 or 56.

## Replay

Run `python -IBS clocks.py` and `python -IBS verify.py` here. They read the [earlier intervals](../books.json.gz) and check the new [registered reports and probes](verify.py). The [native acquisition](acquire.py) repeats every new trial at collar widths 14 and 16, reversing traversal for the W grants and probes at 16. The two widths give identical saved records. This tests the bounded preparation only. With the native dependencies run each command below. Digests cover the uncompressed JSON.

| Replay | Signed records | SHA-256 |
|---|---|---|
| `python -IB acquire.py` | [First two openings](responses.json.gz) | `b11b3a710a286de850c6e4f63a1eb821ab89401688f068aae9d57f132eb3e0bf` |
| `python -IB acquire.py --turns` | [Complete turns](turns.json.gz) | `99176f35dc2f039202cf30993608d18862f0cb4189969323f70bfc7587f0edb9` |
| `python -IB acquire.py --third` | [Third opening](third.json.gz) | `b7ba0f308a01a7fa6f49b112aef591ded8194791a25f8baf0605e42fa6b42dce` |
