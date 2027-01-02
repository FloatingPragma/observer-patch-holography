# Recovering a signal interval from both branches

**2a and 2b · OW-26 and OW-27.** On the [two passive returns](TWIN_RETURN.md), observer 4224 counts **four** pilot intervals between arrivals. Observer 4228 counts **nine**. How far apart were the original transmissions at 4865? On the blank trial, the signed comparison gives **five** through either branch. All calibrations of the dispatch groups below agree. The extra intervals are spent waiting for particular outgoing doors. This result calibrates comparisons in pilot turns. It gives no conversion to an inertial mass, a physical range or a gravitational delay.

[Replay](dispatch_clock.py) · [Order forecast](DISPATCH_PLAN.md) · [Acquisition](acquire_dispatch_clock.py) · [Descending grants](dispatch_clock.json.bz2) · [Two local changes](local_order.json.bz2)

## How the two observers can agree

The [same two issues](TWIN_RETURN.md#which-issue-was-seen) leave 4865 for 4646. The left route continues via 4433 to L = 4224, the right via 4437 to R = 4228. The listeners identify incoming marks by these contacts. They each count one payment from K = 4025 in every intake. Each listener's pilot numbers start locally at launch. The $j$th payment from K to each is part of K's $j$th triple.

At a relay take the interval from the first intake with the mark to its first dispatch group paying the required door with that mark. A payment in the immediate group has **zero extra wait**. It can still cost time to deliver it and perform that immediate service. In each cell the two entries are the extra waits of the first and second marks in pilot turns. These four cases have B = 4646 initially vacant.

| Loading | Through 4433, waits at 4646 | At 4433 | Through 4437, waits at 4646 | At 4437 | L gap | R gap | At 4865 |
|---|---|---|---|---|---:|---:|---:|
| Blank | 1, 0 | 0, 0 | 0, 3 | 0, 1 | 4 | 9 | 5 |
| A = 4230 | 1, 0 | 0, 1 | 0, 0 | 2, 1 | 4 | 3 | 4 |
| C = 4650 | 0, 0 | 0, 1 | 0, 0 | 1, 1 | 5 | 4 | 4 |
| A and C | 0, 0 | 0, 1 | 0, 0 | 1, 1 | 5 | 4 | 4 |

Add the first mark's waits to the observed gap and subtract the second mark's waits. On blank the left result is $4+1=5$, the right $9-3-1=5$. On A the right result becomes $3+2-1=4$. The replay determines the waits and emission gap from local groups **without using either reported gap**. For B loaded we test arrival dates only. The [origin control](TWIN_RETURN.md#which-issue-was-seen) leaves a choice of departures from 5084 there.

## A finite calibration from the books

Use the [twenty-turn records](LISTENER.md) on the bounded Level 202 preparation 1477, placement 474962. The panel contains the six stations on the two branches and their neighbours out to two contacts, without passing through K. That gives 22 stations. At a station group consecutive receipts with the immediately following run of issues. Use closed groups only. For the first group of each relay use only its last receipt, since an initial vacancy can retain a unit without an immediate issue. After the first dispatch the worker keeps one and clears the excess from each intake of at most three. The grouping can then be read by signs alone.

Assign one effective date $x$ to a group. If a payment leaves a group at u and enters one at v, require

$$x_{v,j}-x_{u,i}=d_{uv}.$$

Match each payment by its ordinal on the directed contact. The same $d_{uv}$ applies to immediate service on that contact across preparations. Give each direction its own unknown. Later dispatches must use their actual groups. Assign L and R their retained pilot stamps. This is a comparison of observer readings. Shifting the origin at an internal station and adjusting all its incident delays accordingly preserves the equations.

**Existence.** One solution gives every immediate contact half a pilot turn. To exhibit it, start each K triple half a unit before its corresponding pilot receipt, add half for each payment, and date an outgoing run by its last incoming receipt. The checker follows matched payments in causal order, verifies the receipt groups, local ordering and both listeners' counts, including the withheld observations. The alternating service and the prepaid triples explain why this construction works here. It uses no elapsed time from the simulator.

**What is forced.** The calculation of the answer never sets a leg to one half. Eliminate unknowns by exact rational row operations. A reading is fixed if its expression reduces to a constant. Both directions separately remain free on each of the five branch links, but every out-and-back sum is one. The delays between intake and later dispatch in the table, the source gaps and the arrival stamps are fixed as well. This proves agreement across even the larger linear family before imposing positivity. The positive solution above prevents a vacuous deduction.

## What the reconstruction uses

The reader takes the first two marked departure groups toward each listener from the reporting stations, one per label. It uses the local grouping and directed matches at other relays. It uses no incoming contact equation at L or R beyond pilot eight. After eight retain only the following **outgoing** stamps.

* L keeps 12, 16, 18 and also 11 if B is empty.
* R keeps 15 and 17. Add 13 if B is empty, 9 if any of A, B, C is loaded, and 11 if B and at least one other are loaded.

The schedule was chosen after studying the data. No retained departure coincides with a target at its listener. Later payments can depend on earlier arrivals, so this is a retrospective reconstruction. The [two-book forecast](TWO_BOOKS.md) addresses the separate question of prediction from earlier records.

* For eight loadings the equations recover all **32** listener stamps. Repeat separately at launch budgets 60 and 72 and at each intake priority. Remove R's outgoing stamps at nine. Its first date for C and AC then fails the linear test, as does A at reversed priority. This tests what follows by equality alone.
* Keep the 60-unit calibration. On each of the 56 additional [sixteen-turn preparations](TWIN_RETURN_PLAN.md), allow new unknowns for local dates alone. The solver checks that **no new contact constraint** is needed. It recovers **217 of 217** available dates per priority. Seven second reports from 4437 have no departure in that window and are excluded. The preparations overlap the earlier search. The comparisons test transfer on this panel.

## What if the earlier order changes?

Clearing the same 206 grants one at a time in descending order changes 347 local contact histories while retaining every directed count. Even the full launch words agree on the eight loadings. Between 32 and 33 changed histories enter each launch. None belongs to the 22 stations, and no active worker changes its final two incoming contacts. This control alone cannot test memory of the two most recent payers.

On the usual low plus twenty, clear two more grants individually. Reverse their order on a matched opening. The last two payers at R change from 4025 then 4437 to 4437 then 4025 in each pair. Each launch again pays only K, 60 units. Both priorities and both service traversals give the same reported dates. The launch words agree within each pair at fixed priority.

| Additional grants in either order | L dates | R dates |
|---|---|---|
| 4025 and 4437 | 9, 14 | 9, 15 |
| 4021 and 4228 | 8, 13 | 7, 16 |

The same calibration recovers these dates. Use the blank stamp schedule with all incoming contacts after six removed at both listeners. Remove outgoing 8 at L and 7 and 15 at R. Withhold 3822 entirely. This narrower mask was selected after inspection. Restoring 3822 in the second pair forces a further round trip, between 3822 and 4021, to cost one. That information was unnecessary for the dates. A rule using the order of R's previous payers could assign different costs to the first new operation. These tests give no independent physical duration for that operation.

## What this settles for gravity

The observed changes of the two gaps need no change in the immediate transfer prices. After correcting the handling, both branches yield the same emission gap on each loading. The corrected interval ratio is one. The [coast inverse](COAST_RATIO.md) is then singular. It cannot distinguish a comoving massive addition from a vanishing one. Nor can the pulse books separate an immediate transfer into travel and service times. A contact out-and-back sum of one is compatible with many such splits. The first comparison to add is an independently calibrated turnaround at the same relay. A gravitational reading still needs a measured source and independent range, release and direction comparisons.

Run `python3 -IBS dispatch_clock.py` here. With the native dependencies repeat `python3 -IB acquire_dispatch_clock.py` and `python3 -IB acquire_dispatch_clock.py --local` to verify the two new archives.
