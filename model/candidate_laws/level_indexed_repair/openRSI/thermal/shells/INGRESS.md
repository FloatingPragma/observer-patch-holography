# Which payments enter the six readings at 23?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** To apply [the two-release prediction](TWO_FALLS.md), observers must identify the resources behind six readings at 23. Comparing the causal past of the first and last readings gives **42 additional signed entries, with one incoming payment**. That payment comes from 23's own earlier book. Neither 19 nor 40 makes a new payment into this set. One payment goes out to 19.

[Native archive](warning.json.gz) · [Payment recurrence](WARNING.md) · [Detector and dates](TRIADS.md) · [Exact reconstruction](ingress.py)

## Which part of the history?

Use command one at first clearance with zero shift and route, thresholds 113 and 118. Admit $40,60,80,\ldots$ units each at 21 and 38 in one purchase. Keep both priorities separate. Number **all signed entries** from one at each observer, counting both issues and receipts. Match each receipt with the corresponding issue in order on that directed link. Keep the local order edges. All counts below are after the purchase cut.

Let $P_j$ contain entry $j$ at 23 and all its predecessors along these edges. The first detector stop is 23's receipt 17, entry 33. The last is receipt 20, entry 38. Count $P_{38}\setminus P_{33}$. This is a difference between the pasts of two readings on one observer's book. Some of the additional records can be unordered with the first reading. No simultaneous slice is implied.

| Book | Last entry in $P_{33}$ | Last entry in $P_{38}$ | Additional entries | Receipts minus issues among them |
|---|---:|---:|---:|---:|
| 19 | 10 | 10 | 0 | 0 |
| 8 | 29 | 36 | 7 | −1 |
| 21 | 52 | 61 | 9 | −3 |
| 38 | 55 | 64 | 9 | −3 |
| 23 | 33 | 38 | 5 | +1 |
| 10 | 12 | 18 | 6 | 0 |
| 3 | 11 | 17 | 6 | 0 |
| 40 | 8 | 8 | 0 | 0 |

These counts hold in both priorities. Of the 42 entries, 34 form 17 matched internal payments. Six issues go to collectors, two each from 21 and 38 and one each from 3 and 10. The two remaining entries have the following matches across the boundary.

* **In.** Entry 13 at 10 receives the issue at entry 29 of 23, already in the first past.
* **Out.** Entry 33 at 8 pays entry 11 of 19, outside the last past.

This accounts for a net decrease of six payment units. It also explains why agreement on the amounts leaves a physical distinction open. In ordinary priority the last two entries at 23 are receipts from 10 and then 38. Reversed priority gives 38 and then 10. Their contribution to the balance is identical. The detector distinguishes them by their signed order.

## What breaks the exclusion?

Hold entry 33 fixed. One can extend the last stop through entry 41 in ordinary priority and 40 in reversed priority without a payment from either endpoint entering the additional past. The next entry in each case receives 40's issue 14. At the other edge, changing just the first stop from 33 to 32 brings in 19's issue 10, received by 8 at entry 27 or 28 respectively. Thus the original left boundary and the extended right boundaries are sharp for the specified exclusion. Expanding the added past cannot remove a newly included receipt.

The [reader](ingress.py) reconstructs both pasts and all boundary matches at each of the six archived balanced trials for this placement from 40 units up. At 60 it also stops as soon as entry 42 at 23 exists. Through this service block both donors pay fully on every visit. Raising their grants cannot change a posting through this cut, by induction on the [service rule](warning.py). All cited matches including the outgoing issue's receipt at 19 already occur in the prefix. Run `python3 -IBS ingress.py` here.

## What is left to weigh?

The exclusion is about matched payments entering this part of the signed history. Initial balances, memories, earlier input from the endpoints, clock control, priorities, supports, outgoing signals and absorption at the collectors can still matter. The one inbound payment need not have been in flight at any specified physical date. The history alone leaves waiting, energy transport and physical location open.

For a proposed source inside station 19, first locate the preparation and the resources required to implement the readings in these six books, including the handoff from 23 to 10 and any external controls. Trace the issue from 8 to 19 and bound the disturbance of the exterior. Compare the two priorities with the **same** energy accounting while retaining the different ordered answers. A detector powered across the boundary could reproduce both orders and invalidate [the coverage premise](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs). Payment units alone cannot certify that premise.
