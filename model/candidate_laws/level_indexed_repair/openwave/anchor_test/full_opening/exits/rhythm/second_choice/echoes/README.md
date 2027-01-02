# How 130 local echoes and three loops compare 3,414 intervals

**2a and 2b · OW-03 and OW-27 calibration.** At 5170 a signal returns after two payments and the next after six. The second gap accounts for **3/4** of the total under the local comparison rule below, even with unequal outward and inward times. The same rule fixes all 3,414 gaps between successive receipts at 5170, 4720 and 4300 on 520 releases, up to one common unit.

The experiment tests **which replies arrive together in the book**. Treating a group as one effective date and carrying durations between preparations are assumptions. No one has measured 3/4 with an independent clock here.

[First plan](PLAN.md) · [Extension](LOOPS_PLAN.md) · [Native trials](acquire.py) · [Replay](read.py) · [Original chains](../../../../../../../openRSI/thermal/shells/COMMON_RATES.md)

## Ask 4300 to send to its neighbours

Use bounded Level 202, opening 1477, placement zero and stock one. Clear 8,192 units each at 732 and 2124 together. On a fresh copy let 4300 spend three. It pays 4511, 4097 and 4095. On first receipt give 4511 two more units, just enough to reach its door back to 4300. The others can pay back already.

| Before 4300 next issues | Ordinary priority | Reversed priority |
|---|---|---|
| Pay for the missing return | 4095, 4097, 4511 | 4511, 4097, 4095 |
| Give two more units to each neighbour | 4095, 4097, 4511 | 4511, 4097, 4095 |
| Withhold the two at 4511 | 4095, 4097 | 4097, 4095 |

Repeat at each of 130 centres where at least two of the 203 tested contacts meet. The first 118 cover the [4300 comparison](../RELAY.md). Both levels of funding give all three replies everywhere. All 125 possible withdrawals of the first required supplement leave two. Five centres need no supplement.

On each of [three loops](LOOPS_PLAN.md), send both ways from each of six origins. Top up the four intermediate relays on first receipt. At the opposite station both final payers arrive before its next issue, in opposite orders at the two priorities. All 18 splits work at full and minimum funding. All 15 possible withdrawals of a required final supplement leave one reply. In all, 436 settings at both priorities and both service traversals give 1,744 trials. The two traversals agree byte for byte. We store one copy.

## What follows if an intake has one effective date?

Keep the order of postings within each group. Date the outgoing group together and regard replies whose order flips as sharing one intake date for this comparison. Use a positive duration $w_{uv}$ per directed transfer from u to v, with forwarding waits charged consistently to the outgoing step. Add along the path. Assume the durations carry across grants, priorities and untreated single releases. No scheduler step enters a reading. Varying delays within one intake or between trials could break the inference.

1. At each centre the three return sums $w_{uv}+w_{vu}$ agree. The graph connecting contacts compared at a centre is connected. Write the common sum as R. Equal directed durations $R/2$ give one solution.
2. Write $w_{uv}=R/2+a_{uv}$ with $a_{uv}=-a_{vu}$. On 3,364 gaps, the two directions of each contact occur equally often. Every contribution from a cancels.
3. Equal duration for two three-payment arms makes the oriented sum of a around that loop zero. The other 50 gaps have just three directed imbalances up to sign. They are the first loop alone (6), the third alone (4), or the first two together (40). So a gap of n payments always gives $nR/2$. Each loop is needed for these comparisons. Perturb the two directions of an edge unique to the omitted loop by opposite small amounts. All echo sums and both other loops survive while at least one predicted gap changes.

This covers gaps between new receipts on the three local books, excluding the initial grant. It does not date the opening, fix one-way speeds or identify a distance travelled separately from waiting.

## Three predictions that could separate clocks

* **5170, releases 4947 and 5172.** The signed book and incoming packets match. From credits 216 to 217 the route goes through 4947 and back. From 217 to 218 it runs via 4945, 4724, 4945, 5166 and 4945. The routes are identical on both releases, so even an unequal fixed-duration table gives identical fractions. The echo reading is 3/4 on both. A dependence on the history of 4947 could change that. When 5170 pays it, its credit is 229 on one and 230 on the other.
* **4300.** Divide the duration from credit 373 to 374 by that from 371 to 373. The ratio is 53/2 on 3892 and 7/25 on 3894. On all 21 matching histories, [4511's earlier reading](../RELAY.md) of 317 predicts below 17/5 and 319 predicts above.
* **4720, release 3142.** From 333 to 335 divided by 332 to 333 gives 37/71. This is below 4/5, on the side of the [shared profiles through radius 17](../THREE_CLOCKS.md). Independent profiles limited to radius 11 and consistent with all three books demand above one.

The [earlier two-answer rule](../THREE_CLOCKS.md) gives both recorded purchases on all eleven matched releases at both priorities. Outside those eleven it gives 26 of 32 pairs at ordinary priority and 27 at reversed priority. On 3508 the four intervals in units of R are 5, 15, 20, 11. The early score is $17(20)-21(11)=109$, yet 4505 does not pay fourth. On 5401 the intervals 5, 9, 16, 19 are unchanged and the paid pair switches from 00 to 01. No rule using those four intervals alone can predict both. [The two payers from the order of the payments](TRANSFER.md)

## Allow imprecision

Let neighbouring round-trip values differ by a factor at most k. The comparisons below use only paths with matching direction counts. Set one reference pair to 1. At distance D through comparisons, a round trip lies between $k^{-D}$ and $k^D$. Combine coefficients for each pair before bounding a difference. For a lower bound use the low endpoint for positive coefficients and the high endpoint for negative ones. Exact fractions give sufficient margins, without assuming a radial clock.

| Comparison | Reference pair | Sufficient k |
|---|---|---|
| All 21 signs at 4300 and the upper test at 4720 on 3142 | 3892, 4093 | 1.020 |
| Both paid answers on the eleven matched releases | 4509, 4724 | 1.008 |

These are hypothetical tolerances. To see failure with looser comparisons, give both directions half the round trip $k^D$. At k = 1.023 from 6114, 6365 the sign at 4300 on 3142 flips. At k = 1.011 from 2963, 3134 the early prediction on 5636 flips. Those examples also require allowing unequal split arms, by factors up to 1.031 and 1.015 respectively. They do not satisfy exact ties.

Run `python3 -IBS read.py` here. To repeat the acquisitions with the model dependencies, run `python3 -IB acquire.py` and `python3 -IB acquire.py --loops`. Each compares with the archived prefixes. The measurements establish neither an undriven matter frequency nor a gravitational response.
