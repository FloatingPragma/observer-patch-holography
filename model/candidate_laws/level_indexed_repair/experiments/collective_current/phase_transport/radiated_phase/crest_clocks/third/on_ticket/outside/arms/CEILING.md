# Seventeen new messages between two ticks

**Between its 269th and 270th receipts from 63112, observer 62737 can enclose seventeen first deliveries, even after excluding both payments on the clock contact.** Every counted receiver learns something it can distinguish by changing just one writer. Five bits suffice. On the same path no assignment of five persistent bits can cover an eighteenth non-clock delivery.

This is level-indexed repair v0.1 in bounded Level 202 windows. The final law remains open. [Prediction](LATE.md) · [Native runs](late_runs.py) · [Books](late.json.xz) · [Reader](late.py)

## 2a · What the receivers learn

Use the [delayed three-crest preparation](../../README.md), spacing two and traffic radius 52. Call 62737 F and its pilot 63112 P. The [earlier timing test](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/README.md) selected two late paths by looking at the unmarked records. On a fresh copy keep the contacts, early releases and funding. Five local writers each add one independent bit at the end of a specified intake. No grant enters the timing experiment after the release.

In window 55 follow this chain after the first clock receipt. Each row starts where the previous one ended.

| Payments | Sender through receivers | New bit tested at each receiver |
| --- | --- | ---: |
| 1 to 5 | F → 62742 → 62739 → 62748 → 62751 → 62744 | 1 |
| 6 and 7 | 62744 → 62751 → 62746 | 2 |
| 8 to 12 | 62746 → 62751 → 62748 → 62739 → 62742 → 62741 | 4 |
| 13 | 62741 → 62746 | None |
| 14 and 15 | 62746 → 62741 → 62834 | 8 |
| 16 to 18 | 62834 → 62741 → 62742 → F | 16 |
| 19 and 20 | F → P → F | Excluded |

Every charged delivery passes sixteen comparisons with the other four switches fixed. The receiver's entire earlier book agrees and the selected entry changes by precisely the indicated bit. On payment 13 the receiver knows all three bits in the payload. Its next local switch writes bit 8. We keep payment 13 in the order and assign it no minimum cost. The payment from F to P also carries new information but we leave the clock out of the price.

In window 59 the endpoints are ticks 236 and 237. The first seven transfers take the same route. Then 62746 pays 62741, which pays 62834. The reply returns through 62741 and 62742 to F. F pays 62832 and hears back before the two pilot payments. All fourteen non-clock transfers pass. The windows are separate experiments. They have different late histories.

For all 64 switch settings, matching each contact by direction and ordinal gives the same payload at both ends. Removing the labels restores all seventeen complete signed books in the corresponding unmarked run. The switches and their appointments are supplied. These are exact checks on the selected paths.

### Why five bits cannot cover every leg in window 55

Along the chain each outgoing payload contains its predecessor's bits. At most five different nonempty payloads can occur because each strict increase adds a bit. Within one stretch of constant payload, count each distinct station at most once and subtract the initial sender. A repeated visitor already knows the payload. The [reader](late.py) maximizes this upper bound over contiguous partitions, allowing extra cuts since a cut cannot lower the bound. It ignores earlier learning by other routes, which can only reduce the count.

| Available bits | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Window 55 upper bound | 8 | 13 | 15 | 16 | 17 | 18 |
| Window 59 upper bound | 9 | 12 | 13 | 14 | 14 | 14 |

This proves optimality of the **count** at five bits on these paths. A different set of new deliveries can have a different work sum.

## 2b · Compare the clocks without declaring them equal

Use the duration of this one F interval as the unit. Allow arbitrary phases and do not assume any other F interval has this duration. Assign a transit floor g per unit of [work length](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/README.md) to each counted delivery. The lengths come from the separate 96-grant purchases on copies of the preparation. Their application to late travel is under test. Let K be their sum. Each receiver's wait runs from receipt to its first subsequent issue. The n waits end by the next chain departure, even if the first issue goes elsewhere. They are disjoint. With mean wait h and strict time along the chain,

    gK + nh < 1.

| Window | n | K to nine decimals | Ceiling on g | Ceiling on a common guide period |
| --- | ---: | ---: | ---: | ---: |
| 55 | 17 | 13.880353016 | 0.072045 | 0.122302 |
| 59 | 14 | 11.430902253 | 0.087483 | 0.148509 |

For the last column take all sixteen guided returns at 1950. Let their pilot 1945 have regular period r in these F units. Suppose each guide transit takes exactly g times its own work length and the m internal waits have that same mean h on each guide. This is a joint calibration hypothesis. For a guide of length L returning after t marks the unknown phases leave

    (t − 1)r < gL + mh < (t + 1)r.

The middle expression is less than max(L/K, m/n). On every tested guide L/K exceeds m/n. The most restrictive guide in both windows is the 48-contact positive trip through 189 on guide 4, with t = 24. Hence the ceiling is its L divided by 23K. The [exact checks](feasible.py) use rational enclosures for every square root.

### Why this ceiling is sharp for the stated constraints

Let x be the largest (t − 1)/L over the sixteen guides. It lies strictly below every (t + 1)/L. For any positive r below 1/(Kx), choose g/r just above x and then h positive and sufficiently small. All the inequalities are strict. For example, r = 1/10, g = 3/50 and h = 7/10000 work for both windows and all guides.

These inequalities permit dates for the complete enrolled books, with the stated prices on the selected legs only. On the train give each counted transit exactly its price and each counted wait exactly h. Allocate the remaining time among the other steps of the ordered chain, including the two unpriced pilot contacts. On each guide put the launch and return in their recorded pilot intervals, distributing the intervening time according to the transit prices and equal waits. The reader checks the full local order and matches every retained transfer. It places all intermediate guide events before the first interior clock mark and then after the last. Both orders are acyclic. Thus no intermediate event is forced to either side of any interior mark. Any interleaving preserving the two chains works. The remaining finite events can be inserted in topological order, with gaps as small as needed.

This is an existence test for dates respecting those orders. It leaves other transfers unpriced and permits different delays outside the selected waits. It does not show that the guide period actually lasts a tenth of this F interval or that work measures distance. A physical comparison of the two periods still needs a shared standard.

Run `python -IBS feasible.py` for both readers and `python -IB late_runs.py` with native dependencies for all exposures. Archive SHA-256 `4390b94261e8d4054927321d2889de223581c09052f37e22fd34ed15faccc0c3`.
