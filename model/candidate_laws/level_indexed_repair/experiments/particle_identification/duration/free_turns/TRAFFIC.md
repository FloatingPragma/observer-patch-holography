# Four more observers overturn the two-clock calibration

**Ada and Bea could assign a steady period to every three receipt intervals using their direct exchanges. Four other observers ruled that assignment out.** On the complete Level 1 sphere with reversed intake priority, the two books alone let Bea's period lie strictly between 117/118 and one times Ada's. Five payments around the other side of a ring require it to exceed Ada's. The same two endpoints cannot keep stationary three-receipt periods in any dating respecting all those records.

This is level-indexed repair v0.1. The final law remains open. The [single-flight comparison](README.md) applies to one freely moving surplus. The everyday preparation here starts all working registers with four units. Both results hold on their respective preparations. This exclusion concerns a particular shared description with fixed periods. Physical clocks could change their relative rates, and a different local reading might give better clocks.

## 2a · Direct comparison

Use complete Levels 0–3 and the frozen bounded Level 202 patch. Ada is station 0. Bea is her neighbour across side one, station 11 at Level 0, 7 at Levels 1–3 and compact station 5 on the bounded patch. Preserve all five labels. The initial comparison uses placement 1, door seed 1477 and ordinary priorities. The [two changes](TRANSFER_PLAN.md) replace only the door seed with 2026 or only the incoming order with its reverse. The default results were exploratory. Fourteen of the fifteen direct comparisons exclude even separate stationary periods. The fifteenth contradicted the prediction.

Match each payment by side and ordinal. Write A(i) and B(j) for proposed dates of Ada's and Bea's receipts i and j. When Ada issues after receipt i to give Bea her receipt j, A(i) < B(j). This needs no assumption about the delay. The order also holds along any chain of matched payments and local entries. The comparisons below use positive receipt indices. Give each reader an unknown positive period P spanning **any** three consecutive receipt intervals. The spacings within each turn are free.

On the ordinary bounded Level 202 opening, the direct books give

- B(897) < A(903) < A(942) < B(933), so 12 Bea periods exceed 13 Ada periods.
- A(1010) < B(998) < B(1013) < A(1025), so five Ada periods exceed five Bea periods.

These cannot both hold. Even without stationarity, the product of the two readers' individual longest-to-shortest three-interval ratios must exceed 13/12. At least one exceeds √(13/12). The two windows refer to the same books. They make no assumption about a relation between the two clock origins.

## 2b · The exception and its independent test

On the reversed Level 1 opening the direct orders give

- B(3) < A(3) < A(354) < B(357), so P(Bea)/P(Ada) > 117/118.
- A(3) < B(6) < B(399) < A(396), so P(Bea)/P(Ada) < 1.

The reader constructs dates for **every** direct payment and local receipt order with ratio 192/193. It also constructs dates satisfying weak order at both endpoints. Interpolating either limiting assignment with the strict interior example realizes every interior ratio. The direct interval is exact on this projection.

The [relay test](RELAY_PLAN.md) kept that comparison fixed and opened all 158 signed books on the same sphere. Both endpoint tapes and the complete 154,510-byte tape digest reproduce the earlier run. The following independent route uses no payment across the direct contact.

| Sender | Last receipt before sending | Recipient | Receipt | Payment ordinal on this directed link |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 561 | 9 | 554 | 188 |
| 9 | 555 | 14 | 551 | 186 |
| 14 | 551 | 13 | 555 | 185 |
| 13 | 556 | 2 | 563 | 187 |
| 2 | 563 | 7 | 565 | 189 |

So A(561) < B(565). A direct payment already gave B(457) < A(453). The 36 Ada periods inside this bracket take **less** than 36 Bea periods, contradicting the second direct bracket above. Every interior ratio fails. A separate direct comparison between stations 0 and 9 also requires their period ratio to be both above 13/12 and below one.

This is a pooled inference. Each home provides local entries. The checker propagates the latest causally preceding Ada and Bea receipt indices through every signed payment using the matching ordinals. It checks both traversal orders and separately checks the five ordinals in the table. The calculation does not add timestamps to packets. The comparison uses the full set of ordered contacts. It does not imply that either endpoint received every witness record on its own.

## How much variation is necessary?

Allow unequal intervals. For k = 1 or 3 take the longest duration of any k consecutive receipt intervals at either home divided by the shortest across both homes. The table gives the **infimum** of this combined spread on direct comparisons alone. Each cell gives the one-interval value followed by the three-interval value. A combined spread can include a difference in clock rates between stations.

| Opening | Ordinary | Changed doors | Reversed priority |
| --- | --- | --- | --- |
| Level 0 | 2, 11/10 | 3, 9/8 | 2, 23/21 |
| Level 1 | 3, 7/6 | 3, 5/4 | 100/99, 1 |
| Level 2 | 3, 4/3 | 3, 4/3 | 2, 15/14 |
| Level 3 | 3, 4/3 | 3, 5/4 | 2, 45/44 |
| Bounded 202 | 2, 11/10 | 2, 7/6 | 2, 20/19 |

For example, on the ordinary bounded patch the longest three-interval span must exceed the shortest by more than 10% across the two readers. At reversed Level 1 the infimum for three intervals remains one even with every relay included. Equality is impossible. A strictly positive **margin** there would require more information, such as a minimum transmission time.

**Certificate for each entry.** For a proposed ratio p/q use dates in which each k-interval span lies between q and p. A directed comparison from event u to v of weight w requires t(v) ≥ t(u) + w. Use weight zero for local order and signed payments, q forward over each k-interval span and −p in reverse. The reader constructs integer dates satisfying every weak inequality. Adding arbitrarily small multiples of a topological ordering of the actual causal records makes every causal comparison strict with the ratio arbitrarily close to p/q. Intermediate issues can always be placed between their previous local receipt and the earlier of their next local receipt or their recipient's receipt, in recorded order. The direct calculation leaves other links unconstrained.

For p > q the tight edges contain a directed cycle with a backwards span. Summing around it forces at least p/q since the forward and backward span weights cancel exactly there. Decreasing p breaks the cycle. It must include a causal comparison because a cycle of span edges alone would have equal forward and backward counts. Thus the strict spread exceeds the stated infimum. For ratio one the lower bound is automatic.

A smaller control needs only the [twelve-grant archive](books.json.gz) at Level 1, seed 1477. At equal receipt numbers 3, 6 and 9 the earlier observers are 10, 29 and 10 respectively. The three date differences would be an arithmetic progression under stationary periods. Its sign cannot reverse twice.

Run `python -IBS strain.py` to verify the inequalities and both sides of all thirty bounds. Run `python -IB traffic.py` and `python -IB traffic.py --relay` to repeat the native settlements in both service orders. Matching repeated runs checks implementation. No physical period or particle mass has been assigned.

| Records | SHA-256 |
| --- | --- |
| [Two-reader books and complete tape digests](traffic.json.gz) | `d7cd4356c4e79f9a5c67f8052999cab5a9fad9f3e9a293f0555abdb7195dccf6` |
| [Level 1 signed books](relays.json.gz) | `2b873502a6f8ea0973772f5a2267020ea3f93c5642000d731d73fab56b6afdb7` |
