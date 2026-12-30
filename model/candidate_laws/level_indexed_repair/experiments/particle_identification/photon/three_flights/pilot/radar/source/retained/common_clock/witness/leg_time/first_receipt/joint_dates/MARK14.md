# What independently brackets the change of phase at 417 and 160?

**1950 provides a returning witness on both guide preparations.** Let Δ be the date of 160's 14th receipt from 1601 minus the date of 417's 14th receipt from 422. On negative guide 4/1/1603 the books establish the causal chain

    1950:2 < 417:14 < 160:14 < 1950:25

where each number is a receipt ordinal on that observer's pilot. On negative guide 4/2/189 they establish

    1950:2 < 417:13 < 160:14 < 1950:26.

Here 1950 counts actual receipts from 1945. The two 14th marks on the second preparation are causally incomparable. The source issues, every intermediate bilateral transfer and all three observers' local orders enter the check. [Complete reader](mark14.py)

| Uniform pilot periods imposed within each run | Δ₁ on negative 4/1/1603 | Δ₂ on negative 4/2/189 |
|---|---:|---:|
| None | Positive, unbounded | Any real date difference |
| Only 417 and 160, equal period | (0, ∞) | (−1, ∞) |
| Only 1950 | (0, 23) | (−∞, 24) |
| 417, 160 and 1950, equal period | (0, 23) | (−1, 23) |
| All guide pilots, equal period | (0, 23) | (−1, 23) |

All finite endpoints are open. In the last two rows 160:14 precedes 1950:26 and 1950:2 precedes 417:13. Advancing one tick to 417:14 reduces the second upper bound to 23. Each numerical row uses the stated pilot period as its unit. If that unit also transfers between the two preparations, the exact difference satisfies **−24 < Δ₂ − Δ₁ < 23**. Zero and either sign are possible. With different period units the intervals need conversion before subtraction.

The reader projects all paths of each complete finite signed book onto the enrolled marks. A path from signed ordinal i at u to signed ordinal j at v forces the origin at v minus that at u to exceed i−j. For a receiver with just its 14th mark enrolled, that event is assigned a free date directly. Summing the inequalities along paths gives both extremal bounds. All closed paths have strictly negative total weight, so every point strictly between those bounds extends to dates of all enrolled marks. On the finite order the intervening unmarked events can then be given strictly increasing dates. Sharpness here applies to these causal and uniform-pilot premises, with free relay and transit durations. Adding a flight model or sharing phases between preparations can further restrict the intervals. [Relay comparison and its assumptions](RELAY_SHARE.md)

Run `python3 -IBS mark14.py` next to `guide.py`.
