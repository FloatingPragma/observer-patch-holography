# What 170 can read on arrival

**2a and 2b · bounded Level 202, q97, seed 1477.** On twelve new purchases, observer 170 can compute all **444** of its proposed pulse dates using its own pulse count and a mark delivered by the service. It need not wait for a later comparison of everyone's records. A separate measurement would still have to establish that the computed differences give elapsed time.

[Timing proposal](PAYER.md) · [Signed books and two registrations](../../../../radar/payer_marks.json.gz) · [Replay and native runs](delivered.py)

[Continuing grants](FURTHER.md) prove the mark identity structurally and test where the timing proposal fails.

## Test on a different allocation

Use opening B after 18's receipt 57, ordinary priorities and the same transfer of one unit from 46 to 14. Give all twelve buyers seven more units each. Now give **both** extra units to one buyer. Do this once for each buyer. The forecasts were fixed before inspecting these books. The additional mark registration and its interpretation are follow-up work.

At 170 let $B_j$ be receipt $j$ from 135 after the cut. At 131 let $A_i$ be receipt $i$ from 170. Let $N$ be the length of 135's signed prefix reaching a pulse. Keep the earlier formula for all twelve, with no adjustment.

$$
 t(A_i)=117+46(i-1)+20N(A_i),\qquad
 t(B_j)=40j+20N(B_j).
$$

| Forecast | Result | Misses |
|---|---|---|
| Every pulse order respected | 12 of 12 | None. The smallest gap across ordered pulses on different books is 11 in these units. |
| $N$ at $B_{13},B_{21},B_{33}$ equals 76, 124, 196 | 10 of 11 | Buyer 71 gives 197 at the last stop. |
| From $B_{13}$ to $B_{17}$ and then to $B_{21}$, four receipts each from 131 and 135 in each interval | 8 of 11 | At 29 and 50 only three from 131 in the second interval. At 71 five from 131 in the first. |

At buyer 46 only order was forecast. Both count patterns also hold there. All intervals exclude their starting receipt and include their ending receipt. These are twelve different settings of one deterministic test.

## A reading available at the receipt

Run the same purchases under both service traversals. Register 170 with 131 and separately with 135. The signed books agree between the registrations. Removing the extra registration at 135 reproduces the original twelve-purchase archive byte for byte in canonical JSON.

At $B_j$ observer 170 learns the latest receipt count $m_j$ from 135. In the matched books the reached prefix at 135 ends exactly at its issue of that payment. The prefix contains $3j-1$ issues, and 135 started with 21 receipts. The replay checks those facts on every one of the 37 pulses on each purchase. Thus

$$
 N(B_j)=(m_j-21)+(3j-1),\qquad
 t(B_j)=100j+20(m_j-22).
$$

Only $j$ and $m_j$ vary. This identity is established on the twelve purchases. It supplies no formula for 131 using its own marks alone.

The three delivered marks at 170 are 59, 83 and 119, except for 120 at the last stop with buyer 71. Thus the predicted intervals are 1,280 and 1,920 in eleven cases. On 71 the second grows to 1,940, giving ratio $97/64$ instead of $3/2$. **The mark resolves the exception locally.**

The earlier [four-reader formula](../../../../radar/DISPATCH.md#how-the-dates-were-chosen-and-tested) also respects every order on these twelve. The replay checks that its predicted ratio is smaller on each purchase. The local computation makes the new timing proposal testable. It does not select between these two physical assignments.

Run `python3 -IBS delivered.py` here to check the reports and both formulas. Run `python3 -IB delivered.py --acquire` with the reference build tools to repeat both registrations under both traversals.
