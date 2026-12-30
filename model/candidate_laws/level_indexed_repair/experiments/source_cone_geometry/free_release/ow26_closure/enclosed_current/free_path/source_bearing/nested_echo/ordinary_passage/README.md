# Two paid passages on the original source flight

Observers 35 and 18 identify two deliveries across their shared door in each direction. On the bounded Level 202 opening (seed 1477, source 5 paid 96), home 9 buys the original science grant. When 35 signs the science payment back to 18 it buys one further grant. Every station continues ordinary service. Both observers compare the deliveries on their own clocks. The reference receipt clock counts one tick per incoming payment.

| Direction, science passage to pilot passage | Sender’s receipt ticks | Receiver’s receipt ticks | Sender / receiver entries apart, counting payments too |
| --- | ---: | ---: | ---: |
| 35 → 18 | 2 | 2 | 5 / 4 |
| 18 → 35 | 3 | 3 | 6 / 7 |

Each endpoint can read the local gaps in the table and match repeated deliveries by their ordinal on the shared door. Reconstructing the two full paths additionally uses the collected local books of every visited home and the opening survey. This acquisition does not deliver that collection to either endpoint.

Each observer distinguishes its payments from its receipts and numbers repeat deliveries through the same door. The purchase record identifies the starting point. The earlier paid survey gives the opening stock. When exactly one unit above the resident stock can supply a payment, its preceding grant or receipt fixes its continuation. This test uniquely pairs all 36 science transfers and all 33 pilot transfers in the passage arm. Removing the identified pilot entries reproduces the earlier [science books](../../../held.json.gz) entry for entry. Science reaches 329. The second grant reaches 188.

**The funding event matters.** Withhold the pilot and 35 sends to 18 only once. Pay at 35 just after receiving science from 18 and either funded unit can supply the next departure. Science can turn back to 18 or go on to 52 with exactly the same books. Pay instead at 18 just after its return payment to 9 and both paths are uniquely identifiable. The original science job now lands at 30, though its first four transfers still match the uninstrumented flight. All arms use the same source and both native service enumerations. The additional apparatus consists of the one purchase at its specified local record cut. [Advance protocol](PLAN.md) · [Signed books and grant cuts](books.json.gz)

## What the receipt clocks determine

Let Aᵢ denote 18’s ith receipt after launch and Bᵢ denote 35’s. The sign ≺ means that one event leads to another by successive entries in someone’s own book or through an individually matched transmission. For the passage purchase the books give

- B₁ ≺ A₂ ≺ A₄ ≺ B₄, so two intervals at 18 fit inside three at 35.
- A₁ ≺ B₁ ≺ B₃ ≺ A₄, so two intervals at 35 fit inside three at 18.

Suppose successive receipts at a given home each take the same positive duration in a common time description. The observers may have different periods and clock origins. Strict progression through the signed causal records gives **2/3 < period(18)/period(35) < 3/2**. The verifier uses every cross-observer causal chain. At each interior ratio a relative clock origin orders all comparable timed receipts correctly. The remaining events in the finite causal order can be placed between them. Allowing ties along segments weakens the necessary bounds to the closed interval. The original flight without the additional grant allows every positive ratio.

The later purchase gives a stronger control. B₁ ≺ A₂ ≺ A₃ ≺ B₂ puts one interval at 18 inside one at 35. A₃ ≺ B₂ ≺ B₄ ≺ A₄ puts two intervals at 35 inside one at 18. Even permitting zero-duration segments, the comparison requires period(18) ≤ period(35) **and** period(18) ≥ 2 × period(35). No positive pair satisfies both. The receipt clock advances exactly as specified in every arm. A constant conversion from each observer’s receipts to duration on a common time description fails this control.

The period bounds are a follow-up deduction. The four signed-book forecasts, the two passage comparisons and the identity controls were registered before acquisition. These purchases dispense with the earlier clock programme’s selective service and deposit withdrawals for the **two passage comparisons**. An independent physical period, radar distance for the original nested echo and source-induced gravitational frequency shift remain open. [Public forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/d510f36916)

From this directory run `python3 -IBS forecast.py` and `python3 -IBS read.py`. To reacquire every book in both service enumerations use `python3 -IB acquire.py` with the reference law’s NumPy environment. The reader uses signed books, grant cuts, surveyed opening stocks and the registered contact roster.
