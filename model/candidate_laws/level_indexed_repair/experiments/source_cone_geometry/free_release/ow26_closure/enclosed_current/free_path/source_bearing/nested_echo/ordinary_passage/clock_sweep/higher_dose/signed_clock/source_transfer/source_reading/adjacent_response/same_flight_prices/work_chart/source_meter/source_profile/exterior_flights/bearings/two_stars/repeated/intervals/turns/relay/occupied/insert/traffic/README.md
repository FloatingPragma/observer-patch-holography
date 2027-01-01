# When traffic changes, which clock comparison survives?

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observer 33
pays 255 times in each window. It receives **219, then 255**.
Observer 16 receives and pays 255 each time. Their incoming receipts
still tick their own clocks. **Even two different constant durations
per receipt fail** to put these exchanges in order within half a
local tick at each close. Counting payments issued between closes
fits exactly. Other comparisons also fit these finite records.

## A prediction for 7

Keep the [two short sources](../PLAN.md), both Early and Late,
and each observer's uninterrupted book. At U86, the closing receipt
at operation 523 on Early or 522 on Late at 16, give 7, 29, 52 and
54 another 255 units each. On a control copy leave 52 and 54 alone.
The new purchase gives nothing to 16 or 33.

Register 16 and 7 on a passive copy. Read the first 85 direct
replies from 16 at 7 after this change. The [forecast](PLAN.md)
starts at **344** on Early or **343** on Late and adds three per
reply. All **340** marks agreed across the four histories. The
controls first missed at reply 30 on Early and 33 on Late. All
85 replies still arrived on each control. The last control mark
was 583 in both cases, against 596 and 595 with all four funded.
Reversing the order of independent senders preserved every book.

## What 16 and 33 can compare

Use the [same intake closes](../RATES.md) as before. After Uⱼ,
16 pays 33. The matching receipt starts the intake ending at
Vⱼ. A return from 33 closes the next intake at 16. Matching
sender, door and ordinal gives

    Uⱼ < Vⱼ < Uⱼ₊₁     for j = 0 through 170.

Each funded neighbour can pay 85 triples. Both readers have
enough to begin, then each receives three in return. This
continues through U171. The replay checks all the matches.

| Intervals between closes | Receipts at 16 | Issues at 16 | Receipts at 33 | Issues at 33 |
|---|---:|---:|---:|---:|
| U0 to U85 and V0 to V85 | 255 | 255 | 219 | 255 |
| U85 to U170 and V85 to V170 | 255 | 255 | 255 | 255 |

The counts at 33 come from its own book. On the controls the
85 new intakes starting with a payment from 16 bring only 206
receipts at 33. Its issues drop to 216 on Early and 217 on Late.
The interleaving above applies to the funded case.

## Can the observers use a constant price per receipt?

Measure durations in 16's units. Let r be 33's relative price.
Allow a free origin for each and error e in each observer's own
units at every close. Flights and waits may vary freely subject
to strict order. The first span at 33 contains 252 receipt gaps
at 16. The second fits inside 258. At half a tick this needs

    220r > 251     and     254r < 259.

Even the best rates need **more than 1329/328 ticks** of error
per close, about 4.05. To see the sharp threshold let mⱼ count
33's receipts from V0 to Vⱼ and put zⱼ = 3j − r mⱼ. The possible
origins for 33 intersect exactly when

    max z − min z < 3 + 2e(1+r).

This is the [order test](../RATES.md#which-rates-fit) on the
interleaved closes. Centres increase in each book. Remaining
operations fit between the chosen dates in causal order.
The comparisons at j = 0, 83, 170 alone need

    max(249 − 213r, 261r − 261) < 3 + 2e(1+r).

After subtracting three and dividing by 2(1+r), the two terms
decrease and increase respectively. They cross at r = 85/79.
The reader checks the extrema at that ratio on all closes.
Strict order excludes the limiting error.

## How much of the stock change matters?

Call receipts C and issues D. Local balance gives D = C plus
grants and the drop in stock. Include the original balancing
unit at 16 after U0 on Early. Observer 33 receives no grants
between V0 and V170. It draws 36 units from stock in the first
window, then zero. Consider a comparison reading βC + (1−β)D
with one positive scale per observer. At 16 the two counts agree.
At 33 the **exact allowed range** for β at half a tick is

    −425/1542 < β < 85/318.

Thus a convex mixture gives **more than 73%** weight to issues
at 33. The data leave the weight at 16 free. With zero error both
β = 0 and β = 1/20 pass. For example take Uⱼ at 3j and Vⱼ at
3j + 2 − β(3j − mⱼ). These reconstructed dates apply only at
closes. They assign no duration to a single issue.

For the sharp range put t = 1/r and hⱼ = 3j(t−1) + β(3j−mⱼ).
The order test becomes max h − min h < 4t + 1. From j = 83
to 170 the deficit is constant, requiring 52/53 < t < 262/257.
From 0 to 83 it grows by 36, requiring

    248 − 253t < 36β < 250 − 245t.

Taking the two extreme t values gives the stated bounds.
The replay verifies equality in the relaxed order test on the
entire list at both extreme pairs. Interpolating either pair
with the strict interior point (1,0) gives every intermediate β.

[What a transferable calibration would have to count](TRANSFER.md)
gives the additional hypotheses that force the issue count at
both observers. The [earlier travel bound](../JOINT.md) assumed
a receipt calibration on the shorter window. It cannot be
transferred unchanged to these two windows. A physical duration,
a range and a gravitational response remain open.

## Replay

Run `python3 -IBS read.py` here. It independently settles the
[eight histories](books.json.gz), checks 1,559,616 working
deliveries, the registered marks and the exact inequalities.
Run `python3 -IB acquire.py` in the reference environment for
the native replay with both sender orders and both registrations.

[Extra travel or a shift at 33?](FLIGHT.md) tests the same
comparisons on six contacts using the closes at 7 and 33.
