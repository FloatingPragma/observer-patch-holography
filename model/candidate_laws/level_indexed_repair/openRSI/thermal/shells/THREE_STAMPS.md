# Predicting the next mark at 4224

**2a and 2b · OW-03 and OW-27.** Observer 4224 counts incoming payments from 4025. At count 30 the mark from 3834 still has not arrived through 4433. The [published forecast](THREE_STAMPS_PLAN.md) was **31**. That is when it arrives. Muting the source removes the hit and preserves every signed payment. On a second preparation three dates missing from our first reconstruction also follow from the longer books.

[Earlier comparison](TWO_ORDERS.md) · [Forecast commit](https://github.com/FloatingPragma/observer-patch-holography/commit/8d4739b70b2b8bb5ece5222b2ee5f8ffefe22082) · [Extended signed records](three_stamps.json.bz2) · [Reader](three_stamps.py) · [Native replay](acquire_three_stamps.py)

## What the listeners measure

Use the bounded Level 202 opening 1477 after the low purchases and twenty common units. The listeners L = 4224 and R = 4228 record one payment from K = 4025 in each intake. Count those payments from launch on each listener's own book. Ask for the first intake carrying each of two marks **from a specified neighbour**, X = 4433 at L and Y = 4437 at R. A mark copied earlier through a different neighbour does not count. A shared group number gives no order of admission within that group.

The [dispatch comparison](DISPATCH_CLOCK.md) takes each intake and its following issues as one group. Use only the last receipt of the first relay intake, since a vacancy can wait. Match each directed payment by ordinal. Assume a fixed positive cost per directed contact including immediate service. A delay to a later outgoing door is visible as a change of group. The pilot counts set the scale. This is a calibration of group readings. Division into handling and travel times remains free.

## Which calibration transfers?

Fit on just two 60-unit launches at placement 474962, ordinary priority. Load 4230 alone, then on a fresh start 4650 alone. Use the earlier dispatch comparison's retained stamps on these two trials. Restrict to seven stations. They form a chain

**L — X — 4646 — Y — R**

with one extra neighbour 4642 at X and one 4650 at Y. Exact elimination fixes all six round trips to one pilot interval and the directed L to R path to two. This suffices for every path on this tree. Set the origin at L, then shift each successive station's origin to make the forward leg cost half. Each return now costs half too. The L to R sum means the shift at R is zero. This proves that all solutions agree on listener dates and differences at any single station. The checker verifies existence separately.

In a test, hide both listeners' arrival lists. Use the five internal books to locate the first marked sends to L and R. Connect groups by payments. Within each connected set, following a payment adds half and tracing it backwards subtracts half in the chosen convention. The set needs only one date. Ask a listener for the pilot count at a departure into that set, chosen before seeing the count. Require a positive difference to every target it dates. Prefer a listener with a target there, then the earliest departure ordinal on that contact and then L. No query coincides with a target at that listener. Removing any selected stamp loses a date in this path calculation.

| Earlier records per priority | First detections dated by paths | Recorded but undated | Absent in window |
|---|---:|---:|---:|
| [474962](LISTENER.md), six other loads and [four reordered purchases](DISPATCH_CLOCK.md) | 40 | 0 | 0 |
| [533557](FIXED_SUPPLIERS.md), marks 2 and 16 | 8 | 0 | 0 |
| [571332](TWO_ORDERS.md), marks 8 and 16 | 4 | 3 | 1 |

Both priorities give identical answers. The first row uses marks 8 and 16. On blank, L gives 7 and 12, R gives 15. The four reconstructed counts are L (10,14) and R (9,18). With only 4646 loaded, one departure at L stamped 9 gives **all four at 11**. With 4025 and 4437 cleared individually in either order, two stamps at L give L (9,14) and R (9,15) without consulting R's clock.

These comparisons are retrospective. The instrument was chosen after inspecting the books. Its internal records can include later payments. The two priorities and the repeated launches check invariance. They do not supply independent samples.

## One new arrival and three missing dates

At placement **571332** keep the existing 108-unit launch and extend from 30 to 36 pilot triples. Check both priorities, both service traversals and a muted second source. Each previous 108-unit history is a prefix. Its detector dates also agree with the earlier 90-unit comparison.

**4650 loaded.** At the old cut X has learned mark 16. Its next door is L. The last unfinished intake includes L's sixteenth payment to X, issued at pilot 30. A prompt return takes one interval, so L should first receive the mark directly from X at 31. The new book confirms the prompt group and the arrival. The complete pairs in mark order are L (27,31), R (30,28).

**4646 loaded.** The old observations were L (30,30), R (27,30). Here the question was whether the records could recover those dates without using the end of the old observation window. Read just L's thirteenth departure to X at 25 and R's twelfth and sixteenth to Y at 22 and 28. In the half-turn convention these give the following bounds.

* X's groups 22 and 24 date to 28.5 and 30.5. The matched path between them runs through 4646, Y and 4646. The extension closes group 24. Both marks leave in group 23. After the last half turn their arrival lies strictly between 29 and 31. The only integral pilot count is **30**.
* At 4646 groups 16 and 18 date to 25 and 27. Group 17 pays Y in its group 19, which pays R. Adding the two legs puts the first arrival strictly between 26 and 28, so **27**. The later arrival at **30** already had a path.

Thus all 56 comparisons per priority are accounted for **with the extension**, including the one new arrival. The three recoveries use strict local order and an integral listener count. Only the new arrival was a forecast of an unread hit. No physical time for an individual admission, self-starting material frequency, free wavelength or gravitational delay follows. The [single-unit comparison](../../../openwave/anchor_test/full_opening/exits/lattice/spatial_test/FREE.md) explains why applying a uniform period to arbitrary local counters after clearance would fail.

Run `python3 -IBS three_stamps.py` here. With the native dependencies run `python3 -IB acquire_three_stamps.py` for a byte comparison.
