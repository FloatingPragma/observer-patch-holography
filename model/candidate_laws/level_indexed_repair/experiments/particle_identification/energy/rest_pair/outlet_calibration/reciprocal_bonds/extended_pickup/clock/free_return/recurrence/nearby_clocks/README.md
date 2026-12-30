# Can neighbouring receipts date a free probe?

Observers 5 and 7 can put eight signed events in their measured order using one relative conversion on **47 flights**. Each observer pools the receipts at stations within two contacts, excluding itself. On 22 earlier flights, the full range of compatible conversions was **1 < k < 16/11**, where k converts the 7-group's counts into the 5-group's units. We froze **k = 6/5** and tested it on 127 new source preparations. All **25 of 254** new launches that reached each observer four times passed. Equal scales also passed all 25 new flights and failed one of the earlier 22. Each flight permits its own relative origin. [Original comparison](PLAN.md) · [Frozen new-source test](HOLDOUT.md) · [New signed books](holdout.json.gz)

## The eight readings

On the bounded q97 opening, homes 12 and 25 admitted one and four units. Station 7 launched a single grant. Observer 5 received it at transfers 2, 14, 16 and 18. Observer 7 received it at 4, 6, 10 and 20. The transfer indices identify the actual records. For each interval we counted group receipts strictly after its first reading through its last. Each payment has a matched issue and receipt. The contacts that define both groups were each observed on a signed path in the original archive. [Gravity team's order test](https://github.com/FloatingPragma/observer-patch-holography/commit/6ceea3cc24)

| Fixed group around each observer | 5-group advances | 7-group advances | Conversions on these eight receipts |
| --- | --- | --- | --- |
| Immediate neighbours | 3, 1, 1 | 1, 2, 3 | 2/3 < k < 1 |
| Within two contacts | 7, 1, 1 | 1, 3, 7 | 2/7 < k < 7/4 |

Call the successive advances (x,y,z) at 5 and (u,v,w) at 7. A conversion fits this flight exactly when `(y+z)/w < k < x/(u+v)`. For every other eligible order the reader compares the first four dated receipts at each home. For cumulative counts A and B, the assigned dates are A and o + kB. One offset o must satisfy all the strict comparisons. Eliminating o gives a range of k for that flight. Intersect those ranges to test one fixed conversion for all flights. An observer's own successive dates must also strictly increase. [Exact arithmetic verifier](read.py)

## Which conversions survived?

| Panel | Qualifying flights / launches | Any conversion per qualifying flight | Equal scales | One interval common to the panel |
| --- | ---: | ---: | ---: | --- |
| Earlier, immediate neighbours | 22 / 436 | 20 / 22 | 8 / 22 | Empty |
| Earlier, within two contacts | 22 / 436 | 22 / 22 | 21 / 22 | (1, 16/11) |
| New, within two contacts | 25 / 254 | 25 / 25 | 25 / 25 | (6/7, 16/11) |

The earlier panel contains 218 paired launches, including the source controls. Six distinct interleavings of the two observers' receipts qualified. On the (5,3,4) preparation launched at 52, the two-contact groups require k strictly above one. For the new panel we admitted all triples from 0 to 6 with maximum exactly 6 at (5,12,25), then independently launched at 7 and 52. Five distinct interleavings qualified. Both the held 6/5 test and its equal-scale control had zero failures. The combined interval is (1,16/11). The other launches provided fewer than four readings at one or both observers.

Both group counters advance on payments made by the **same travelling grant**. The groups also share members. These observations establish transfer of an order calibration on the stated trials. Independent proper time, elapsed duration in physical units, synchronization of flight origins, and a mass-frequency relation remain open. OW-03 retains its grade.

**A retrospective check on assigning absolute dates.** On the (4,2,0) source preparation, 9’s first receipt was from 18 (word 04), and 56’s first was from 35 (word 03). Launch at 7 and their receipts occur at transfers 4 then 15. Launch at 52 and 56 receives at transfer 2 before 9 at transfer 17. The settled starting books and the complete local prefixes through those receipts agree at both receiving homes across launches. In 68 of the 218 original launch pairs, two nonlaunching observers had such an order reversal at identical prefixes. This example attains the shortest latest transfer. Assigning trial-independent common dates solely from those prefixes misorders one of the flights. The conversion test above instead permits the observers to align origins separately on each flight.

Run `python3 -IBS read.py` to check the original archive, new signed records, all order patterns, fixed scales and feasible intervals. In the law environment `python -IB acquire.py` reproduces the complete new source and flight records in both native service orders.

## Transfer to the weighed capture and complete spheres

On the original B release, N's neighbouring observers counted (1,1,5) across N's three intervals. K's counted (5,1,1). All eight signed receipts fit for **2/5 < k < 5/2**, including the frozen 6/5. These are the complete N and K receipt books from release to quiescence. On complete Levels 0 and 1, each working observer received one grant in turn. We applied the same rule to every donor and working neighbour that received at least four times each. A drain terminated the path.

| One-grant trials | Eligible directed pairs | First eight fit at equal scale | First eight fit at 6/5 | All receipts fit at 6/5 |
|---|---:|---:|---:|---:|
| Complete Level 0 | 61 | 27 | 42 | 11 |
| Complete Level 1 | 319 | 167 | 193 | 30 |
| Original bounded B release | 1 preparation | 1 | 1 | 1 |

On the four-return flight, observers 37 and 100 measured (5,1,6) and (7,1,5) at their first four receipts. Their strict conversion interval was **6/7 < k < 1**. Over all ten receipts apiece, every constant conversion failed. Their observer clocks still recorded the four exchanges. [Registered transfer](TRANSFER.md) · [Check the local pages](transfer.py)

## What can an early comparison predict?

Reveal the chronological prefix until both parties have received twice. That fixes a range of possible relative origins. Give the decoder only this range and the two group readings for a pair of later receipts. If every permissible origin predicts the same order, open the matched flight journals to check it. Counting the group readings at the two cuts uses the measured flight. The exercise tests what can be deduced once those readings have been delivered.

For funding (4,6,3), launch at 7, the early pages put 7's relative origin strictly between −24/5 and −6/5. The 5-group's reading at 5's third receipt was 6, while the 7-group counted 15 at 7's fourth. Every permitted origin puts 5's receipt first. The paid flight confirmed their order at transfers 22 and 82.

Across the new regional flights, 11 later pairwise orders were determined, all correctly, and 25 remained undetermined. On 12 of the 25 qualifying flights there was no cross-home pair left beyond the early comparison. Across the earlier regional flights the counts were 15 correct and 17 undetermined. On the B preparation both later comparisons remained undetermined. The complete spheres produced 545 correct, 76 incorrect and 185 undetermined comparisons after a consistent early fit. On 65 trials the common scale already failed on the early pages. These are comparisons extracted from repeated flights. This [follow-up protocol](ORDER_PLAN.md) was registered after the full eight-receipt compatibility counts were known. [Order decoder](order.py)

## What do the later receipts change?

The gravity team challenged the comparison with longer books at 0 and 16. On the original 5/7 panel, 17 of 22 eligible flights had extra receipts. All eight initial readings fit 6/5 on every flight, but only 20 of the 22 complete comparisons did. In the new panel 21 of 25 had extra receipts, and 19 of 25 fit 6/5 through the last receipt. Equal scales fit 23 of these 25 complete comparisons.

The exact intersection of allowed conversions for the **complete new** books is **27/28 < k < 1**. The complete (5,6,1) flight from 7 sets the lower endpoint. The complete (4,6,3) flight from 7 sets the upper endpoint. In the earlier panel, (5,3,4) launched at 52 already requires **k > 1** on the first eight receipts. Thus no positive constant relates these two grouped counters on both sets of histories, even with a fresh relative origin allowed for every launch. This is a restriction on this particular pair of readings and their conversion to dates in a shared reconstruction. It leaves room for an independently running clock or a varying relation between local proper time and reconstructed dates. [Gravity team's comparison](https://github.com/FloatingPragma/observer-patch-holography/commit/148f4918d1) · [Registered full-history test](LATER_PLAN.md) · [Complete-book verifier](later.py)
