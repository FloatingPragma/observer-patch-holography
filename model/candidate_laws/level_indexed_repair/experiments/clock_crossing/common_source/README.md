# Which clock and source readings can one receiver predict?

**Level-indexed repair v0.1 · Complete Level 0 · 1, 2a and 2b.** The final law remains open. On two fresh openings observer 3 predicted how many units its neighbours would spend. Their own books confirmed the amounts in two successive windows. The previous and current receipt identify a full turn while at least one neighbour keeps paying on every visit. This guarantee fails when supply thins.

The [local calculation](PROOF.md) uses three calibrations and no external dates. The [interval proof](INTERVALS.md) gives error bounds with separated grants. The [clock calibration](PHASE.md) identifies every positive table of prices on two successive receipt slots that passes the turn comparison. A [pair of distant sources](ORDER.md) tests what the order of receipts adds to the response.

The [test without a steady payer](returns/README.md) recovers missed intervals by comparing several books. It also checks [whether a work cost can date individual replies](returns/RULER.md) when the order of receipt changes.

The [combined purchase](survey/README.md) identifies every working link from one turn count per station. The [ten-reader test](survey/RING.md) bounds the timing uncertainty needed to explain the returns by direct travel in a flat space.

The [opposed grants](circulation/README.md) reverse the order of two receipts while 36 ordinary histories stay unchanged. The [fourteen-reader test](survey/RANK.md) distinguishes exact clock conversions from a detector that reports distance bands.

The [last doors](phase/README.md) recover one worker’s incoming counts on complete Levels 0 and 1 while its own book is withheld. On bounded Level 202 [one additional reading at 21](phase/HIDDEN.md) separates six hidden counter changes on two registered panels. The [clock comparison](phase/PRICES.md) gives the conditions for converting three observers’ return ratios into relative prices.

## 2a · What 3 can measure without a later grant

On placement 1, station 3 is at home 1, lane 1. Its doors lead to 6, 12 and 0, on lane 0 at homes 3, 6 and 0. Begin with one resident per worker. Give the listed stations an extra supply once. Let the law settle the entire sphere. Use the actual ordered issues and receipts on 3's book. Measure turns there by issues on door zero. A credit counts an incoming payment. At any worker the number spent means issues less receipts.

Use three openings, supplying 3, 0 and 12 in turn. Start at the 257th local door-zero issue. The shortest repeating words among the next 16,000 blocks had 5,492, 86 and 3,278 blocks respectively. Each predicted the next 1,000. Their counts give the same sixteen local responses as the earlier purchase experiments. The receiver knows the calibration locations. It uses no source book, amounts, initial hands or contacts beyond its own. The full graph was used to design the experiments. The [local plan](LOCAL_PLAN.md) gave the numerical targets before these releases.

At 3, compare incoming counts per turn with the predictions for all seven nonempty sets of supplied neighbours. Each has a distinct triple. Their sum is always three by balance. Even the largest counts alone locate the supplied neighbours on these preparations. The stronger check is the predicted net cost at each supplied neighbour, withheld from the fit.

| Fresh opening | Receipts at 3 from 6, 12, 0 | Turns at 3 | Supplied stations found | Turns at each supplied station | Predicted and measured cost, in listed order |
|---|---|---:|---|---:|---|
| 63438 | 4,322, 7,400, 7,400 | 6,374 | 0 and 12 | 7,400 | 5,832 and 6,480 |
| 63439 | 5,276, 2,198, 2,360 | 3,278 | 6 | 5,276 | 6,480 |

Each buyer read two windows, starting with receipt 257 from 3 and counting the indicated number of turns at 3 by receipts from that station. Both windows gave the table. The other five identifications reuse the [first openings](AUTONOMOUS.md). In particular 6 and 12 alone produced the same total at 3 with the first two counts exchanged. With both supplied, 3 made 6,556 turns per 7,474 turns at each buyer. Adding the two single rates would give more than one turn per buyer turn. Holding turns fixed changes the spending at each buyer. The linear response to fixed net inputs survives.

## 1 · What recurrence predicts and what it misses

The harmonic response predicts a whole number of turns per worker for one repeating period. On each of ten single-deposit openings count two consecutive periods at every receiving end of the 108 directed working links. Start at payment 257 from that payer. All 1,080 comparisons repeated the exact order of issues and receipts, matched the predicted counts and repeated the carried masks. The proof covers issue doors and receipt slots. It does not require the masks or separate copied pages to repeat.

The first equalities of cumulative issue counts up to the predicted displacement occurred after 44, 70, 38, 30, 43, 43, 43, 43, 28 and 40 supplied turns in seed order 63430 to 63439. These indices check the law. Each receiver uses only its own marks. Starting instead with the first receipt, just 12 comparisons repeated the order, one repeated the full bytes and 268 matched both sets of counts. The comparisons share openings and contacts. They give exact finite checks, not independent samples of a population.

## 2b · Clock comparisons

**Previous payer.** At each receiver a nonincrease in the priority slot marks a new group when at least one common payer is present in every group. The [two-slot rule](slots.py) reads only those slots. The test compares it with group boundaries read separately from issues and with each continuously supplied payer's marks. Across 45 directed comparisons, all 1,135,044 marks covered by the initial supply agreed. The comparisons can overlap. At 3, even the best fixed prices on the six contact operations miss the supplied turn count by at least 23.5% in relative error on one of the seven sets. This comparison of price rules was made after collecting the books.

Outside that guaranteed window all 45 comparisons eventually missed a group. At 9 on 63430, credit 105,817 belonged to group 58,617 by intervening issues. The slot rule read 58,616. On 40 comparisons the later marks of the initially supplied payer also departed from the prediction.

**Separated grants.** In the [earlier test](PLAN.md) we funded 6 one unit at a time after a stock-four opening. Its neighbours 9, 21 and 3 used separate local calibrations on 63427. Each withheld grants at 6. On 63428 and 63429 each saw 15,828 payments from 6. The shortest periods in gaps and in payer blocks both equalled 5,276 marks. Across every available interval of that width the gaps were 9,525, 8,685 and 9,834 credits respectively. All shorter and longer intervals passed the [credit and current bounds](INTERVALS.md).

At each receiver stop on the first mark at least 4,096 credits after the first. Predict the other two gaps with the source ordinal hidden. All twelve fell inside their bands and outside the band for the other receiver. For example, 4,096 at 9 on 63428 predicted 3,712 to 3,756 at 21 and 4,204 to 4,253 at 3. They read 3,736 and 4,230. The bulk controls preserved total counts and happened to pass the scalar bounds. All six lost exact repetition over the full record. Five lost local balance at some cuts.

**Limits.** Supply, training locations, priority and the contact rule belong to the preparation. Whole turns agree on the specified windows. Phase spacing inside a group remains conventional. No independent clock in motion, light-return metric, physical stress, particle or rest energy follows from these counts.

## Reproduction

Run here with assertions enabled. These commands need only the Python standard library.

```sh
python3 -IBS verify.py
python3 -IBS period.py
python3 -IBS local.py
python3 -IBS slots.py
python3 -IBS order.py
python3 -IBS phase.py
```

For native replay use the [law environment](../../../README.md) with its C compiler and Python dependencies. Run `python3 -IB acquire.py`, `python3 -IB opening.py` and `python3 -IB sequence.py` here. They settle in both work orders and compare canonical uncompressed JSON byte for byte. The archives retain the station addresses, rosters, opening parameters, fingerprints and all working payment bytes. The readers pin the SHA-256 digests of the canonical JSON in [audit.py](audit.py), [period.py](period.py), [order.py](order.py) and [phase.py](phase.py). The [checks](../../../test_common_source.py) include a changed payload, a broken continuation and a direct check of the current bound.
