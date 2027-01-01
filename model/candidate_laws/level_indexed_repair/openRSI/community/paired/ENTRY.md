# The first safe forecast with unknown starting doors

**2a and 2b · [Executable forecast](forecast.py) · [Exhaustive reader](entry.py) · [Opening control](../../../experiments/tidal_shape/reply_area/three/START.md)**

**One earlier receipt suffices.** On either [placement](README.md), allow arbitrary first doors on the eleven workers downstream of the marked neighbour. Let X finish **157 receipt and issue pairs**. Use the payer bits of pairs 2 through 157 in the original 156-bit dictionary. The result gives the number of intervening X pairs before X next pays Y and all 216 signed pairs at Y starting with receipt of that payment. The same rule works after every subsequent pair given enough continued input.

The [earlier sufficient bound of 185](../../../experiments/tidal_shape/reply_area/three/START.md#why-29-earlier-pairs-suffice) waited for a rooted clearance. The sharp result here uses the replies to X's own first 156 issues. At issue 156 even the full signed book can leave the first Y reply ambiguous.

Each trip admits a unit to X from position 1 with one resident per worker. Follow the unit until it leaves the eleven workers. Admit the next unit only after that clearance. It suffices that the eleven signed journals agree with this separated replay over the required interval. The rest of the feeder may be busy. The continuation condition cannot be inferred from X's balance or from a dictionary hit alone.

## The first receipt has no preceding issue

X pays the marked neighbour outside the eleven, position 2 or Y at position 3. A payment outside ends the trip. A payment to either branch starts an excursion that ends by returning to X or leaving the eleven. In the latter case X next hears from the marked neighbour. In the former it hears from the branch just funded. Thus each X issue determines the next receipt bit through the branch return.

Between two payments from X into a branch its doors cannot change after its excursion ends. Compute each branch's excursions separately. Then interleave their answers in X's issue order. This works at any X pair boundary, even on return within a trip, since there is only one moving unit.

## Finite certificate

On each chart take all three choices of X's first door, all $3^3$ lists of first doors on positions $(2,4,5)$ and all $3^7$ on $(3,6,7,8,9,10,11)$. This exhausts $177\,147$ cases. The first 156 issues span 52 complete turns. Interleave 52 replies from each branch and 52 ones from the outside door. These are the bits at receipts 2 through 157.

Issue 157 uses X's first door again. If it pays Y, the next payment to Y after it begins excursion 54 at Y. Otherwise the next payment starts excursion 53. Concatenate Y's entries from that excursion onward, keeping 216 receipt and issue pairs. X's three-door order gives the intervening pair count.

[The replay](entry.py) checks that count and every Y entry against the [original dictionary](../../../experiments/tidal_shape/reply_area/three/future.py). The generated keys exhaust its 27,048 entries per placement. The older reader's lag includes the receipt paired with the payment. The command here counts just the intervening pairs and returns one less.

For comparison, the reader follows every opening to the first downstream clearance with no mutual last issues. This takes at most 21 X issues on Level 2 and 22 on bounded 202. Those bounds concern when the entire pattern is rooted. Only the first bit has to be omitted for the signed forecast.

## Why 156 can fail

These are numbered first issue doors in the branch orders above. Admit the first unit from position 1.

| Placement | First X door | Position 2 branch | Y branch alternatives | First Y reply doors at the next crossing after issue 156 |
|---|---:|---|---|---|
| Level 2 | 0 | 000 | 0122121 or 0212012 | 0 or 2 |
| Bounded 202 | 2 | 000 | 0002002 or 0222102 | 1 or 0 |

The first 155 excursion answers agree within each pair. Each zero identifies the returning branch by the preceding issue. Together with the common opening receipt this fixes all 156 payers and payees at X. By X's next payment to Y, Y has completed 52 excursions. The two possible replies at excursion 53 differ.

## Direct comparisons

On the [two Level 2 openings at seed 1492](../../../experiments/tidal_shape/reply_area/three/START.md#a-wrong-prediction-with-an-empty-queue), X's 157th receipt distinguishes the histories. The prediction gives one intervening pair at 38. Payment 53 from 38 to 33 occurs at issue 159. The forecast at 33 begins with a payment to 96 on the original opening and to 0 on the altered one. Both 216-pair words agree with the native books.

Of the 64 archived two-worker feeder releases, 60 pass the eleven-book separation check. At X issue 156, 18 of these lack a key and two give a wrong forecast. From issues 157 through 795 inclusive, **38,340 of 38,340** overlapping forecasts agree. Four releases failed the separation premise. The [earlier overlap controls](../../../experiments/tidal_shape/reply_area/three/FUTURE.md) still apply.

Run `python3 -IBS entry.py`. The [forecast command](README.md#an-executable-example) accepts a word of length 157 for this protocol. It discards the initial bit and returns only the signed forecast. Input of length 156 retains the original rooted-cycle contract, including conditional frequencies. The present proof gives no sampling weights for the twelve-worker comparison, no duration per receipt and no propagation speed.
