# Recovering a pulse sequence from paid comparisons

On **level-indexed repair v0.1**, two payers can recover the complete
arrival order at a target for all 660 tested preparations when a
reference reply comes late. When it comes early they see only 297
different paired records. A third receiver can supply the missing
information in three bits. The final law remains open.

This extends the [pulse dates](../../particle_identification/photon/charged_target/pulse_dates/README.md)
on the bounded Level 202 chart. The target pays after each arrival.
We ask which readings survive when the target's own book is withheld.
No particle identity or proper duration follows.

## 2a · A single observer predicts the end of one exposure

A = 32676979 and B = 32676891 pay T = 32676884. T pays cyclically
to A, W = 32676887 and B, starting at an unknown one of these three.
A first payment from A finishes a flight from 1940. Then B makes 13
reference payments to T. Three selected ones are each followed by an
extra payment from A. Keep the two other doors in every turn.
Read each contact with T as an issue or receipt in local order.

On the [four prepared sequences](PLAN.md) and three starting doors,
B's first twelve directions identify all twelve combinations.
Eleven leave a tie. The remaining directions at B and the A and W
contacts with T match the predictions. In nine cases a paid path
places B's twelfth contact before T receives the fourth A payment.
For the other three this is classification of a record. Starting
with a direct payment from A reproduces all twelve local results.
So these readings alone cannot identify the long flight.

Holding all T payments to the end erases the timing distinction at
B for each starting door. Allowing payout j to wait until arrival
j+1 leaves 26 ambiguous pairs at B alone and three at A and B
together. For a given recipient, the number of its issues before
that payout lies between its cumulative totals at j and j+1.
Both endpoints are attainable. Choosing these delays independently
preserves the payout order, including ties. Each direction word
is fixed by the totals and these counts. This makes the overlap
test in [the decoder](decoder.py) exact for this service bound.

All three [paired ambiguities](PAGE_PLAN.md) occurred. On the marked
replicas a payment from H = 32676894 before B's third reference
lets W read T's dated page. T's credit of 4 or 5 separates the two
choices in each pair. The six marked trials check the authors too.
The tag and the service bound are part of the apparatus.

## 2b · All 220 triples and three starting doors

Return to prompt T service. Choose three distinct turns from 1 to 12.
Keep all 660 combinations. The [first comparison](COMPARISON.md)
uses H and W in the law's two clock slots. Each turn B pays H, a
second neighbour and T in that order. H makes a full turn starting
with a reply to B. It does this either before B pays T or after T
answers that payment but before the next pulse. These are the early
and late settings. B sees the setting on each turn from its own
book. W records the latest H credit delivered on each T receipt.

| H late on | Distinct B books | Distinct A and B pairs | Recovered with W available | Largest number of answers needed from W by this decoder |
|---|---:|---:|---:|---:|
| No turns | 90 | 297 | 660 | 3 |
| Every turn | 297 | 660 | 660 | 0 |
| Odd turns | 170 | 444 | 660 | 3 |
| Even turns | 185 | 472 | 660 | 3 |

Here B retains the H and T directions, A its T directions. The
[transfer predictions](TRANSFER.md) preceded the larger late and
mixed exposures. The earlier twelve late controls recur unchanged.
An early-only rule changes its report on six of those controls.
It rejects three and silently gives the wrong answer on three.
The corrected comparisons below use the order at B.

### Which payer came first?

The numbers of returns to A and B identify the starting door. At
each payout n to A, A's issues give the cumulative A count S(n).
At each payout to B, subtract B's issues from n. Also S(0) = 0,
S(1) = 1 and S(17) = 4. At an interior missing position n, T pays
W and then B. If S(n+1)−S(n−1) is zero or two, the order is fixed.
Otherwise one A and one B arrived in an unknown order. The B
payment in dispute is number k = n−S(n−1).

* If H answers late on turn k, B sees a T receipt between its
  payment to T and H's reply exactly when A came first. If B came
  first, T paid W and H replied before the A payment.
* If H answers early, ask whether W's receipt at payout n reports
  at least k from H. It does exactly when B came first. An earlier
  delayed report is always below k.

The disputed pairs are disjoint and each consumes one of the
three further A payments. Hence at most three yes or no answers
suffice for any turn-by-turn choice under this service condition.
The table tests four schedules. These are comparisons of existing
records. The question indices are available to the analyst.
No three-bit transmission protocol is assumed.

### Three fixed bits without questions

For either constant schedule W can instead return three parities.
For its receipt i, starting at zero, with reported credit h, take
the residue of 3i−h modulo four. Supply the parities of the numbers
of residues 0, 1, 2. A and B know the total number of W receipts
by subtraction, giving the fourth parity.

Let f be the first payout to W, and δ be zero for early and one
for late. At n = f+3i the reference count is h+δ, except that
zero references always give h = 0. Thus S(n) is congruent to
3i−h+f−δ modulo four. Values 1 through 4 are distinct. For late
replies with f = 1 move the first contribution from class 4 to 1.
For each successive A pulse these parities give the parity of the
number of W receipts at or after the pulse. At most one W receipt
can straddle that pulse, so its side is determined. The
[original reader](completion.py) and [corrected reader](transfer.py)
agree on the early data. The corrected reader also recovers the
late data without access to T.

On the early data, 126 paired records have a single explanation,
111 have two, 42 have four and 18 have eight. A fixed report of
fewer than three bits cannot resolve eight alternatives. This
bound concerns the specified records on the early schedule only.

## 1 · What was run

[Acquisition](acquire.py) checks the first 5,162 payments against
the original flight through A to T. A and B have nine and 39
supplementary grants. On the clock comparison H gets 26 to fund its
other two doors on each turn. The laboratory selects grants, holds
other service and chooses when to release each turn. The law chooses
the payees, carries the pages and updates the books. Saved books
begin just after the first arrival and end at the comparison cut.
Release all remaining work, check settlement and verify the saved
prefixes. Two collar widths agree. This is a mounted experiment on
replicas of a bounded patch. The service choices and the first
arrival are supplied. A turn index has no conversion to seconds.

From this directory the first three commands read the saved books
with the standard library. The last three repeat both collars using
NumPy and the native compiler and compare the uncompressed data.

```sh
python3 -IBS read.py
python3 -IBS completion.py
python3 -IBS transfer.py
python3 -IB acquire.py
python3 -IB acquire.py --clocks
python3 -IB acquire.py --transfer
```
