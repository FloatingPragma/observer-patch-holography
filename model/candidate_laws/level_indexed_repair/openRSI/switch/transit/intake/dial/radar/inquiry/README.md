# Can 131 tell when a payment will return?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1477 · q97.** Observer 131 can ask a question by paying one extra unit. Its own journal distinguishes two replies arriving together from a payment issued between them. Two otherwise successful assignments of dates give identical pulse histories where its dial shows different sectors. The missing information can sometimes reach 131 through a different observer.

[Signed records](questions.json.gz) · [New early grants](warning.json.gz) · [Clock bounds](PRICE.md) · [Two trips and buyer 44](DISPATCHES.md) · [Replay](check.py) · [Previous ambiguity](../BALANCE.md#can-131-read-the-ratio-from-its-own-journal)

## A question and a reply

Begin at opening B after observer 18's receipt 57. Give 14 units each to 0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50 and 71. Move one unit from 46 to 14. Add two at 135 and one at the chosen buyer, 27 or 31. Run the same preparations without an inquiry, then separately grant a unit to 131 at the close of its intake at credit 117 or 121. Credit 107 falls inside an intake and cannot trigger this operation on the pair. These are laboratory interventions.

Count signed entries from the cut and credits over the observer’s whole book. Call the $i$th receipt at 131 from 170 $A_i$ and the $j$th at 170 from 135 $B_j$. A direct reply from 170 is the first receipt from that neighbour whose delivered 170 credit, checked in 170's journal, already covers the specified 131 credit. Coverage can come through a relay. We check the direct issue separately.

| Preparation | Reply to credit | 131 receives it with buyer 27 | With buyer 31 | Mark from 170 | 131 credit seen there |
|---|---:|---:|---:|---:|---:|
| No inquiry | 121 | 124 | 124 | 103 | 123 |
| Extra at 117 | 117 | 121 | 121 | 100 | 119 |
| Extra at 121 | 121 | 123 | 124 | 103 | 122 |

The equal-return forecast failed on the last line. In those two runs 131 agrees through signed entry 199. After receiving $A_{28}$ at 121 it pays 96 and 168, hears from 96 at 122 and pays 170. That last issue matches 170's entry 173 by directed ordinal. The next entry there returns the payment. At 131 the next three entries are

| Buyer | Entry 200 | 201 | 202 |
|---|---|---|---|
| 27 | receive 170 | pay 96 | receive 168 |
| 31 | receive 168 | receive 170 | pay 96 |

[Service order](../../../../../../../SPEC.md#opening-and-service) makes consecutive receipts a single intake here. An occupied receiver with a new unit must issue on its next visit before taking further receipts. Reversing only 131's priority makes both returns arrive at 123. With buyer 31 the two receipts still come together. A count of intervening receipts alone would miss that difference.

## What an account of the clocks must explain

Write $N(e)$ for the number of signed entries at 135 that reach event $e$ through local order and matched payments. Reconstruct it when comparing journals. For the early inquiry, the two runs have the **same entire signed book at 135**, the same $N$ on all 33 A and 39 B pulses, and the same signed entries at 131 through 199. The delivered marks from 170 agree through 122. Yet 131 reads

| Buyer | $A_{27}$ | $A_{28}$ | $A_{29}$ | Ratio of last gap to first | Sector at $A_{29}$ |
|---|---:|---:|---:|---:|---:|
| 27 | 117 | 121 | 123 | 2/4 | 0 |
| 31 | 117 | 121 | 124 | 3/4 | 1 |

The sector is the [supplied dial](../../../../../../../SPEC.md#observer-notebooks-and-agreement), credit modulo three. Any deterministic clock driven only by these two sequences of pulse dates with common rates, relative alignment, initial memory and a common function of 135's prefix must give the same output on both. Changing a common origin or keeping extra turns in that memory cannot supply the missing input. A randomized guess with identical input succeeds at most half the time on the equally weighted pair. A clock receiving other information can behave differently. This test concerns a recorded sector, with no conversion to proper time.

Conversely on the quiet pair $N(A_{28})$ is 194 versus 196 while all three local credits agree. The [price test](PRICE.md) shows why giving a single value to those two prefixes can also fail on other preparations.

## How far does the comparison transfer?

On all twelve choices of one buyer, grant 131 one unit when the intake containing $A_{28}$ closes. The forecast from 27 and 31 was a return at 123 for $N=194$ and 124 for $N=196$. It passed nine of the other ten. Buyer 71 had 194 and returned at 124. Only 31, 50 and 71 had 168 and 170 together. The same three stayed together with reversed priority, when all twelve replies came at 123.

A local test suggested by those twelve cases guesses $N(A_{28})\ge196$ when the mark from 170 at that pulse is 101 and 168 joins the first covering reply's intake. It passes both priority orders on those buyers. Freeze it and choose **two** extra buyers instead, all 78 unordered pairs including repeats, ordinary priority. It passes 60. All 18 misses guess too low. This is a retrospective inference about the earlier prefix.

### A forecast that precedes the reply

Move the extra grant to the close of the intake containing credit 117. With 168 as reporter, 131 sees mark 86 at 122 with buyer 27 and 87 with buyer 31. Predict $A_{29}$ at 124 for a mark of at least 87, otherwise at 123. There are exactly 28 such receipts by 122 in all 90 settings. The forecast passes the other ten single buyers and **42 of 78 pairs**. On the pairs, mark 87 alone precedes 36 returns at 123 and 15 at 124. Even using the entire signed prefix and every delivered 168 mark through credit 122 leaves two answers in five of the 49 groups across these settings.

For **0 and 0** versus **0 and 12**, the signed prefixes reaching 131 by 122 at 131, 96, 168, 170 and 135 agree. All four peers' reconstructed post-cut credit advances agree at each of 131's 99 receipts so far. The next receipt from 170 is at **124 versus 123**. A different peer can tell these histories apart earlier.

| Reporter | First difference on 131's clock | Two advances since cut | Evidence |
|---|---:|---:|---|
| 3 | 56 | 44 and 43 | Order projection only. Both registers occupy the odd lane |
| 18 | 58 | 25 and 22 | [Delivered marks](peer18.json.gz) 82 and 79 |
| 0 | 58 | 58 and 55 | [Delivered marks](peer0.json.gz) 207 and 204 |

For each receipt, follow signed predecessors and take the count of receipts in each reached prefix, zero if none. Propagation by maxima gives exactly that reporter's positive progress beyond its cut credit. No even reporter distinguishes the pair this way through 57. The [two-register apparatus](../../../../../../../experiments/collective_current/two_remaining/nearby.py) requires opposite lanes. The two permitted forecasts at 58 were made from the order before re-registering, then checked directly. All 8,910 projected advances for each of 18, 0 and 168 match its own registration. This is an earliest distinction for **post-cut credit progress** on the pair. Other readings may differ earlier.

The 90 traces from 0 are all distinct. A lookup would simply identify the runs. A useful clock still has to predict an unseen return or independent phase from a common rule. The result gives the comparison that distinguishes these preparations. It supplies neither a length nor a gravitational response.

## Reproduction

Run `python3 -IBS check.py` here for the archive and the [bounds](PRICE.md). For acquisition use the model environment with NumPy and the native kernel, then run `python -IB acquire.py` and `python -IB forecast_acquire.py`. The first file includes the two late settings repeated in the twelve-buyer panel. The second repeats the two early settings. Counts are settings, including these overlaps. Each acquisition compares both service traversals and checks signed words across reporter choices. The pair registers are separate runs. No simultaneous access to all reports is assumed. Neither replay uses a service index as a clock.
