# A question that measures which door turned

D can separate the [two launches](EXCHANGE.md) by paying for a
return. Changing the door independently of the sign shows what
the return measures. These are prepared Level 202 experiments on
level-indexed repair v0.1. The final law remains open.

## 2a · The fourth receipt

Set T = 32676958 and D = 32676953 as the two clock readers.
D first receives from P and Q in either order. It pays P and Q.
At this fourth entry give D two further units. Their price is zero.
D's payments and receipts agree from the start through clearance.
The credit of T carried to D gives a different answer on receipt four.

| Original release | Credits of T reaching D | R's next entry after receipt two |
| --- | --- | --- |
| Twice at X | 0, 0, 1, **1**, 2 | Issue |
| At X and B | 0, 0, 1, **2**, 2 | Receipt |

T hears D's credits 2, 3 and 4 in both cases. R = 32676943
reads its ordinary book without a clock assignment. D can decide
on a positive receipt in each case. Giving D the same two units
after clearance gives the same distinction.

After clearance try a single grant at any one of the ten stations
within two contacts. Every payment word in this region agrees
between the two releases. The credit series also agree for all
21 permitted reader pairs, reconstructed separately. The ten
choices at three sites and both priorities give 1,260 comparisons.
Thus two units are sufficient and necessary for a single batch
after clearance with these choices of sites and readers.

## 2b · What survives moving a grant?

Five local prefixes give a shared reading from the common start.
Take the first issues of K to P, V to Q, P and Q to D, including
earlier entries at those senders, and D's first two receipts.
Add the payee's price on receipt and subtract it on issue. Within
two contacts the only changes are −1 at P, −1 at Q and +1 at V,
modulo three. The complete directed history of D's second receipt
gives the same changes there. That history contains 14 payments
for the double launch and 12 for the split. At D's fourth receipt
with the probe the respective counts are 41 and 60. These counts
audit the comparison. They are unavailable as elapsed time.

Now leave B empty and U occupied. Remove the isolated copy. Fund X
once to pay along X, K, X, U, B. As soon as B hears U, fund X again.
Give B one unit either before the first X grant or together with
the second. The last two grants in order have prices totalling
−1 or +1 respectively. The earlier grant differs in price too.
Both full programmes cost two X grants and one B grant, worth −1.

Until B hears U it holds at most one unit and cannot pay. The
receipt changes the same local word and clock reports in either
case. Before B can issue, both programmes have the same holdings,
ready doors, payment words and credit reports. By induction the
next payment and its reports still agree under any common further
grants and service choices that ignore B's private funding history.
B records its grant at version zero or one. That is the only
difference in the acquired books. The 18 comparisons include both
probes and the unprobed runs. D hears 1 on receipt four with
either probe. Delay B's grant until X next pays V and B misses
its opportunity. In all six controls D pays before receipt two.

## 1 and 2b · Change the sign independently

Start again with one resident at U and none at B. A grant at U
pays B and turns U towards W. A grant at B leaves U facing B.
Both preparations cost one unit worth zero. Keep every other
ready door and every donor installed. The [route check](cross_check.py)
follows two simultaneous grants for 15 payments apiece. One donor
is 32674520. Choose the other from 32674810, 32674412 and 32674410
for prices zero, +1 and −1 respectively.

For **all three signs** D hears 1 on receipt four if U paid B
and 2 if B was filled directly. R gives the corresponding reading
in the table. The two histories grow from 31 to 58 payments and
from 30 to 77 respectively. At a fixed door all payment words
within five contacts agree across signs and so do the reconstructed
credit series for the 21 nearby reader pairs.

At the catch the common change is +1 at 32676935, P, V and X and
−1 at Q, totalling zero modulo three. The entire extra sign remains
at the chosen donor. Only the two donors and their junction
J = 32674415 have different payment books between the two nonzero
launches. J sees the sender. Its next payment goes through the
same door either way, with no report of that distinction reaching
these readers. [Letting J pay back both donors](RELAY.md) changes
what D can read.

## Reproduce

The [first design](ECHO_PLAN.md) and [independent crossing](CROSS_PLAN.md)
use the same three mountings and two priorities on collars of width
four and seven. The crossing compares 36 releases without a probe,
36 with the local trigger and 36 after clearance. These are finite
comparisons on prepared guides. The credit counts carry no proper
time calibration.

Run `python -IBS echo_check.py` and `python -IBS cross_check.py`
for the [first replay](echo_check.py) and [second replay](cross_check.py).
With the native dependencies run `python -IB echo.py` and
`python -IB cross.py` to compare [both](echo.json.gz)
[archives](cross.json.gz) at each width.
