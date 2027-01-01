# Who asks first changes what the clocks can detect

**2a and 2b · OPH-09 and OPH-15 · OW-26 calibration.** On the
[continuing four-home experiment](ROUNDS.md), the entropy of 33
and 7 changes at fixed work volume. Every return interval initiated
at 0, even with the responder's wait attached, has the same joint
distribution under the change. Yet a single question initiated at
7 detects it. This distinction survives across rounds.

[Signed banks](rounds.json.gz) · [Programs and entropy proof](ROUNDS.md)
· [Clock replay](reverse_clock.py)

## Which intervals?

Use the same 54 recurrent openings on the reversed Level 2 aperture,
seed 2026. End a round on 0's ninth issue and on the issue following
each leaf's third receipt. For every issue to a neighbour, count up
to and including the next receipt from that neighbour. The neighbour
checks that its first issue back after receiving the ticket has
the same ordinal. One reply can close several such questions.
This convention measures a causal interval with local service.
It requires no assumption of a reflected light pulse.

Record the number of further receipts at each endpoint, from the
question through the answer at the sender, and from receiving it
through issuing the reply at the responder. Also keep the numbers
of signed entries over both intervals, always excluding the start.
Every reply arrives by the end of the next round. The [replay](reverse_clock.py)
checks all 54 × 6 × 6 adjacent program pairs by joining recorded
rounds at the proved repeatable cuts. These are 1,944 allowed
pairs derived from 54 continuous runs. They are not independent
trials. The comparison checks 17,496 questions from 0 and 7,776
from leaves.

## One observer's full return list misses the change

Use uniform opening weights and the [four probability changes](ROUNDS.md#a-change-invisible-in-every-path-count)
of size $t$. At opening 0000 interchange the two late programs
buying at 33 and 7. At 0222 interchange the two early ones. For
each interchange, replace just one program in either position
of any adjacent pair. The ordered list of all nine four-number
readings for the issues from 0 is **identical**. This holds even
with the door and issue position retained. Coupling the two
probability laws by just these substitutions therefore preserves
the entire sequence of those lists for any run length. The identity
concerns intervals. The incoming ticket labels and the starting
dates of the questions can distinguish the programs.

## Ask from 7 instead

Take only the **first** issue from 7 to 0 each round. The reply
always costs 7 one further receipt. Have 0 report how many further
receipts it recorded before issuing that reply. The probabilities are

| Further receipts at 0 | Fair program pairs | Probability after the change |
|---:|---:|---:|
| 0 | 798 | $798/1944-t$ |
| 1 | 852 | $852/1944+t$ |
| 2 | 294 | $294/1944$ |

For each pair with signed changes $x,y$ in the two positions
(in units of $t$), its probability is
$1/1944+(x+y)t/6+54xy t^2$. The signed linear counts are
$-6,+6,0$ and the quadratic counts all vanish. Pool **all**
replies from each leaf instead of selecting its first, and both
coefficients vanish for each four-number reading separately.
Thus the phase of the question matters.

Write $P_1$ for the middle probability. By the [finite entropy
identity](ROUNDS.md#the-ceiling-at-every-length), at the fair
point on this variation the inside entropy rate obeys

$$ dH(33,7) = (\ln 2)\,dP_1 $$

in nats per round. The probability model supplies the variation.
This gives a second way to read its entropy slope from timed
contacts, independent of the eighth-issue decoder. Identifying
that slope with a change of boundary area at fixed proper volume
still needs a physical calibration.

## A clock check on one actual continuation

In the bank starting at 0220 take 33 late followed by 7 early.
These rounds are consecutive in the archive. Number entries from
one at the start of the late round and continue into the next.
The matched tickets give this chain, with local intervals between
the arrows,

$$
 33[5]\to0[3]\; <\;0[8]\to33[6]\; <\;33[11]\to0[15].
$$

The first leg uses 33's second issue to 0 in this round. At 33
entries 5 and 6 enclose the span at 0 from receipt 2 to 4.
At 0 entries 8 and 15 enclose the span at 33 from receipt 2 to 4.
Each enclosing issue occurs after its sender's latest receipt.
In any strictly increasing comparison on these events, with
$D_u(i,j)$ the duration between **receipts** at $u$,

$$
 D_{33}(1,2)>D_0(2,4),\qquad D_0(4,5)>D_{33}(2,4).
$$

The product of the two within-observer longest-to-shortest
receipt-gap ratios therefore exceeds four. There are 27 such
leaf and program-pair comparisons on the menu. Counting all signed
entries at a constant price per observer also fails on this example.
One gap at 33 surrounds five at 0, then seven at 0 surround five at
33. Neither test needs synchronized origins or a specified speed.

Thus the entropy change preserves a large set of clock observations
as well as the work volume $1/18$. It changes another accessible
timing comparison. The observations do not by themselves fix a
proper volume or a gravitational response.

Run `python3 -IBS reverse_clock.py` from this directory.
