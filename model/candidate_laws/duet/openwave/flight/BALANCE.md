# How much work is still to be paid?

**In 128 free releases from 0 and 13, the prices recorded through
the meeting and an independent calibration at 0–6 give the exact
remaining payment total every time.** Observers recorded 265 units
causally after the meeting across 79 releases. A second reader using
the phase detector reaches the same result at ideal resolution, with
poor accuracy on sampled tags.

[Duet](../../SPEC.md) · [Free preparation](FREE.md) ·
[Observer lists](journal.py) · [Records](journal.json.gz) ·
[Calculation](balance.py) · [Results](balance.json) · [Proof](Balance.lean)

## 2b · Which payments belong together?

On a complete L0 sphere, put one sign at 0 and its opposite at 13,
give all 20 homes 17 half units and start the edges blank. Use the
same hands and questions as in [the travelling comparison](FREE.md).
The meeting is the strict contact at which both signs disappear.
At every approved pentagon repair one home receives the released
work. Each participant can see the credit on that question.

Match the preceding local records of **every** participant on
each shared question, including failed attempts. Count ready
replies on each home's own list. Sum each payment only once.

| Relation to the meeting | Releases with positive total | Work, whole units |
| --- | ---: | ---: |
| Causal past | 95 | 699 |
| No agreed order | 0 | 0 |
| Causal future | 79 | 265 |

An opening may contribute to several rows. The target is the sum
**outside the causal past**, including any payments incomparable
with the meeting. In a [separate control](ORDER.md), home 7 receives
five units at tick three. The same 20 local lists permit either
execution order relative to the meeting. Counting those units as
a signal caused by cancellation would be wrong.

The comparison uses delivered records at settlement. Withhold the
amounts outside the past. Only the agreed predecessors and the meeting
itself are inputs to the price prediction. A receiver need not yet
have received every predecessor's report at its meeting tick.

## 1 · Predict from a single set of bills

Track the sign from 0, moving to the next holder after each exchange.
Take the following readings.

* $r_{\rm in}$ and $r_{\rm out}$ are its opening reserve and the
  reserve at the single that receives its hand at cancellation.
  $B$ is the net change on its nonmoving questions. All three are in halves.
* $W$ is the sum of **both homes'** debits on the partner's odd moves
  from 13 through its last move before the meeting, in whole units.
  A refund is negative. The meeting itself is excluded.
* $P$ is the total face credit in the meeting's causal past, in whole units.

Two other inputs are fixed in advance. The [active comparison at
0–6](../PAIR_ENERGY.md) gives a pair release $D=2$ against a matched
odd move. The [six-path certificate](RESIDUE.md) gives the final
squared edge sum $F=5$ for this opening whenever the faces settle.
The prediction in whole units is

$$
 L_{\rm outside}=r_{\rm in}-r_{\rm out}+B+W+D-P-F .
$$

The factor of two is important. On a move each travelling hand
pays **one half** of the two-home bill. A fall of one half unit
on the tracked hand therefore measures one whole unit of edge cost.
At the final exchange the pair releases two units and pays the
change in edge cost. Each hand receives half the net amount.
Thus $r_{\rm in}-r_{\rm out}+B+D$ accounts for the edge work of
the traveller and the meeting together. Adding the partner's
earlier work accounts for every load exchange exactly once.
Each productive pentagon repair reduces the edge cost by its
recorded credit. Other questions leave it unchanged. Subtract the
past credits and the final stored cost.

**Example, release 34.** The vacancy from 0 takes 74 questions and
52 ready ticks along nine moves through the meeting at 11–12.
Observer 12 receives the hand. The prediction is
$17-8+1+10+2-7-5=10$. The withheld records give the following
credits. The rows name local events and imply no shared time axis.

| Payee | Own ready tick | Face | Received |
| --- | ---: | ---: | ---: |
| 16 | 74 | 2 | 3 |
| 12 | 82 | 3 | 5 |
| 17 | 78 | 6 | 1 |
| 11 | 86 | 2 | 1 |

All 128 sums agree, including the 49 zero results. With the measured
prices and final residue fixed, omitting the pair term falls short
by two on every release. The inferred pair contribution is unique
in this accounting. The [separate shares](../free_age/PAYMENT.md)
still admit a charge offset. The two-unit calibration is a response
of the declared load cost. It does not independently weigh inertia.

**A second withheld reading.** At settlement, home 0 and the neighbour
on its one nonzero edge name the first two edges. The [path rule](RESIDUE.md)
then predicts the full remaining signed trail including the contact
at 13. All 128 [final lists](edges.json) agree. All six paths occur.
The same rule can fail if used at the meeting before stability.

## 2a · Replace the endpoint prices with a phase measurement

Keep $W$ and $P$. Withhold the travelling hand's bills and its
outgoing label. Retain its $m$ odd moves, settings, clock replies,
reserve at waits and the receiving detector's four phase contrasts.
At positive visibility the [phase equation](FREE.md) reads
$C_u=\operatorname{Re}(u c e^{i\theta I})$, with $c$ from the
clock and turn calibration and $\theta$ from 9–18. Write $E$ for
the edge cost on the cut containing just the meeting and its past.

$$
 E=m+1+W+2tI-P,\qquad L_{\rm outside}=E-5.
$$

Each exchange contributes $1+2ef$ to edge cost. The traveller
counts the meeting and has $I=t\sum ef$. Its partner contributes
only $W$. [Balance.phase_energy](Balance.lean) checks this finite
sum. Inserting the [endpoint identity](Transport.lean) gives the
price prediction and the uniqueness of its pair term in
[Balance.endpoint_prediction](Balance.lean). The hypotheses on continuity, payment, calibration,
meeting and settlement are separate from this algebra.

There are 172 total units and at least 60 in reserves. The integer
edge readings on this cut have unit divergence between homes at
distance five. Pair them with the signed differences of distance
from 0. The sum is five by continuity, and each term is at most
the square of the corresponding integer. Thus $5\le E\le112$.
Keep just the energies of the parity of $m+1+W-P$. For each of
these 54 possibilities predict the four contrasts. Select the
smallest maximum absolute error. Some possibilities in this list
can already be excluded by additional records the reader omits.

### How much precision does this cost?

The four **calculated conditional contrasts** recover every
total. On each history, half the smallest maximum contrast gap to
any rival gives a sufficient uniform tolerance, with all calibrations
fixed. At errors strictly below .01, .001 and .0001, respectively
29, 82 and 108 histories have that guarantee. The weakest tolerance
is about $6.51\,10^{-11}$. Replacing $I$ by zero changes 114
predictions, sometimes to values outside the feasible range.

With 16 simulated tags per phase on the same prefixes, the maximum
error reader gets **2 of 128** exact totals. Maximizing the likelihood
of the tags gives **6 of 128** unique correct results. In the reverse
direction the sum of actual face credits predicts the full phase
index without any terminal tag. Relative to dropping the outside
credits the gain is only **.284 nats** on the 128 single draws
and 25.80 on the 8,192 conditional draws. Dropping these credits
is a mathematical sensitivity test. It yields half-integral indices
on 63 histories. The conditional draws reuse the same prefixes.
None of these comparisons identifies an amount from a single tag.

## What the payments establish

For OW-02, OW-08, OW-20, OW-29 and OW-30 the same prices link
travelling phase, settlement and measured credits. The other
[listener experiment](OUTGOING.md) holds the meeting refund fixed
while changing the subsequent credits from zero to twenty. Earlier
travel stored that work. Neither a photon count nor light transport
follows from the payment balance. A separate observer clock and
range calibration, electric identity of the signs, and a radiation
measurement remain open. [Duet](../../SPEC.md) is still a candidate.

[Replay instructions](README.md#reproduce). The journal replays
the original samples and checks equality with the prior local file.
Each entry keeps proposal kind, contact and the ready mask in actor
order. Extra entries are sign, source slot and debit on an odd
move, a zero at cancellation, or payee slot and credit at a release.
The final edge file uses the last readings at each contact.
The receipt includes hashes and examples with local clock counts.
