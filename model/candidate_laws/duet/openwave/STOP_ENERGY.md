# Does the stop recover more work from a faster arriving sign?

**2a · Calorimetry on a complete paid transit and strict stop.** Change
the traveller's earlier ready count, wait count or native turn history.
Its subsequent noisy work detector changes. The two participants still
recover exactly two work units after accounting for the independently
measured edge debit or refund. The recovered reserve can be paid to
separate neighbouring observers. An arriving upper-doublet hand gives
the same corrected reserve recovery with a different hand-score
reading.

[Executable](stop_energy.py) · [Receipt](stop_energy.json). Run
`python -m model.candidate_laws.duet.openwave.stop_energy` from the
repository root. These are exact finite branch comparisons on the
[Duet instrument](../SPEC.md), with no new sampled histories. The
speed readers here count contact steps per own ready mark or own
question. Their physical length and proper-time calibration remain
open.

## 1 · Match the transit and erase neither its waits nor its turns

On L0 open a sign $s$ at 0 and its opposite at 10. The reserves at
0, 6 and 15 are 4, 3.5 and 3.5, with all others 3, all seams blank.
Prepare the traveller initially in $e_0$ and all other hands in
$e_4$. Repeat with opposite signs. Use the same two paid moves
0→6→15 in all cases. Keep work tag 3 and phase tag 4 at the new
single after each move. Each moves the signed hand, costs one unit
and leaves the newly vacated home at the floor. The first turn
mixes the triplet ground and score-one alternatives. The last
move arrives at 15 with reserve 3, and the opposite at 10 still has
reserve 3. All other stores have returned to the floor.

Between arrival at 6 and departure to 15, match one of four local
words on the **same** 0–6 contact and holding setting:

* Empty word, so the next own question at 6 is the onward move.
* Four R questions. Home 6 is ready and 0 waits.
* Four W questions. Both wait.
* Four H questions. Both are ready and the travelling sign holds
  at 6. The written edge and the prices stay fixed. A native turn
  acts on the traveller's hand.

These are particular positive-probability histories of the free
lottery. Home 6 counts its own questions and ready marks from the
arrival at 6 (excluding that comparison) through the departure
to 15 (including that one). Thus the later displacement of one
contact uses respectively 1, 5, 1 and 5 ready marks and 1, 5, 5
and 5 questions. R and H give the same traveller counts while
changing the admitted turn. W and the empty word have the same
ready-count pace but different question counts. Home 15 and home
10 have no earlier questions before their own prescribed events.
The clock at 0 also belongs to the match; its mark count differs on
H because it answers ready there.

Match the next question at 15 to the first at 10, a successful 10–15
strict repair, setting 0. The arriving hand is read at 10 after the
turn and exchange. Retain every work answer and every phase answer
on both new singles. The receiving work distribution still has
information about the earlier held sequence. The price release on
that same strict event can be measured without consulting those
answers.

Each route is a match of the participants' own lists. At each event,
the probability of its oriented setting before answers is its
native offer weight divided by the probability of touching any home
with a pending question. This sums all unrelated proposals. Before
the stop, the future payment receivers are held fresh by the same
list condition, without affecting the law. Every other history is
a miss. The receipt includes the strict-match probability per opening,
from about $4.1\times10^{-6}$ for the empty word down to about
$4.2\times10^{-22}$ for the four-wait word. These are rare local
records; the branch calculation makes no claim to empirical precision.

## 2 · A separate field-work calibration

The participant records include the two incoming and outgoing
reserves and the signed edge before and after the strict stop.
Identify the edge contribution independently by a native *odd*
move with the same signed edge change. For the blank stop, open an
upper sign at 15, a single at 10, each with reserve 3.5, and match
its move to 10. The paid work is one unit. For the live-edge control
below, use the actual retrace immediately after the first move on
that control; the odd move returning across the written edge refunds
one unit. Both branches have positive probability. The executable
checks that the before and after edge readings in the independent odd
comparison exactly agree with those in the corresponding strict stop.

Write $W_{\rm reserve}=Q'_a+Q'_b-Q_a-Q_b$ and
$W_{\rm edge}=e'^2-e^2$, with the magnitude and sign of the latter
checked by this odd-branch work measurement. Then the stop reading is

$$W_{\rm stop}=W_{\rm reserve}+W_{\rm edge}.$$

For every blank stop the two participants each gain half a unit,
so the spendable reserve gain on the strict event is one unit.
The edge costs one unit as independently calibrated above. The
live-edge control starts with the sign at 0 and its opposite at 4,
with reserve 3.5 at 0 and 4 and 4 at 6. Move $s$ from 0 to 6,
then $-s$ from 4 to 0. Both stores at 0–6 now have reserve 3 and
the edge between them is live. Its strict repair erases that edge.
The raw reserve credit is three units because one unit is refunded
by the edge. The corrected stop also reads two.

These observations have a general finite implication. On any
strict event the two old load costs are one each and the two new
ones zero. The exchange of their reserve accounts has zero effect
on their sum. Each participant pays half the same squared-edge
work, so the change of their summed reserve is $2-W_{\rm edge}$.
Consequently $W_{\rm stop}=2$ for every legal strict repair,
regardless of its previous price, clock, incoming hand or edge
history. The earlier repair history's signed transfers, reserve
transfers and face releases account for all earlier work by the
same conservation identity. On a history beginning with a blank
edge ledger and only this opposite pair, the change of total
reserve plus the final sum of squared edges is two at the first
strict repair. The local stop comparison avoids needing that
whole-sphere sum. This identity concerns the specific conserved
work account of Duet and its measured edge contribution.

## 3 · Spend the recovered work, and keep the other meter

After the blank stop, 10 can pay to 14 and 15 to 5. After the live
stop, 0 can pay to 1 and 6 to 16. For each pair keep its shared
reserve questions in the chosen paying direction until the donor
has paid every recovered half, then require the next such offer,
with both ready, to give the empty-reserve reply. One half per
receiver is recovered on the blank stop, three on the live stop.
The two lists are on disjoint contacts. The calculation sums every
interleaving, using the pending-home lottery at each stage, so
neither receiver needs to order unrelated comparisons on a global
clock. On every terminal strict phase branch the same amounts are
available. The receipt includes the exact chance of both payment
lists and their empty checks, counting misses as zero, and the
complete per-opening score. These long matches are very rare.

At the final empty question the incoming reserve of each receiving
home predicts its own ready probability independently of the
stop tags: .94636886 after one half and .88903126 after three.
The native executable verifies those probabilities. This is a
spendable-payment check and a separate readiness reading of the
amount actually received.

For the other meter, let $P_j$ be the strict work probability on
the destination of the travelling hand, with $j=0,1,3$ the native
work labels. The noisy effect gives the incoming turned hand's
score weights

$$w_j=(P_j-(1-.6)/3)/.6 .$$

On the triplet these weights give a mean hand score between zero
and one. On the upper doublet it is $\gamma$. This calibration is
from the native work effects and describes the hand at its terminal
read, including the last port turn. It need not agree with a
kinetic-energy interpretation. The executable independently sums
all strict work and phase branches, checks positive native branch
weights, and calculates the post-stop payment-list probabilities
for each possible pair of sharp phase outcomes. Both payees' amounts
are unchanged under these branch choices. Selection on both successful
payment lists can change the normalized work-tag probability; the
receipt gives that conditional value as well as the unconditional
strict-tag distribution.

Here are the positive-sign arm results. The incoming ready probability
is that of the traveller at the stop, before the final turn and
work analyser. The four first rows all give the same stop prices
and same measured edge cost. The last row uses the live-edge control.

| Preparation | Transit ready marks | Transit questions | Stop ready | Work tag 0 | Inferred hand score | Reserve gain | Edge work | Corrected stop |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Empty triplet word | 1 | 1 | .836961 | .639484 | .156415 | 1 | +1 | 2 |
| RRRR | 5 | 5 | .836539 | .644431 | .148170 | 1 | +1 | 2 |
| WWWW | 1 | 5 | .834173 | .672262 | .101786 | 1 | +1 | 2 |
| HHHH | 5 | 5 | .852613 | .459406 | .456546 | 1 | +1 | 2 |
| Upper ray RRRR | 5 | 5 | .976410 | .133333 | 2.618034 | 1 | +1 | 2 |
| Live edge | — | — | .832468 | .733152 | .000302 | 3 | −1 | 2 |

The reversed-sign arm confirms the same work accounting with
inferred triplet scores .176453, .171773, .113279 and .509059 on
the four blank triplet words. The matched payout probability can
vary through the two measured post-strict hands' ready responses.
Its underlying payable half-unit count is constant at fixed edge
debit. In particular, the hand-score contrasts survive at equal
traveller ready counts (empty word versus WWWW) and at equal ready
and question counts (RRRR versus HHHH). The work tags have a
native filter-and-turn explanation at fixed paid travel and reserve.
They do not supply an extra recovered kinetic energy on that account.

**OW-02, OW-03 and OW-30.** The discriminating result is the separation
of a varying measured hand response from an invariant independently
corrected, actually payable stop release. The energy accounting
agrees with [PAIR_ENERGY](PAIR_ENERGY.md) and extends its calibration
across arriving clock and turn histories and an actual live-edge
refund. For a relativistic energy interpretation a separately
calibrated inertial velocity and a rest-energy reference on the same
identified excitation are still needed. The paired release supplies
a per-encounter work unit; it does not by itself fix an isolated
sign's inertial mass. The native complementary store can vary its
hand score at fixed paid price, and a different effective energy
reader may contain other information. Neither the contact-count pace
nor the noisy hand work tags establish a physical dispersion relation.
