# Does the outside comparison recur on one active history?

**Yes, with an exceptionally rare selection of questions.** Homes
8 and 17 match a load comparison. They record whether it is quiet
or someone waits. On the matched histories below, a negative
circuit gives at least $9.38\,10^{-6}$ more quiet outcomes in
probability than a positive circuit. Observer 17's own ready
probability on its next question rises by at least $2.7\,10^{-8}$.
Both classes recur almost surely given the initial preparation.
Even the upper bound on a match per eligible release is below
$10^{-402}$.

[Calculation](circuit_return.py) · [Margins and path checks](circuit_return.json) ·
[One circuit](CIRCUIT_CLOCK.md) · [Duet](../SPEC.md). From the
repository root run
`python -B -m model.candidate_laws.duet.openwave.circuit_return`.

## 1 · Recover a reference under the free lottery

On the twenty-home sphere start with vacancies at 0 and 3, doubles
at 1 and 10, singles elsewhere, blank edges and price 3 except 4 at
home 3. Allow any triplet hand at the vacancy at 3 and arbitrary
individual hands elsewhere. Match a ready 0–1 strict question
at setting 0 before any other question involving 0, 1, 3 or 10.
The vacancy at 3 and double at 10 survive, edge 01 alone reads
$+1$ and 0 and 1 now have price 3.5. Other prices are unchanged.

The [remaining pair](REMAINING_PAIR.md) cannot cancel. Track the
hand carried by each move. The [block calculation](RING_LOCALITY.md)
keeps the surviving vacancy in the triplet $T$ of scores $0,1,1$.
This initial sector is supplied. No fresh input is made at a later
trial. The upper doublet $D$ gives a control below.

The [release theorem](REPEATED_RELEASE.md) gives infinitely many
positive releases of face 0, with a uniform positive chance for
payee 3. Each such payment identifies the vacancy at 0, the double
at 10, both spare halves at 3 and all signed edges. This is the
start of an attempt. Require ready answers throughout unless
specified otherwise. Sum work and phase labels except for the two
marked returns. Each payment arrow moves half a unit.

1. Take one stable face-10 question with setting 0. Finish the
   positive circuit from its release. Pay $3\to4,3\to2,2\to1,4\to0$.
   Move the vacancy $0\to1\to2\to3$. Pay $2\to1,1\to0$. Take the
   stable face-0 question with setting 0. This restores the loads,
   edges and prices immediately after the opening strict event.
2. Pay $0\to4\to3\to8\to17$ and $1\to2\to3\to8$. Move the
   vacancy $3\to8\to17\to8\to3$. On all moves use the setting
   that makes the vacancy change homes. Keep native phase tag
   0 or 3 on the single returning to 17, then on the single
   returning to 8. Each tag prepares equal populations on scores
   zero and $\gamma$. Pay $3\to2$. Homes 2, 3, 8 and 17 now
   each read 3.5.
3. Take one of ABB, BAB or BBA, where A is setting 0 on 3–8
   and B is setting 1 on 2–3. Each holds the vacancy at 3.
   **Pool the three orders** with their actual probabilities.
   Immediately close the holds with a stable, all-ready face-0
   comparison at setting 0.
4. Match 192 consecutive questions on face 10 with setting 0.
   Require waits at 3, 8 and 17 and ready answers at 4 and 7.
   The waiting homes count questions even when their ready
   clocks do not advance.
5. Pay $17\to8$, twice $8\to3$, then $3\to4\to0$ and $2\to1$.
   Match either [circuit](CIRCUIT_CLOCK.md) including its final
   stable face. Pay $3\to8$. Keep the proposed 3–8 load with
   setting 0 and 8–17 load with setting 1. **Sum all replies on
   those last two loads**, recording whether 8–17 was quiet.
   Record 17's ready answer or wait on its very next question.

## 2b · Matching the local histories

Use consecutive questions of 0 through 4 from the initial release,
and of 7, 8 and 17 from the first face-10 question, each through
its last listed question. Before this first face-10 question all
outside homes are at the floor. Disjoint offers cannot move the
double or alter any price there. The preparation permits any
incoming hands at the outside homes.

The lists allow different orders of disjoint events. The three
holds all touch 3, between the payment from 3 to 2 and the
stable face-0 comparison at 3. The latter also includes 2.
Without it, the later payment from 2 to 1 could precede the
last A in BBA, giving one order extra weight. With it all
earlier listed events precede the holds and all later ones
follow them. All eight homes still have pending records. Thus the
three orders have identical lottery weights. The other ends record
one A and two B turns respectively. Their branch factors agree
for each order. Admitting the complete circuit can reweight the
three terms through the vacancy. The bound below includes that
selection. Pool before conditioning on success, keeping each
circuit direction separate. A single chosen hold order has no
uniform overlap guarantee.

As a [check of the ordering](../test_duet.py), begin immediately
after the stable marker at the end of step 1. Through the closing
face of the tested circuit, count all interleavings respecting
the home lists. With the marker in step 3 the three hold orders
each give 10,773 interleavings for the positive circuit and
530,145 for the negative one. Remove just that marker. BBA now
gives 10,827 and 535,509 respectively while the other two counts
stay fixed. The equal lottery weights with the marker follow
from the shared pending homes during the holds.

## 2a · A bound valid on every incoming history

Let $K$ be the ready matrix divided by its upper-score amplitude,
and $U_p$ the positive turn at port $p$. Then
$K_{gg}=\exp[(1/2-i)(g-\gamma)/16]$. It is independent of price,
contractive and has least singular value above .9. On the vacancy
the two holds have matrices $A=U_0^\dagger K$ and
$B=U_5^\dagger K$. Stack the first triplet rows of
$BBA,BAB,ABB$ in multiplication order. Interval calculation gives
absolute determinant above .0018. The squared Frobenius norm is
at most three, so the largest two singular values have product
at most 1.5. The least singular value exceeds .0012. The extra
face-0 ready filter multiplies the ground rows by a scalar of
modulus above .9, leaving the bound above .001.

Fix any normalized vacancy input just before the holds. Keep the
three unnormalized outputs through the marker in separate components of one vector.
This sums probabilities while retaining the correct relative
weights. Its norm is at most $\sqrt3$ and its ground projection
has norm at least .001. At 8 the marked return and the one A turn
leave a ground projection of norm above .5 even before normalizing.
At 17 the corresponding norm is $1/\sqrt2$.

Divide each wait by its ground amplitude. The other amplitudes
contract per question by at most

$$
q=\sqrt{\frac{1-e^{-2.5/16}}{1-e^{-3.5/16}}}<.86.
$$

After the waits the vacancy takes three payment filters, twelve
circuit filters and one funding filter. Homes 8 and 17 take four
and one filter respectively. The tracked vacancy moves by swaps
and block turns and avoids the sharp measurement on the displaced
single. Thus on each fixed spectator branch all further selection
factors separate from these three hands. The last two loads are
left unconditioned.

For a vector with ground projection of norm $b$ and total norm at
most $a$, compare the propagated vector with the one obtained by
retaining only that projection before the waits. After $n$ waits
and $k$ ready operations their distance is at most $a q^n$ before
normalization. The full propagated norm is at least $.9^k b$.
Their normalized rays have trace distance at most
$a q^n/(.9^k b)$, by projecting perpendicular to the reference ray.
This also bounds the difference of any outcome probability after
discarding the order label. Adding the three errors bounds either
probability's deviation in each arm by

$$
.86^{192}
\left(\frac{1000\sqrt3}{.9^{16}}+\frac2{.9^4}+\frac2{.9}\right)
<2.5\,10^{-9}.
$$

This is a uniform error about the ground reference, even for
different mixtures of prior histories in the two arms. The
[interval calculation](circuit_return.py) evaluates the reference
probabilities using the circuit turns and the two-contact detector.

| Vacancy and circuit | Quiet at 8–17 | Next ready at 17 |
|---|---:|---:|
| T positive | .668024643212 | .831326051386 |
| T negative | .668034036582 | .831326083684 |
| D either | .668244545073 | .831326807495 |

Subtract twice the T error from each T difference to get the
stated lower bounds. Path checks replay individual branches with
a score-one input at 3 and upper inputs elsewhere. Removing the
waiting interval on the first path gives quiet probability .822829
in the positive arm. The uniform bound uses the pooled comparison.

**Upper-only vacancy control.** The upper doublet gives the same
ready probability at fixed price in any orientation. Use
$p_3=\exp[(\gamma-3.5)/16]$ in the circuit detector. Only the last
two terms of the error bound are needed, giving $1.5\,10^{-12}$
as an upper bound for either deviation in D. The return tags
have identical block populations for both tag signs, and the
listener operations preserve the blocks. Thus the exact directional
contrast vanishes. The same history selection applies in both
sectors. A mixed input requires conditioning the relative sector
weights on all the selected events.

## Occurrence and controls

On either outward displacement the receiving single gets one of
five sharp tags. For each tag the squared projection of the
returning single after $U_p^\dagger K$ onto the span of 0 and 3
exceeds .01 at both ports. The link is scalar on each block and
the two-tag projector commutes with every work filter. Summing
work labels and conditioning on readiness preserves that lower
bound, since $K$ is contractive. Each specified question has
probability at least $1/600$. Ready probabilities exceed .5 and
wait probabilities exceed .02 for the prices and scores here.
Even including marks and the three waits on one face question,
each required event has conditional probability above $10^{-9}$
in one specified order. There are 247 events following the
release through the 8–17 load. Thus a match in either arm has
probability above $10^{-2223}$. Conversely, each of the three
named waits on each of 192 questions has probability below
.2. Their required run has probability below $10^{-402}$.

Take disjoint attempts, restarting at a later eligible release
after the preceding match or failure. Repeated conditioning with
the uniform lower bound gives infinitely many matches almost
surely in each arm. No practical sampling rate or fixed period
follows. These are conditional predictions on active histories.
No settled archive, common elapsed time or physical range is
assumed.

**A numerical control.** A short native replay verifies the D
null directly. In a double-precision trial the pair factorization
left triplet population of order $10^{-32}$ on the upper vacancy.
The long wait sequence amplified this numerical residue to near
unit population and produced a spurious ground contrast. The long
control marked `exact_doublet` checks the residue is below
$10^{-12}$ in amplitude and restores the proven zero before the
waits. The triplet trials use the unaltered executable. The bounds
use the exact block operations.

This test establishes a recurrent direction-dependent response
through local admissions. The same relay account explains the
shift without an independent magnetic field or radiation mode.
A rigid beat, a static dipole and a calibrated wave speed remain
open.
