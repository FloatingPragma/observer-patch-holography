# Does the measured work predict a change of area?

**The work predicts a clock change.** Shifting the two initial
holdings towards the face of observer 13 makes its next ready answer
less frequent in the pooled records. Observer 0 across the sphere
sees the opposite response. Both changes follow from the prices on
those same face reports. The two fixed [round charts](../README.md)
predict no change in area at fixed volume.

[Calculation](source.py) · [Observer predictions](source.json) ·
[Clock comparison](CLOCK.md). Run
`python -m model.candidate_laws.duet.geometry.source`.
The derivatives below are calculated from the finite proposal law.
They are separate from sample estimates on the 240 recorded releases.

## 2a · What do 13 and 0 see?

Use the same split as the [pair test](../openwave/row_04/README.md).
All loads are single and every hand stays in the upper block. Stop on
first reunion. At baseline launch on each of the 30 edges with equal
probability. Add $t/5$ to each of the five sides of face $F$ through
homes 10 to 14 and subtract $t/5$ from each side of the opposite
face through 0 to 4. Either sign is allowed for $|t|<1/6$. This
redistributes one mobile unit across preparations. The rule and total
work stay fixed.

On every question on its face each observer reads five prices and
five answers. Include its waits. Use expected counts divided by
expected exposure, retaining runs with no questions. A tick means
the observer's own ready answer, whether or not the face acts.

| Derivative at equal launch | Observer 13 | Observer 0 |
| --- | ---: | ---: |
| Surplus work present on the five homes | +.188020 | −.188020 |
| Probability of a tick per question | −.002259 | +.002259 |
| Probability of two holders on a diagonal | +.046464 | −.046464 |
| Entropy of which diagonal or outside | +.242558 | −.242558 |
| Entropy of the 16 price words | +.823821 | −.823821 |
| Entropy of the 32 answer words | +.040669 | −.040669 |
| Entropy of prices and answers together | +.860437 | −.860437 |
| Mutual information of prices and answers | +.004053 | −.004053 |

Entropies are Shannon entropies in nats per pooled question. The
choice of record matters. Filtering by the observer's own ready
ticks would set its answer to ready by selection.

## 1 · Derivation and controls

Write $p=e^{-(3-\gamma)/16}$ for the empty ready probability,
$z=e^{-1/32}$ and $j=p^2z/600$. On the 190 distinct pairs, form
the Laplacian of transfers to an empty home with unit edge weight.
Add $2z$ to the diagonal for each adjacent placement, accounting
for the two ways to reunite. Call the result $H$. The transient
transition matrix per proposal is $I-jH$. Each state reaches an
absorbing payment, so the occupation before reunion from a launch
column $a$ is $H^{-1}a/j$ by symmetry. Each face has question
probability $1/48$. Solving for both $a$ and its derivative gives
44.19687 expected questions per face and zero exposure derivative.

At equal launch every distinct pair has the same pooled weight
$1/190$. Group those pairs by observed prices. For each word the
answers are independent conditional on the word. Each holder has
ready probability $pz$ and each empty home has probability $p$.
For mean face work $W$, symmetry gives the local tick probability

$$
P(\mathrm{ready})=p-2p(1-z)W/5.
$$

Holding the price word fixed removes every change of the conditional
clock probabilities. Replacing the holder response by $p$ while
keeping the same price histories also removes the answer entropy
response. For any grouping with probabilities $u$, the entropy
derivative is $-\sum u'_i\log u_i$. As a separate check, the joint
derivative minus the price derivative equals
$2W'[h(pz)-h(p)]$ with $h$ binary entropy.

## 2b · How to tell a gravitational response from the local meter

Each face question is one matching event. The two observers compare
statistics across launches, without subtracting distant clock labels.
In the [two continuations](ball.json), balls of radii .22 and .27
about the average of the five directions contain exactly the five
diagonal pairs. The other face price words also count holders outside
this region. A half on that face is therefore insufficient to localize
its stress inside either ball.

The [fixed-volume theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
and [its Lean statement](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L35)
give $S'+\eta A'=0$ if a volume-dependent ceiling bounds the same
generalized entropy on an admitted two-sided path and is saturated
at the reference. For the six answers and the same positive gain
on both faces, this requires
$\eta(A'_0-A'_{13})=0.485116$ in the stated units. Both fixed charts
give zero. Keeping the full price and answer record changes the
required magnitude and preserves the conflict. These identifications
cannot all hold together.

The open comparison is a separately measured proper volume and
area for each region under the same source change. The calculated
response is compatible with a change in local payment traffic alone.
It supplies neither an independent matter first law nor a measured
coupling of work to attraction.

## What does the ledger conserve in the region?

On this split preparation let $W_F$ be half the total surplus count
on the five homes. Between two face reports every successful internal
transfer contributes zero to its change. A crossing contributes one
half with the sign of entry. No other comparison changes the price
on these histories. Pairing the successive local reports therefore
gives $2\Delta W_F=N_{\rm in}-N_{\rm out}$ independently of an
entropy calculation. This holds in every order respecting the five
local lists. A crossing by one holder of a pair can change $W_F$
with both the old and new midpoint outside the proposed ball. For
example, [move the half at 10 to 6 via 15](../test_duet.py) while the second half
remains at 0. The first step crosses the face. None of these
placements is a diagonal of the face. Thus this conservation
argument applies to the five homes. Regional momentum and stress
on independently measured proper balls still need calibration.

The [ten-direction reconstruction](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L174)
would require contractions for ten calibrated velocities of the same
region. Rotating the choice of pentagon varies which region is read.
It supplies no change of the observer's velocity at fixed region.
The two assigned radii also select the very same five diagonals.
Hence neither a set of independent timelike readings nor a shrinking
sequence with controlled errors follows from this comparison.
