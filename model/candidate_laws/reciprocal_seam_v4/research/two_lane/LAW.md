# Which operations set the scale?

## Guide and store

Each of 16 cells has banks A and B, each with two lanes. The
[guide](guide.py) prices a link of sign s by g(I−sX) on its
two seats, where X exchanges them and g is the v4 exchange rate.
The sum over three perfect matchings acts throughout an exposure.

* Join the lanes across each bank. At A the sign is positive.
  At B multiply two circuits of the five neighbours of a booked
  pole. A circuit is the phase of the trace of the ordered weak
  projector product, raised to the charge in thirds. All twelve
  poles give a negative double circuit for the lower and the
  colour. The neutral tag gives a positive one.
* Within a cell join corresponding lanes with a negative sign.
  Join B to the following A with a positive sign. Use periodic
  closure.

The cap rule, sign pattern, graded comparisons, simultaneous
edges, clock and matched electric supplies define this proposal.
The [registered v4 generator](../../SPEC.md) uses priority
layers. This proposal keeps its neutral contact calibration,
booked weak ports, signed electric currents and elementary field
price. Registered multi-contact or particle results require a
separate test of their hypotheses here.

Release a single stock with the lane difference in A at wave
four on the empty paid guide. After one simultaneous exposure
the chance of seeing A is .362425 to .362426. Applying the same
three matching generators once each in any order gives 0,
one half or 1. This compares two schedules on the proposed
graph. It excludes replacing its exposure with these three
whole pulses on that preparation.

For many lowers use exterior powers of the one-stock propagation.
A vacancy pair costs zero. Two occupied endpoints cost 2g. On a
move the off-diagonal entry carries the parity of the intervening
occupations in the ordered register. The order fixes a basis.
A determinant of occupied columns gives the word amplitude.
The one-body matrix ρ predicts a port v through v†ρv, also
when unobserved auxiliary paths are occupied. Two distinct
port occupations have joint probability equal to the determinant
of their two-by-two compression for these Slater inputs.
[The small word check](test_law.py) exponentiates all six
two-stock words of a four-seat example independently.

Use three further seats on each side of a complete bipartite
store. A difference of the first two seats cancels at each
neighbour, so it costs 3g. The chosen store mode is stationary.
A uniform store input would have a different price. Park the
auxiliary paths at 3g each.

## Why is there a gap?

Remove the common diagonal 3g and call the remainder F. At wave
k write d = g(1−exp(−2π i k/16)). With X acting on lanes, the
lower has blocks

    [ −gX    dI ]
    [  d*I   gX ].

Its square is (g² + |d|²)I by cancellation of the cross terms.
Each sign has two modes. Across all pitches the least positive
offset is g at zero. In the lane difference at rest, A costs 4g
and B costs 2g. A colour has the same gap. The neutral difference
has diagonal 4g on both banks and the same d, so its centred
square is |d|². These statements concern a discrete ring. No
continuum speed or three-dimensional momentum has been inferred.

## How to prepare the lower half

[Fill](prepare.py) starts with 32 definite stocks and 68 empty
paths per seat. Let Γ alternate signs between banks and between
lanes. Occupy the positive Γ seats in path zero. Every link joins
opposite signs, so Γ F Γ = −F. A forward delay between signs
can implement a reverse delay. Use the same rule for all
occupied columns. No eigenvector enters the preparation.

For n = 32 use the odd polynomial in delay phases

    P(t) = sin(t) Σ_{j=0}^n binom(2j,j) cos(t)^(2j) / 4^j.

Differentiation cancels consecutive terms and leaves
(2n+1) binom(2n,n) cos(t)^(2n+1)/4^n. Expanding this power
and integrating from zero gives the sine coefficients in
`taps`. On the band g to √5 g and its negative, cos² t ≤ 1/2.
The omitted central binomial coefficients divided by 4^j
decrease and the first is below .1. Thus |P−sign| ≤ ε with
ε = .1 × 2⁻³² by the geometric series.

A supplied orthogonal splitter sends the first path into an
identity path and two paths per sine term. These use iΓUʳ and
−iUʳΓ for U = exp(−iF) and odd r. The two extra paths have
opposite signs and equal weights to complete the unit sum.
Undoing the splitter gives the path-zero block

    B = (I − P(F)Γ)/(√2 (1+√5)).

On a pair of opposite energies the singular value is
s = √((1+P²)/2)/(1+√5). With the reflection positive at path
zero and negative elsewhere, a forward block followed twice
by the reflected inverse and forward blocks has amplitude
5s − 20s³ + 16s⁵ = sin(5 asin s) along B. This follows by
multiplying the two reflections in the plane of a singular
vector and its image. At |P| = 1, s = sin(π/10).

The missing probability per column is at most
25 tan²(π/10) ε² by the derivative bound on asin. The
normalized transmitted column has wrong-band weight
(1−|P|)²/(2(1+P²)). Thus at most 128 ε² negative occupations
are missing in expectation. The occupied direction differs
in projector norm by at most ε per energy pair, plus the
leakage probability. This bounds errors of individual port
means. The replay uses the actual transmitted columns, retaining
that deficit. It reverses all paths, checks column orthogonality
and compares with a separate diagonalization. The mean change
from 3g parking is about −42.163. The splitter angles, inverse
controls and the recovery of that work by an independent
reservoir are separate engineering assumptions.

## Where is electric energy paid?

Each occupation word includes the outward readings of a binary
supply tree. A branch with k lowers has magnitude 3k. Include
the guide, store, auxiliary and common root branches and fixed
balancing colours at the far end. The root inventory is fixed
within each run. Give every varying branch a distinct
[compensating rail](supply.py) of capacity equal to its leaf
count capped at 33.

For capacity n a trunk of n links starts with a movable lower.
Each interior site has a side leaf bearing another lower.
The far end has a chain of 3n colours. The exterior vanishes.
Put the movable lower at position k. On incrementing k, the
next outward trunk field goes from −3(k+1) to −3k by the
[ordinary exchange](../../../reciprocal_seam/electric.py).
It releases precisely the extra price of the tree branch.
All other rail links stay fixed. Reverse the same swap on
a decrement. The replay checks every level through capacity
33 and the joint word prices on small trees.

A coherent move maps the entire encoded word, including these
rails, to the corresponding paid word. The reverse route
restores it. There is one supply configuration per word, so
this is an isometry and the field price is a scalar on the
encoded sector. Port comparisons operate on the full encoding.
Tracing out the rails before interference would lose coherence.
Joint routing is a supplied operation. No claim follows that
the priority schedule synthesizes it. An extra uncompensated
terminal segment on each guide seat adds q²/108 per occupation.
It leaves the store unchanged.

## Work of collecting a single stock

Each of five balanced layers collects one bit of the guide
address. The first also collects the store difference.
A positive one-count contact between diagonal −i phases on
the second port implements the balanced sum and difference
up to a common phase. Idle seats receive that phase too.
Open the collected contact for two counts for a full
exchange and undo the trees. One count gives the two
interference arms. These pulses are a declared intervention.

[Switch audit](switch.py) tracks 33 changes of generator for
the full exchange. At each change charge the difference of the
two mean prices on the incoming columns. A constant generator
preserves its own mean during the exposure. Hence the sum
equals the difference of final and initial means read on fresh
copies. This is reversible mean work for the controlled system.
It excludes a tariff for operating the controller, accepting
the preparation, restoring the reservoirs or dumping heat.
A common fee per occupied stock cancels even with a store.
At zero wave a stock moves from 3g to 4g or from 2g to 3g.
The pair moves from 2g to 4g. With the extra terminal price f
the net changes are g+f, g−f and 2g.
