# Can leaf observers recover every one-lower reading?

**Yes on the four calibrated guides with two ballot orders.**
The observer at each leaf reports a binary outcome after
a specified encounter on that leaf's link. These frequencies
determine every comparison on the chosen one-lower sector,
including the effects of coherent transfer. Under a single
order two distinguishable preparations can give identical
leaf frequencies for arbitrarily many encounters.

[Settings](TWO_ORDERS.md) · [Guides and preparation digests](README.md) ·
[One order](hidden.py) · [Two orders](tomography.py) ·
[Checks](test_tomography.py)

## What is supplied and what is inferred?

Use the receiver lists, manifest digests, seed and prepared
release trees of the [arrival experiment](README.md#what-was-observed-in-the-simulations).
Every owner carries a neutral single except for one lower.
Fix the exterior by placing the lower at the smallest leaf
address with blank internal links. The four reference addresses
in level order are 2, 12, 2 and 12. For a lower at another
owner, keep that exterior. The signed field changes along the
unique path as required by the charge account. The position
labels below always include those link records.

The comparisons use independent copies of one reproducible
preparation. Each primary sees two singles on every selected
edge. Its incoming load reports and private tape agree for
all positions. Keep the electric links with the material
during release. An extra sharp reading of the initial position
or its compensating field can destroy the interference.

The [first-arrival reconstruction](README.md) needs only leaf
names and counts. Here the registered link order, address
correspondence and single-contact response are supplied
calibrations. The second apparatus complements the 64-bit
ballots on the same enrolment. Among edges sharing a vertex,
the sorted ballot pair increases with the other endpoint's
ballot. Complementing the words therefore reverses every
local order. The [check](tomography.py) builds both schedules
from ballots and verifies each matching. Interchanging
disjoint appointments in the input list has no effect.
The complement is a prepared comparison. The source archive
contains the original ballots.

The decoder receives the calibrated response rows and
terminal counts. The unknowns are the probabilities and
coherences needed to predict other readings in this same
sector. Preparation control, release on the chosen tree
and a common exterior are essential. No global clock is
read. Each receiver counts its own appointments from the
shared launch, including misses. A pass in the proof
indexes one occurrence of each edge in its repeated order.

## Can one lower avoid all the terminals?

Consider any permitted preparation with the reference
exterior, including a mixture. Purify a mixture by an
untouched reference so that each position has a vector
amplitude. Its norm squared is the probability of reading
the lower there. At a contact the two diagonal magnitudes
are √(1−T) and the two transfer magnitudes are √T, with
T = .499698076… from the [two-position calculation](README.md#why-the-first-record-works).
If one site's incoming and outgoing amplitudes have norm
at most ε, the partner's incoming amplitude has norm at
most Cε by the contact equation, where

    C = (1+√(1−T))/√T < 121/50.

The inverse contact gives the same bound on the partner's
outgoing amplitude. Between its own contacts a position's
amplitude changes only by phase.

Root the recovered tree at a centre. Give every leaf height
zero and each parent height one plus its largest child
height. Write H for the centre's height. Suppose every
leaf reading in a window of 2H+2 visits has probability
at most ε². On visits 2 through 2H+2 the incident amplitudes
at each leaf are bounded on both sides by ε. Inductively,
at a vertex of height h all incident amplitudes are bounded
by C^h ε in passes 2+h through 2H+2−h. Indeed, each child
contact gives this bound with one spare pass on either
side. The sole remaining contact, to the parent, is bracketed
by child contacts in this wider interval. No other contact
can change the norm there. The root needs only its child
contacts. At a common interior pass the normalization gives

    1 ≤ ε² Σ_v (121/50)^(2 h(v)).

Thus **some** leaf must see the lower with probability
at least the reciprocal sum. This holds for every translated
window of the release. All four guides need ten visits.
[The replay](hidden.py) also chooses the normalized input
minimizing the sum of the terminal probabilities, then checks
its largest reading with the full taped release.

| Level | Universal probability floor, rounded down | Challenging input, receiver and visit | Probability |
| --- | ---: | --- | ---: |
| 1 | .0005796 | 28, first | .069729 |
| 2 | .0005137 | 50, first | .067933 |
| 3 | .0005208 | 259, first | .083737 |
| 4 | .0005232 | 770, first | .080226 |

This visibility bound weakens with depth. Conservation of
one lower is a premise here. A decay test needs a domain
in which the charge can enter competing channels.

## Why one order is insufficient

Let U carry the paired words and links through one pass.
For each leaf b let z_b be the row giving the amplitude
of a hit after its first contact. On encounter j+1 the
row is z_b U^j. A mixture diagonal in an eigenbasis of U
gives the same frequency on every encounter of a given
leaf. With n owners and m leaves the mixture weights
satisfy at most m+1 constraints, including normalization.
For n > m+1 there is a nonzero real vector of weight
changes in the kernel. Separate its positive and negative
parts and normalize each. The two mixtures have disjoint
support in the eigenbasis and equal leaf records for all
these stops. This is an exact dimension argument.

For explicit pairs, project the initial home probability
rows onto that kernel and use the largest projection.
The [numerical examples](hidden.py) have residuals below
2·10⁻¹¹ for normalization, stationarity and equality of
the original leaf probabilities. The reversed test uses
the same two mixtures in the same position convention.

| Level | Interior home | Initial probability difference | Leaf on reversed order | First difference |
| --- | ---: | ---: | ---: | ---: |
| 1 | 25 | .192237 | 66 | .097588 |
| 2 | 35 | .269052 | 33 | .281933 |
| 3 | 195 | .360542 | 194 | .390408 |
| 4 | 515 | .252532 | 513 | .274789 |

The ambiguity concerns separate terminal frequencies.
Additional interventions or multi-time joint records
would be different instruments.

## Why two orders suffice here

Represent a preparation by a Hermitian matrix ρ in ascending
address order. Its real coordinate vector x consists of the
diagonal followed by √2 times the real and imaginary parts
above the diagonal. Its Euclidean norm equals the Frobenius
norm of ρ. A row z for a terminal amplitude gives probability
zρz†. Put |zᵢ|² on the diagonal coordinates, √2 Re(zᵢ zⱼ*)
and −√2 Im(zᵢ zⱼ*) on each pair i < j.

Stack 96 local stops at each leaf under each of the two
orders into A. The check constructs the propagator from
the two-position exponentials with energy d/12 at distance
d from the reference leaf. The multiplication retains the
complex phases also on unmatched positions. Thus Ax gives
the entire probability vector. For these four preparations

    AᵀA ≥ .04 I,       ‖x−y‖₂ ≤ 5 ‖Ax−Ay‖₂.

The [certificate](tomography.py) evaluates every row using
256-bit complex balls and the real Gram matrix at 96 bits.
A numerical Cholesky factor B for the Gram matrix minus
.041 I supplies a witness. Every absolute row sum of
AᵀA−.041 I−BBᵀ is verified below .001 by real balls.
The symmetric residual therefore has operator norm below
.001. The bound covers all Hermitian directions, including
differences of arbitrary mixed preparations. A single
fixed order fails even with infinitely many stops, so two
orders are minimal for this family of terminal instruments.
No minimal stop count is asserted.

| Level | Frequencies | Real coordinates | Smallest Gram eigenvalue, numerical |
| --- | ---: | ---: | ---: |
| 1 | 1728 | 441 | .098364 |
| 2 | 1344 | 361 | .072932 |
| 3 | 1728 | 441 | .043056 |
| 4 | 1152 | 289 | .061205 |

## What did the receivers predict?

Test the compensated lower at home 0, then the equal-weight
preparation with successive powers of i on the ordered
addresses. The two choices are supplied. Compute launch
probabilities independently with the registered sector
evolution. The decoder uses least squares without a
purity, positivity or rank constraint. Let r be the
frequency radius in the [arrival experiment](README.md).
For M frequencies f, rounded matrix A′ and any candidate x′,

    ‖x′−x‖₂ ≤ 5 [‖A′x′−f‖₂ + √M (r + 10⁻¹⁰ n ‖x′‖₂)].

The matrix entry error bound 10⁻¹⁰ is checked for every
entry. Ball evaluation of the residual and norm gives
a reconstruction radius below .0028 in all eight tests.
This also bounds the error of any rank-one probability
since its projector has unit Frobenius norm. A general
effect requires multiplication by its own Frobenius norm.

Hold out every owner's sharp lower reading after its last
incident appointment among the first eleven matched layers
of the original guide. [The replay](tomography.py) checks
each stop against the full tape and the signed field of
every outcome. From that local stop to the replay boundary
the owner's probability is unchanged. The two preparations
use independent streams and separate terminal cohorts.

| Level | Largest operator error | Largest held probability error |
| --- | ---: | ---: |
| 1 | .00001839 | .00000370 |
| 2 | .00001488 | .00000257 |
| 3 | .00001666 | .00000239 |
| 4 | .00001865 | .00000255 |

Each simulated rate uses 2^36 trials. Across 11,904 input
and 156 held frequencies, the joint sampling risk is at
most .00001206. The comparison with a held rate adds its
own radius r. The numerical propagation allowance of
2·10⁻¹¹ is separate from the interval proof of the inverse.
On Level 1 conjugating the input phases changes a terminal
rate by more than .02 while a sharp position read at launch
gives identical distributions.

This recovers the finite comparison algebra accessible on
the selected guides. It does not derive a spatial volume
measure from the two-dimensional federation. In particular
the [square obstruction](README.md#two-limits-on-reconstruction)
applies to the inferred path lengths. A constant price per
lower multiplies each matched evolution here by a common
phase. All these probabilities are invariant under that
change, even after the second order is included. Measuring
a rest cost requires an independent comparison across
different lower counts with the store work resolved.

Run `python -m model.candidate_laws.reciprocal_seam_v5.research.surface.hidden`
and `python -m model.candidate_laws.reciprocal_seam_v5.research.surface.tomography`.
