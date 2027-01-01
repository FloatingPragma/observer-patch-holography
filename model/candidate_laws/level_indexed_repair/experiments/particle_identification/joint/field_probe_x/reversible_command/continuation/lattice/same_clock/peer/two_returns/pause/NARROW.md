# Can P distinguish every narrowest clock with one more grant?

**2a · Level-indexed repair v0.1.** A sharp, autonomous clock predicts
P's six answers per contact. Each grant advances the clock by
exactly one flight. Take all seventeen original preparations,
k = 0 through 16, at either placement on the bounded Level 202 patch.
Minimize the number of occupied energies, then the width from lowest
to highest occupied energy. Under the equal-delivery and common-phase
conditions of [the flight test](FLIGHT.md), the **only possible flights are j/17 contacts
for j between 1 and 7**. This list is a necessary condition. It does
not assume an integer grid. Minimizing width is a choice of model.
The argument leaves the least mean energy at arbitrary width open.
The final law is open.

Each such clock predicts a specific joint shift by j contacts if F
receives one more grant, without changing
the readout, period or origins. These predictions are distinct from
the [branch calculation](LEVELS.md). P only needs its own receipts
from H, S and F to check. A grant need not mean elapsed time.

## At minimum size a return after eight contacts is forced

Write X for energy above ground in units of h/T, e(x) for exp(2πix),
D for flight as a fraction of T, z=e(X), w=e(DX). Use the inner
product on the occupied energy distribution, including degeneracies
in the weights. Work on one placement. Let p range over the six
phases in contact units. The [rank bound](FLIGHT.md#does-the-smallest-predictor-select-one-flight)
gives pairwise orthogonal phase
spaces. In each, the columns

    e(pX) z^j w^k,    0 ≤ j < 40,   0 ≤ k ≤ 16

are orthogonal across classes (j mod 8, k mod 4). This uses only
recorded questions. A common shift of at most seven contacts can
distinguish the two answers. No return of the hidden state has been
assumed.

Suppose exactly 816 distinct energies are occupied. By the rank bound
each phase has dimension exactly 136. The second and third cases of
the [dimension proof](LEVELS.md#an-exact-price-in-distinct-energies) would require 160 dimensions per phase or give a
contradiction. Thus w⁴ takes at least five values. The first eight j
with all seventeen k already give a basis in each phase.

Look at p=0, j=0 and k=1,5,9,13. Multiplying by z⁸ stays in this
four-dimensional class, since the four new columns are orthogonal
to the entire remaining basis. Divide by w. Multiplication by z⁸
preserves the polynomials of degree at most three in w⁴. So z⁸ is
itself such a polynomial. Successively multiply by w⁴, w⁸ and w¹².
At each step a term of degree four would contradict independence
on at least five values. Its degree is therefore zero.

Thus all occupied energies differ by multiples of 1/8. Their width
is at least 815/8. The 102-position Fourier examples attain it.
At equality the occupied energies are consecutive with spacing 1/8,
up to common translation. The proof
has imposed no weights. In particular at the minimum cardinality
the initial state returns after eight contacts even without the
width assumption. All occupied states acquire one common phase.

## Why this also fixes a grid of questions

In the minimum width case, condition the distribution on one value
of z. This leaves 102 consecutive energies separated by one. For
different phases, or the same phase with k differing modulo four,
the inner product of columns e(pX) w^k remains zero after conditioning.
Indeed the indicator of any one z value is a linear combination
of the first eight powers of z, and all eight moments vanish.

Let A consist of the 102 distinct residues p+kD modulo one. A
nonzero difference in A−A is a zero of the conditional characteristic
function whenever one pair realizing it has the orthogonality just
proved. The offset in energy is a common factor. The remaining
function is a degree 101 polynomial in e(x). Exceptions can only be
the eight differences ±4D, ±8D, ±12D, ±16D. Thus |A−A| ≤ 110.

Every difference a−b has at least 94 representations. Intersect
A−a and A−b inside A−A. An exception would require all its pairs to
lie within a phase and differ by a nonzero multiple of four in k.
The order of D modulo one is at least 17 or infinite. For one phase
one such shift accounts for at most 13 ordered pairs. Two shifts
with the same residue must have opposite signs and differ by at least
20 since both are multiples of four. They account for at most
34−20=14 pairs together. Three cannot fit. Even six phases therefore
give at most 84 pairs. No exceptions remain.

Hence |A−A| ≤ 102. Since 0 belongs to A, the two sets coincide.
A finite subgroup of the circle of size 102 is exactly the grid
of multiples of 1/102. The vanishing moments also force equal
weights within each z class. The first seven moments of z force
equal mass on the eight classes.

## Which flights fit the grid?

Write d=102D and phases 0,u,v,r,s,t in slots. Recall that
2d=2s−u−102, b=v−u=t−s>u and r−v>2d. The 17 successive
translates by d of the six starts partition the grid. Translating
once and cancelling the common sixteen translates shows that adding
17d permutes the starts. The order q of d must be a multiple of
17 since each of its orbits is tiled by blocks of 17. It divides
102.

* For q=51 or 102 the starts are invariant under adding 34.
  Their sorted list is 0,u,34,34+u,68,68+u. But b=v−u=t−s
  gives b=u, contrary to b>u.
* For q=34 they are invariant under adding 51. The starts are
  0,u,v,51,51+u,51+v. Then 2d=2s−u−102=u. Since d is a
  multiple of three, the orbit of zero would have four starts
  0,u,r,s. Only two blocks fit.
* Thus q=17 and d=6j. The upper half is excluded by D<1/2.
  At j=8, s=99+u/2, u is positive even and b>u, forcing t≥103.

The equality and inequalities on the phases come from the P and H
payments, turnaround and five-payment comparison, before transferring
any clock to a different experiment. [Enumerating](narrow.py) just these necessary
conditions and residue separation gives 519 phase assignments. The
counts for j=1 through 7 are 221,142,84,45,20,6,1. These counts
do not assert all such assignments extend to the remaining deliveries.

## A test on new records

For each P, 662994 and 1728332, leave the [donors and initial
hands](MEMORY_PLAN.md) unchanged. Give F two units after the complete
intakes numbered 2,5,…,50 by P's H receipts. Compare contacts 57
through 104. The free records include the following seven contacts.
The two example clocks already predicted a joint shift by one or
two in [the earlier comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/22d5556df087eb9db2915744332740ebd25d3270/model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/FLIGHT.md#does-the-smallest-predictor-select-one-flight).

At seventeen grants the inferred delay would be j whole contacts.
Compare each pair of bits with the free answer j contacts later.
Alternatively, the branch calculation predicts S unchanged and F
advanced seventeen places, equivalent to one place on its four-cycle.

| Predicted joint shift | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Wrong slow answers per placement | 36 | 24 | 12 | 36 | 12 | 24 | 36 |
| Wrong pairs per placement | 36 | 30 | 30 | 48 | 12 | 42 | 42 |

Both [new records](seventeen.json.gz) give the table above. The
branch forecast matches **48 of 48 pairs at each P**. These are exact
counts on two preparations. They carry no assumption of independent
samples. Thus even a new readout fitted to the earlier questions
cannot rescue a clock of this size and width if the delay rule
continues unchanged. Wider spectra, more levels, a changed calibration
or a separate grant control go beyond this test. None of these
readings measures proper time or the energy of a particle.

Run `python -IBS narrow.py` here to check the full books through
settlement, read the intakes in two ways and reproduce the counts.
Use `python -IB narrow.py --native` to repeat both preparations
with both orders of independent work. The SHA-256 of the decompressed
archive is `a2c15506b3cdf2c625b64783f31f04821a6c47931c4be9937b2878fc3f4c66ac`.
