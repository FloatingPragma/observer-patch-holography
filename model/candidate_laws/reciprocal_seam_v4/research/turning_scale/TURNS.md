# Can a different choice of port phases erase the sign?

## Which turns?

Let Lⱼ and Rⱼ be the [signed matchings](frame.py) for left
and right multiplication by i, j and k on four real seats.
The two families commute with each other. Each matching
squares to −I. Distinct axes within one family anticommute.
Write Aⱼ = L₃Rⱼ. A local turn U is right multiplication
by a signed unit basis element or by one of the sixteen
quaternions with entries ±1/2. This gives 24 orthogonal
matrices. Conjugation on the Aⱼ gives twelve distinct
signed permutations R of the address axes.

The [word check](test_turning_scale.py) starts independently
from the [120 booked lifts](../charged_words/words.py). It
keeps those conjugations that preserve the three perpendicular
half-turn axes up to sign. Their 24 words give twelve port
permutations and exactly the same twelve signed axis maps.
This identifies the spatial actions. The four-seat routes
implement their own lifts.

The turn moves address x to R x and applies U to its seats.
Since the cap and direct terms commute with U, propagation
at R k after turning gives the same result as propagation
at k followed by turning. [Arrival](arrival.py) applies
an impulse (1, 2, 0) in quarter turns per address and waits
three continuing counts. For each rotated experiment read
four occupations and twelve pair outputs at the collected
pitch. Read a separate copy for each setting. The two orders
must agree within twice the single probability allowance.
The local comparison includes all spectators in that pitch.
There is no intermediate copy of a coherent route.

For U = R₁ and V = R₂ the address maps commute and UV = −VU.
A controlled comparison of the two orders therefore contributes
−1 for each occupied guide mode. The expected interference
on a reduced Slater input with one-body matrix ρ is
det(I−2ρ). Diagonalize ρ into independent Bernoulli modes
and multiply their parity means. The calculation retains
the opposite-pitch correlations and all active spectator
occupations. The store and spare paths bypass the turn.
This computes a consequence of the specified operations.
The next test constrains alternatives independently.

## What if the instrument chose different lifts?

Assume one reproducible linear unitary per turn on the four
seats at each pitch, taking k to R k. Assume the measured
free propagation is unitary on the same ports. A receiver
can compare an output with any basis seat on a parked reference
path. Calibrate the visibility and two relative phases so
the plus rates are (1 + Re z)/2 and (1 + Im z)/2 for the
complex transition z. [The detector](witness.py) supplies
these controlled paths. It uses no multi-stock sign input.

Measure free propagation Tₖ for one count at zero and the six
signed axial unit pitches. Also compare both ordered products
of flight and turn for each of the two half turns on these
same inputs. Each product uses the same turn at that pitch.
In Frobenius norm the error per four-by-four matrix is at most
8√2 ERROR. For each free matrix charge its full empirical
distance including this error from the explicit comparison
matrix Sₖ below. Call the maximum δ. Each empirical difference
of the ordered products plus two matrix errors and 2δ then
bounds the discrepancy with S on both sides.

Put h = π/8, M = iL₁, B = iL₂ and c = sin(√3 h)/√3.
The [law](LAW.md) gives the comparison family

    S₀   = cos(h) I − i sin(h) M,
    S±j  = cos(√3 h) I − i c (M + B ± Aⱼ).

For a pitch-independent competitor W and a specified ideal
turn U, set X = U†W. The ordered discrepancies with S are
the norms of [Sₖ,X] because U implements R exactly. Write
C(Y) = ‖[Y,X]‖² using squared Frobenius norm. Summing the
squared discrepancies over the seven settings gives

    sin²(h) C(M) + 6c² C(M+B) + 2c² Σⱼ C(Aⱼ).

Since C(B) ≤ 2 C(M+B) + 2 C(M), this is at least
min(sin²(h)/3, 3c², 2c²) times the sum over the five
generators M, B and the Aⱼ. They are anticommuting Hermitian
involutions. I, those five matrices and their ten distinct
pair products give sixteen orthogonal matrices. Indeed every
nonempty product of up to four distinct generators has zero
trace by conjugating by a generator that reverses its sign.
Every nonidentity basis matrix anticommutes with at least
one generator. These commutator norms therefore sum to at
least 4 ‖X−tr(X) I/4‖². The resulting lower singular bound
is .44188 after rounding down. An independent rank test
constructs the full stacked commutator.

Divide the combined discrepancy by this lower bound. This
bounds the distance from W to a scalar multiple of U. The
coefficient has modulus at most one by the trace inequality.
Replace each of two admissible unitaries in their
anticommutator by its scalar approximation, one at a time.
The ideal anticommutator vanishes for all scalar phases.
The two replacement costs enter twice. For fixed local turns
the resulting upper bound is .00687. A commuting pair of
unitaries on four seats has anticommutator norm 4.

## Could the turn vary with pitch?

Yes. The [counterexample](locality.py) uses the centred
propagation generator normalized by its positive energy,
Dₖ. This involution has anticommutator 2aₖ I with M,
where aₖ is the positive rest price divided by the energy.
Then

    Cₖ = (I + Dₖ M)/√(2(1+aₖ))

is unitary and Dₖ Cₖ = Cₖ M. Choose the turn
C(R k) C(k)†. It rotates the propagation exactly. The
intermediate charts cancel in a product, so the two half
turns commute as full spatial operations. Substituting these
ordered data into a pitch-independent inference would give
the false bound .00677. This control identifies a necessary
premise.

To measure the missing information, put a single stock at the
origin in each seat j and ask whether it stays at that address
under the turn. For arbitrary Wₖ taking pitch k to R k, the
return amplitude matrix is the mean W̄ over all 64 pitches.
If the four probabilities are pⱼ then

    mean ‖Wₖ−W̄‖² = 4 − Σⱼ pⱼ,
    ‖Wₖ−W₀‖² ≤ 2 × 64 × (4 − Σⱼ pⱼ).

The second inequality uses the two terms at k and zero in
the sum of squares. Replace the turn at each of the six
nonzero pitches by W₀ on both sides of the comparison. The
extra combined error is at most twice √6 times the square
root of the last bound. This gives .01945 for the sum of
the two orders at rest. The spread control gives no exclusion.
The interpretation requires the stated action on pitches
and common coherent calibration of the paths. It permits
arbitrary four-by-four mixing within each pitch.

For the specified construction the rest subspaces are exactly
preserved. If commuting restrictions on an invariant doublet
existed, the norm on that doublet alone would be 2√2. The
bound excludes such restrictions. It neither proves invariance
from counts nor identifies a continuum spin representation.

## Numerical and counting scope

The audit of the single-stock alternatives uses seed 1747.
Origin trials use seed 1753. Count all settings in the same
family as the price, motion and identity tests. Each simulated
marginal has 2³⁸ trials. [ERROR](../two_lane/counts.py) uses
a two-sided Hoeffding allowance over 65,536 entries with
total failure probability .01, plus 10⁻¹⁰ for numerical
effects. For an all-success origin record also bound the
loss by log(65536/.01)/2³⁸ plus that numerical allowance,
since (1−p)ⁿ ≤ exp(−np). Reserve sixteen extra entries for
these tail tests. The replay checks the budget. Diagnostics
test numerical errors against analytic reductions and direct
position propagation. The counting guarantee assumes those
numerical allowances and ideal supplied operations.
