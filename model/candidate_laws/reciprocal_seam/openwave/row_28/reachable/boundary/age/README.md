# One late pulse gives its age and area share

**The six owners around observer 0 can infer how many free comparisons
they missed and the signed share of the chart that sent a pulse.**
One remote release suffices, with no simultaneous central launch.
The result holds for every finite closed c2 completion of the surveyed
Level 202 wiring, given exact means and a completed local calibration.
It uses the common c3 step convention and measures a count of comparisons
since a specific release. It supplies no elapsed time in seconds.

[Age and area decoder](read.py) · [Records](record.json) ·
[Finite precision decoder](rounded.py) · [Rounded examples](rounded.json) ·
[Scalar proofs](Age.lean) · [Checks](test_age.py) ·
[Two-launch comparison](../README.md)

## Observer and experiment

The rim of loop 2 includes observer 0 (1597151118). Its six owners
pool oriented electric changes against parking on matched copies.
Use the [measured ports and local comparisons](../../../light_area/collective/README.md).
Loop 0 is another unit circuit, disjoint from this rim. In general
let x be the receiving circuit of chart weight a. At a single
unannounced appointment, launch y by winding the boundary of a
nonempty patch excluding the receiving face, in either orientation.
These are commissioned initial field differences on matched copies.
The construction permits several components and does not establish
simultaneous bookings by distant observers. Adjacent contributions cancel on
internal seams. The initial magnetic change is zero. Continue the
free comparisons with no intervening write. Keep an uninterrupted
block of rim sums starting at an arbitrary later appointment.

Let C collect the oriented face boundaries, A the diagonal matrix
of corner counts divided by six, W the sum of its weights,
M = C A⁻¹ Cᵀ/9 and rₙ = xᵀEₙ. The [registered update](../../../../../SPEC.md#electric-seams)
gives E₋₁ = E₀ = y and Eₙ₊₁ = (2I−M)Eₙ−Eₙ₋₁. The backward
continuation is an algebraic reconstruction of the released pulse.

## Why the signal cannot repeat exactly

Lift any face potential f to the three original corners at each
owner, repeating values at merged corners. A side absent from C has
equal values on its two sides. Sum the three squared differences
around each owner. This counts every squared seam difference twice.
With nᵢ the number of original corners on face i,

    2‖Cf‖² = 3 Σᵢ nᵢ fᵢ² − Σₒ (fₒ₁+fₒ₂+fₒ₃)².

The nonzero eigenvalues of M are the generalized eigenvalues for
CᵀC against 9A. The identity puts each at most one. Equality
requires every owner sum to vanish. One owner with all three
corners merged forces its three entries to be zero. Across any
original gateway two known zeros then force the third at its
neighbour. Original wiring is connected. This excludes equality.

In both Level 202 surveys the owner 1597172482 reports two unserved
ports. These identify all three corners with face 14. The third port
starts an eight-link return path to observer 0. The [receipt](record.json)
checks agreement in both directions at every hop. This establishes
a path for the report without presuming delivery. The nine isolated
owners supply a separate check. The reachable witness suffices for
the strict upper bound on every completion under c2. At a complete
chart one can also exclude eigenvalue one in the visible subspace
by checking p(1) ≠ 0 for the measured annihilating polynomial below.

Every positive frequency in the rim record satisfies
m = 2−z−z⁻¹ for its phase multiplier z and 0 < m < 1.
The rational matrix M has every algebraic conjugate of m among
its eigenvalues. None is zero. If z were a root of unity, m would
be an algebraic integer with a positive integer norm strictly below
one. This is impossible. Thus no nonzero visible frequency is
periodic. A finite sum of distinct phases is periodic only if
each phase with nonzero coefficient is periodic, by the invertible
Vandermonde matrix. The stationary modes have zero overlap with
the circulation x. Finally the [inverse cross response](../README.md#every-disjoint-patch-leaves-a-detectable-contrast)
is −ab/W for a patch of signed weight b. It is nonzero, so the
scalar record cannot vanish identically.

## Recovering the missing comparisons

Use a separate local winding x with a known start. Its first 2d+1
scalar returns certify a degree d polynomial p with p(M)x = 0
and p(0) ≠ 0. A proposed polynomial is verified by measuring
‖p(M)x‖² as a linear combination of the [self-return moments](../../../operational_endpoint/read.py).
One may find it from the first dependent moment column. The replay
uses a chart proposal and checks the residual from the observations.

Write Z for a one-place shift of the record. Then

    Zᵈ p(2−Z−Z⁻¹) r = 0.

This recurrence has order 2d with equal nonzero end coefficients.
Any 2d consecutive values therefore fix the whole record in both
directions. The resting launch gives the reflection r₋₁₋ₙ = rₙ.
Test candidate delays starting from zero. At each proposed origin
compare the d values on either side of its reflection centre.
Agreement proves equality of the two entire records by reversibility
and the symmetric recurrence. Two centres would give a nonzero
period by composing reflections. Thus exactly one delay passes.
The search terminates for any finite true delay under the preparation
promise. The implementation accepts a maximum search budget.

With the inferred centre as origin, invert the first d polynomial
moments mⱼ = xᵀ Mʲ y. If p(t) = Σ pⱼ tʲ, the previous cross response
then gives

    b/W = Σⱼ₌₁ᵈ pⱼ mⱼ₋₁ / (9 a p₀).

The right side uses the local calibration, the receiving weight
and the single delayed signal. It needs neither the sender address
nor the chart total. A known unit launch fixes W. Different locations
can have the same weight or even identical histories.
[Lean](Age.lean) checks the corner algebra, the symmetry implication
and the scalar inversion. The spectral and measurement arguments
are given here.

## What the two complete spheres resolve

At each level the owners on face 1 at observer 0 take the local
calibration. The remote trial is either the largest other face or
all other even-indexed faces wound in reverse. The decoder receives
no appointment or patch list. These are simulated comparisons on the
registered charts, with the release, manifest and record hashes in
the receipts.

| Level | Calibration | Retained | Age recovered | Signed share | Sufficient decimal places for age alone |
|---|---:|---:|---:|---:|---:|
| 1 | 53 | 52 | 37 | 29/240 | 28 |
| 1 | 53 | 52 | 58 | −37/80 | 31 |
| 2 | 187 | 186 | 37 | 59/960 | 86 |
| 2 | 187 | 186 | 58 | −143/320 | 90 |

The last column is a conservative sensitivity check with exact
calibration. Each earlier sample is a linear combination of the
retained block. For each pair divide the absolute difference by
the sum of the two absolute row sums. The largest such ratio at
a false centre must exceed twice the error per retained reading.
Accept the first centre with all ratios within the error. This
protects the integer delay in these examples. The signed shares
in the table use exact arithmetic.

**Failure control.** Change the weights of a two-face comparison
to 2/9 each with one seam. Then m = 1 and the same record repeats
after six comparisons. Reversing the sign trades against a delay
of three. The control lacks the corner and strictness conditions.

## Fewer digits with a prior survey

A different calibration suffices even to recover **which** faces
sent each of these four pulses. Withhold the delay in the range
0 through 64. Allow every nonempty subset of the other faces,
all launched with the same orientation or all reversed. One advance
survey sends a unit pulse from the receiving rim. Every other loop
returns its signed readings to the calibration group. By symmetry
of the polynomial in M these are exactly the responses in the
opposite direction. Round those survey values to ten places.
For a fresh remote pulse retain the same number of readings as in
the table. Round them to four places on Level 1 and seven on Level 2.

For an age and orientation let U be the corresponding signed
calibration matrix, y the observed column, and ε a full last-place
unit for y plus one survey unit per possible source. A candidate
binary selection v must satisfy ‖y−Uv‖∞ ≤ ε. For any vector w,

    wᵀ(y−Uv) ≥ wᵀy − Σⱼ max(0,wᵀUⱼ).

If the right side exceeds ε‖w‖₁ the whole family fails. To certify
one specific selection, choose w whose positive columns are exactly
that selection. Any other vertex raises the lower bound by at least
minⱼ |wᵀUⱼ|. Linear programming proposes w. The reader rounds w
to integers and checks each inequality by integer arithmetic.
On Level 2 the smallest certified competing residual across the
two examples exceeds 4679 units of 10⁻¹⁰, against 1093 allowed.
This distinguishes the four tested releases against every alternative
in their respective menus, including mixtures of sites. It does
not prove every possible subset distinguishable from every other.
Here the fraction uses the recovered labels and calibrated chart
weights. No finite-precision calibration of this size is available
for Level 202.

## Scope

The [observed-sphere proof](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L28-L54)
requires physical areas on the vacuum horizon. These measurements
supply persistent sensitivity and a chart fraction. Neither the
proper length of a comparison nor the identity of the chart with
that horizon follows. Exact uniqueness over arbitrary delays gives
no uniform noise margin, since finitely many phases can recur
arbitrarily closely.

Run from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.reachable.boundary.age
d=model/candidate_laws/reciprocal_seam/openwave/row_28/reachable/boundary/age
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m "$m.rounded" | diff - "$d/rounded.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Age.lean")
~~~
