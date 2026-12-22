# Can an interference measurement time one transfer?

Two neighbours have a receipt for the power crossing between them.
They can predict its magnitude independently from local interference.
If they combine two different signals too soon the prediction can
fail. One further comparison of the entrances resolves the ambiguity.

This is a finite result for [opposed triplets](law.py), on either
hand with the given echo service. The final law remains open.

## 1 · Substrate

In the [single exchange](THEORY.md) let u and v enter at the first
and second home. Let y and x leave at those same homes. A link
carries a unit phase z. In a common frame the comparison is

    (x, z y) = (n z u − i b v, n v − i b z u).

Here n = cos θ and b = sin θ. Consider the two calibrated settings
0 ≤ θ < π/2. Write N for the incoming sum of squared amplitudes.
The power that changes sides in the direction of the second home is

    J = |x|² − |v|² = |u|² − |y|².

The mesh uses a factor of one third on both N and J. It cancels
from ratios. In units of one adjacent range the center of this
allocation moves from |v|²/N to |x|²/N if N is positive.

### How fast can this allocation move?

Take the half turn of the same comparison on (z u,v), with angle
θ/2 instead of θ. Write r,s for the two resulting entries. Then

    J = n (|r|² − |s|²).

Apply the forward and inverse half turns to (r,s). The difference
between their first and second output powers respectively is
the stated J. Expanding in the entrances gives
n² (|u|² − |v|²) − 2 n b Im(z u conjugate(v)).
Thus |J|/N ≤ n. The bound is attained on the pair input space
by making either r or s zero. This statement does not require
that the sphere opens at either extremum.

### What can powers alone tell the observer?

The four powers place an independent bound on the turn. Let α be the
polar angle of (|u|,|v|) in the first quadrant and β the angle of
(|x|,|y|). The triangle and reverse triangle inequalities bound
cos β between |cos(α+θ)| and cos(α−θ). Consequently

    |α−β| ≤ θ ≤ min(α+β, π−α−β).

All intermediate values admit some relative input phase for this
pair. On many contacts these are necessary constraints. The phases
chosen to satisfy them separately need not give a single history.
Use the extrema of each polar angle over the measured power intervals
and intersect the resulting outer bounds. Include the whole quadrant
when both arguments could be zero. No fringe or echo time enters
the angle calculation after the reports have been matched.

## 2a · Observer measurements and effective quantum fields

The two homes each measure interference locally. They use power
differences with two relative phases separated by a quarter turn.
The results are B = conjugate(u) y and A = conjugate(v) x.
They compare only these complex numbers and the common calibration.

    R = (−Im(A+B), Re(A+B), n Im(A−B)).

The first component is b N. The other two are the real and imaginary
parts of 2 n r conjugate(s), by the half turn above. Together with
the difference of the two half-turn powers this gives

    ‖R‖² + J² = N².

In particular ‖R‖/N ≥ b. The fastest admissible allocation gives
equality. With b positive, fringes alone give N and |J|. With b zero
the first component vanishes. For example any single entrance
against a silent one then gives A = B = 0 independent of its power.

### Why adding both fringe reports can fail

Orient the two exchanges on the same link the same way, swapping
the two homes' readings for the reverse exchange. Each column of
the input matrix consists of its two complex entrances, in that
order. Let d be the magnitude of the determinant. Multiplying the
first row by z and applying the half turn changes no determinant
magnitude. For the two resulting rows r and s,

    ‖r‖² ‖s‖² − |〈s,r〉|² = d².

The missing term in the summed reading follows by expanding the
square of the difference of row powers. With sums over the two
comparisons it gives

    (ΣN)² − (ΣJ)² = ‖ΣR‖² + 4 n² d².

The correction vanishes precisely when the two input columns are
linearly dependent. The instrument measures d from the two incoming
columns alone. Its check uses a separate determinant implementation.
A change of the phase standard at either home, common to that home's
entrances, multiplies the determinant by a unit phase.

### How much extra information is needed?

Consider positive b and n and the four local complex fringe readings.
They determine each magnitude |J|. Two possible total magnitudes
remain, the sum or the absolute difference. In general they are
distinct and both occur. Set z to one. With c = cos(θ/2) and
s = sin(θ/2), the two input columns (c,i s) and (i s,c) both
give A = B = −i b/2. They give opposite advances n and −n.
Two copies of the first give total 2n. Replacing the second by the
other gives zero. This proves the need for additional information
for this local reader with arbitrary inputs. It does not apply to a
reader also given the launch and the history of the whole sphere.

In exact arithmetic one binary answer suffices. Subtract the two
individual identities from the summed identity. The sign of

    N₁ N₂ − R₁·R₂ − 2 n² d² = J₁ J₂

selects the sum or difference. If the product vanishes, either
answer works. The [reader](mixed.py) has the measured determinant
magnitude. It tests separately how much of this information the
decision needs. When the error interval crosses zero it keeps both
possibilities. An unresolved comparison needs its own indication.
Neither the comparison nor the interval identifies overall direction.

### Error bounds

For scalar rounding error e = 0.5001 × 10⁻⁶ the error in R has norm
at most 2√3 e. For positive b the error in N from the fringe meter
is at most 2e/b. Errors in squared lengths use the rule in
[the wave calculation](THEORY.md). For a product of two measured
vectors of lengths x and y with errors p and q, the dot product
error is bounded by xq + yp + pq. Square root intervals clip at
zero only after checking consistency. For the two candidate sums
of signed flows, take the interval sum and the range of the absolute
difference. The numerical allowances in the reader cover arithmetic
roundoff separately from detector rounding.

## 2b · Emergent consensus universe

The elapsed local span is one echo unit. Test the proposed interval
whose square is elapsed span squared less center displacement squared.
The two fringe reports and the entrance comparison predict the
numerator of this square, with denominator (ΣN)². With the Spindle
turn the same reports give that denominator. The Loom check also
uses the power bank. A silent seam gives no elapsed fraction.

The length for the combined center can exceed the sum of the two
unnormalized individual lengths. For positive weights this follows
from concavity of the square root of one minus squared velocity,
with equality only at equal velocities. Thus even a successful
measurement depends on which contributions the instrument follows.

### Could this be a sum of times on individual hops?

Suppose each part starts at a home. During one contact it either
stays for one tick or traverses one adjacent span at signal speed.
Give it elapsed interval one or zero respectively. Allow arbitrary
nonnegative portions and every assignment that reproduces the four
endpoint powers. At least |J| of the weight has to move. The largest
sum of these individual intervals weighted by the powers is therefore
N − |J|. It is attained by keeping the smaller of the opening and
closing allocations at each end and moving only the excess.

The measured center interval times N has square N² − J².
Subtracting (N − |J|)² leaves 2 |J| (N − |J|), strictly positive
for every nonzero transfer on the Spindle setting since n < 1.
Even perfect knowledge of which fraction went where cannot turn the
two definitions into the same clock. This excludes the specified
assignment to individual hops. A coherent body spread over several
contacts would need its own time comparison.

The comparison predicts a second bank of readings during a contact.
The two banks are functions of the same classical waves. It is
a consistency test of the chosen unitary and instruments. It gives
no autonomous ticking object, continuation of an identified body,
or proof that a metric using this interval predicts other probes.
A separate clock carried through several measured changes of speed
would test that further claim.
