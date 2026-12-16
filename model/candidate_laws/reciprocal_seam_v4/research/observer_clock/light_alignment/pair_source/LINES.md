# Which occupied line stays stationary?

**The lowest local contact price is absent from the stationary
readings of the complete open guides.** At f = 0 and on the
all-zero preparation the first two contact exposures coincide.
The two complete guide readings separate them.

[Apparatus and source](README.md) · [Receiver](stationary.py) ·
[Independent propagation](test_stationary.py) · [Blank test](BLANK_PLAN.md)

## Why the moving comparison needs a second test

On the alternating preparations use the [moving launches](../REFERENCE.md).
The lower branch at pitch π has zero current. Its interior
A price reaches the low contact value. This follows by taking
P = I in the two-visit product, which then squares A.
The two arms reproduce the predicted arrival deposits at
.04, .125 and π, with incident weights 1/5 and 1/3 respectively.

A stationary line saturating that A floor would have to be
in the low subspace at every occupied A pair. In particular
it would be an eigenvector of A and therefore of B if it
returned after BA up to a phase. B has two distinct waiting
prices 0 and 2d. Neither coincides with a bulk eigenprice
r ± w modulo 2π here. An isolated end is outside the A low
subspace. A B bulk eigenvector must vanish at both ends.
The first A pair then vanishes since both components of its
low vector are nonzero. Its B neighbour vanishes by the same
argument, and so on. This excludes the saturated stationary
line throughout either finite arm for these alternating fields.

## Use only blank frequencies

Use the [same source and counts](README.md). Hold one arm fixed
at its root. On the other let U = BA. The pump comparison
recovers m(n) = ⟨0|Uⁿ|0⟩ at its root, with the other arm
and the paid connector contributing unity. The calibrated
gain is .4. The open ends take their scheduled waits.
For a true stationary input the two live means can differ.
Their average is the price here. The switch away from A
pays the difference and the return switch recovers it in
mean. No assumption of equal instantaneous prices enters.

At the beginning of a selected sweep insert a sign operator
O. The switch control is the full exchange on each pair of
the chosen matching. On a single charge its expectation
gives the exchange price g(1−⟨O⟩). To measure the alternating
field use the sign of the position parity. On the zero
background ask instead whether the lower crossed each cut.
Each crossed cut contributes 9/108. A sign on one holder
separately measures its occupation. To probe B, insert the
sign immediately after A. Its operator in the sweep input
frame is A†OA. These are supplied coherent controls on
separate trials. Keep the corresponding electric writes.

For i,j = 0 through 63 measure

    T(i,j) = ⟨0|U^(i+1) O U^j|0⟩.

The extra sweep permits the B comparison with forward
operations only. Use eight blank frequencies per entry.
This design is expensive. The quoted tolerances below are
calibration requirements for calculated rates. The smaller
[binomial experiment](README.md) covers the contact only.

## Filter and uncertainty

Let X have columns Uʲ|0⟩ for j from 0 to 63. Recover
G = X†X and H = X†UX from m(j−i) and m(1+j−i), using
complex conjugation for negative indices. The assumed
dimension cap n is the arm length on the selected word.
Use the leading n eigenvectors of G divided by the square
roots of their eigenvalues as columns of V. Candidate nodes
are the eigenvalues of V†HV projected onto the unit circle.
For node z choose the least Euclidean norm coefficients c
with Σ cⱼ zᵢʲ equal to one there and zero at all other
candidate nodes. No simulator eigenvector enters this fit.

The following bounds apply with the printed settings and a
per-frequency allowance ε. They are numerical sensitivity
bounds. The implementation uses double precision for the
matrix operations. It allows e = 15ε + 10⁻¹² on each complex
entry, covering four errors per quadrature divided by .4.
Let L = Σ |cⱼ|. With hats for inferred matrices compute

    σ² = λₙ(Ĝ) − 64e,    h² = Re(c†Ĝc) − eL²,
    r = (‖(Ĥ−zĜ)c‖ + 16eL) / (σ h).

The matrix error has norm at most 64e. Positive σ certifies
full span and bounds the smallest nonzero singular value of
X from below. The error on the residual vector before dividing
by σ is at most 2√64 eL. Hence r bounds the normalized residual
of Xc, and some eigenvalue of U lies within r of z. Disjoint
disks account for all n eigenvalues. Divide r by the distance
to the nearest other disk to bound the unwanted norm fraction η.

Contract T on both sides with c, using the transpose on the
left. Divide by the same expression with the identity sign.
The outgoing row and incoming column have equal norms and
equal spectral weight fractions by unitarity. The off-mode
terms in the numerator cost at most 2η+η² in normalized units.
The denominator has modulus at least 1−2η², with at most η²
from other modes. The ratio error is bounded by

    (2η+2η²)/(1−2η²) + (1+|ratio|)eL²/(|denominator|−eL²).

The code rejects unresolved spans, disks, denominators or
lowest lines. The last six ordinary comparisons, at sweeps
128 through 133, remain unused until the forecast. All
complex errors are below 10⁻¹¹. Direct diagonalization on
independent copies checks the work, phases and local hits
for every line. Removing exchange leaves only the root
response and fails the span check.

## Lowest mean work in radians per continuing write

| Blank | Ten holders | Six holders |
| --- | ---: | ---: |
| f = −1 | .01371657 | .01371115 |
| f = 0 | .04011721 | .04006957 |
| f = −2 | −.01406121 | −.01406662 |
| f = 1 | .06514868 | .06502205 |
| All zero | .13736232 | .13330952 |

At ε = 10⁻⁹ the largest half-width is below .000020.
The two lengths remain tied at that precision for f = −1
and −2. At ε = 10⁻¹¹ the intervals separate on all rows.
These are charges in different arms with different available
lengths. Their ideal generators depend only on length and
the specified electric preparation. The comparison by itself
does not estimate a physical finite-volume correction.

At zero background the ten-holder line puts probability
.512135 at the root and about .0000051 at the far end
before A. Its field contribution averages .062523 and
its exchange contribution .074840. The [cost of separating
the two reports](FIELD.md) provides a direct explanation for
the preference for the root in this preparation. There is
no independent evidence here of a free propagating electron.
