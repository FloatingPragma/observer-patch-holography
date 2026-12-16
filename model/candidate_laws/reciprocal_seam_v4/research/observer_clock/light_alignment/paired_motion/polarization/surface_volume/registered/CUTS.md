# How do the missing routes affect a charge at rest?

**2a · On this refinement a specified charged preparation
retains a sharp rest frequency even with every registered cut.**
No limit of the entire spectrum on the irregular region is
assumed. This result is about a spectral measure seen by the
two named [observers](README.md).

[Fine addresses](sites.py) · [Bound](residual.py) ·
[Tests](test_registration.py) · [Regular band proof](../matching/THEORY.md)

## Two surfaces suffice to address one addition

Give a registered pair coordinates q = (h,l,r) in the
[measured basis](../RULER.md). Put n = L³. A fine point is

    x = n q + p + t,        0 ≤ pᵢ < n,
    d(x) = x₃ − (1+L²)x₂ − L x₁   modulo n.

The paid anchors p have d(p) = L+1 modulo n. For each p₁,
the map p₂ to p₃ is a permutation because 1−L² inverts
1+L². Use the three balanced base L digits of d(x)−(L+1)
as (t₃−t₂,−t₁,−t₂), starting with the least significant.
Choose the negative endpoint on even ties. There are L³
offsets. The inverse first recovers t from d(x), then q and
p from quotient and remainder of x−t. Thus all n³ points
per booking are distinct. The n² with t = 0 receive the
unchanged signed cost ±m. All others receive the balanced
zero contribution of the [matched terminals](../matching/README.md).

Store q₁,q₂ and the first two components of p+t at the left
mark. Use q₁,q₃ and components one and three on the right.
The joint reader can calculate the three digits. Each mark
needs at most (n+2L+2)² possible fine labels. This gives
area growth of the number of labels for fixed registration,
and n³ joint positions per report. The joint operations and
a test for a legal pair are supplied. This is a one-charge
address code. It does not compress an arbitrary filled array
of independently writable occupations.

Give each booking the same weight. Conditional on a column
with N permitted pairs, a terminal with b partners has
probability b/N. The singleton at report 20042 thus occurs
once among the 464 bookings of its column. Its partner occurs
22 times. This uses all bookings and obeys the
[necessary inequality](../matching/README.md#can-the-registered-aperture-supply-the-matching).
No equal endpoint frequency is assumed. The construction
requires agreement on the joint booking. Neither side alone
can choose which of several partners is present.

## All directions, including the failed placements

Try the usual 16 physical displacements. In frame f use
the attempted direction multiplied componentwise by f. A
step b changes the address by b in integer coordinates.
Recover its anchor as above. Keep the step exactly when
the booking stays fixed or follows a measured edge. Otherwise
use the [local reciprocal mirror](../frames/MIRRORS.md).
The reverse of a real step is admitted. On a miss, the
change of frame is determined by the physical direction and
missing set and is independent of the old frame. The earlier
proof of reciprocity applies without a smooth wall. For
L = 1 this is the earlier full eight-frame chart itself.

A proposed change of anchor Δ = t+b−t′ gives coarse carry
floor((p+Δ)/n) componentwise. The [counter](sites.py)
finds the number of paid anchors for each carry exactly.
One coordinate is uniform. The first and either transverse
coordinate are jointly uniform. Given both transverse
coordinates, there are L possible first coordinates if
p₃−p₂ = 1 modulo L, and none otherwise. Count triple
crossings by enumerating the first two boundary intervals.
Inclusion and exclusion then recover all seven nonempty
carry sets. Multiply each by the number of origin reports
without that route. This counts all misses, including
jumps across corners. Direct enumeration checks the method
through L = 5.

At zero offset the same procedure loses both orientations
of (0,1,−1) and (1,−1,−1) at the tested L > 1. The
shift L+1 was chosen after seeing this failure. In particular
a jump (L−1,−1,−L−1) can now leave (n−1,0,1) and a jump
(L−1,L−1,−1) can leave (L−1,n−1,0). The coarse carries
are precisely the two missing directions. The original
zero placement and the shifted results are checked together.
At each reported division every real leg of the registration
is represented after the shift. The multiplicities of these
legs need not agree. Retaining a path is weaker than proving
that its transmission has a nonzero continuum limit.

## The occupied reference exists

Write Q for the [kinetic transfer](../frames/MIRRORS.md),
D for its Hermitian two-rail block with Q below the diagonal
and Q† above it, P for the paid mask, and β = diag(−1,1).
In comparison intervals H = n D + n m β P. On each connected
component Q and Q† have just the two constant tags in their
kernels, by the nonnegative graph Laplacian argument. Every
point connects to its own paid anchor by steps along the
three independent digits. These steps use (1,0,0), (0,1,1)
and (0,0,1) and their reverses and never leave the anchor.
If Hψ = 0, the identity

    H β + β H = 2 n m P

forces Pψ = 0. The remaining zero condition makes both rails
constant on each component, hence zero. Reversing all frame
signs exchanges Q with Q†. Combine this permutation with
(a,b) ↦ (b,−a) on the rails to negate H. The finite positive
and negative spectra are paired and the reference fills
exactly the negative seats.

## Construct a witness in the actual finite bank

Use the positive periodic doublet at rest from the
[folded calculation](../matching/THEORY.md). Call its frequency
E, its retained norm fraction Z and its normalized leading
rail vector u. Either tag is allowed. At rest the vector
terms of the complementary inverse cancel in opposite pairs,
so E, Z and u do not depend on frame. In frame f let Dⱼ(f)
denote the regular symbol in that frame. Give every booking
and every anchor the same repeated column. Apart from overall
normalization its value at residue z = d(x)−(L+1) is

    w_f(z) = u − E Σⱼ≠₀ exp(2πijz/n) (n Dⱼ(f)−E)⁻¹ u.

Indeed the effective contact on the leading mode is E u
because D₀ = 0. Averaging the squared norm over residues
gives 1/Z. Each anchor has every residue exactly once.
The reference frame weights are equal. The negative
column follows by the sign reversal above.

Write the correction as A I + B X + i Γ·(f C), using the
[rail matrices](../matching/THEORY.md). The coefficients
A,B,C are real by parity. Every real leg acts exactly as in
the periodic equation. A miss replaces w_f(z′) by w_{rf}(z)
for a fixed sign change r. The constant term cancels.
Averaging the squared norm of this difference over frames
removes cross terms linear in f. The remainder is at most

    e² = (|A′−A|+|B′−B|)² + Σᵢ (|Cᵢ′|+|Cᵢ|)².

For each rail the positive step effects weighted by w sum to
W I/2 where W is the sum of step weights. The norm squared
of their row operator is at most W/2 when the inputs are
weighted by √w, since each effect is a contraction. Thus
with p(b,z) the fraction of missed attempts over all paid
anchors and reports, the normalized column ψ satisfies

    ‖(H−E)ψ‖² ≤ R² = n² Z W/2 Σ_b w_b mean_z [p(b,z) e²].

This is a norm bound on the actual finite operator. No
diagonalization of the full refined survey enters. The
[direct check](test_registration.py) forms both rails,
every frame and tag on a smaller pair of bookings.

## Why this bound vanishes

A nonzero jump Δ requires a digit near an end of its range.
There are O(L²) such residues per step, and both z and z′
then have a digit of magnitude at least L/2−O(1). Since
|Δ| = O(L), the conditional probability of a change of
booking is O(L/n) by the uniform coordinate marginals.
Consequently the mean miss fraction is O(1/n).

Here is a uniform pointwise estimate on those boundary
residues. Use the regular torus in the [band proof](../matching/THEORY.md)
with frequency points θⱼ = 2πj(−L,−1−L²,1)/n, and set

    F(θ) = (D(θ)−E/n)⁻¹,    F(0) = 0

on this grid. The correction is −E times a normalized
discrete Fourier coefficient of F. The frequencies are
separated by order 1/L. Within distance r ≥ 1/(2L) turns
of zero there are O(n r³) of them. At nonzero grid points
the norm of F is O(1/r) with r their torus distance to zero.
This follows from the simple neutral cone, E bounded and
n = L³. The same inverse on the continuous torus away
from an O(1/L) ball has third derivatives O(r⁻⁴), by
differentiating the inverse three times.

Take a third finite difference in j with increment 1, L or
L². Each translates θ by O(1/L) modulo 2π. Only O(1) terms
are within a sufficiently large constant times 1/L of zero.
They contribute O(L) to the sum of norms. Farther away the
bound on a dyadic shell is O(n r³ L⁻³ r⁻⁴). Summing those
shells also gives O(L). Fourier transformation multiplies
the coefficient by (exp(±2πi z increment/n)−1)³. For a
digit near either end choose the increment that puts that
digit first after the radix point. The other fractional
digits contribute O(1/L). The multiplier therefore stays
bounded away from zero. The same estimate holds for z′.
Every correction at a miss is O(L/n) = O(L⁻²).
Together these bounds give R² = O(n/L⁴) = O(1/L).

For any fixed half-width b > 0 the spectral weight outside
[E−b,E+b] is at most R²/b². Also Z → 1. The simpler
uniform leading column has distance √(2−2√Z) from ψ.
It therefore converges to the same spectral line at M.
A B launch has a limiting positive addition weight
(1+M/m)/2. This statement concerns what those preparations
resolve. The separate [lower bound](THRESHOLD.md) applies
also to orthogonal modes, including ones confined near
the surface.
