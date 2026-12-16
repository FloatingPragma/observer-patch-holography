# What survives the refinement of two matched surfaces?

**2a · Free charged propagation.** On the regular extension below
each plane wave of fixed physical pitch has a limiting addition
line with nonzero weight. In the frequency unit of one comparison
interval there is just one positive doublet and the opposite
vacancy doublet at bounded energy per fixed pitch. The argument
also excludes other low valleys. The free charged line is isolated
from the extra charged pairs at all five tested pitches.

[Experiment](README.md) · [Band calculation](bands.py) ·
[Integral](limit.py) · [Scalar identities in Lean](Matching.lean)

## Which pairs carry a price?

Use the [paired ruler](../RULER.md) and [uniform motion](../LIMIT.md)
with both orders allowed, one copy, and a positive integer L.
There are n = L³ steps per unit length along a unit displacement
and n matched counts per comparison interval. A plane mark (h,l)
and another (h,r) with the same h give an address x = (h,l,r).
Take the following difference modulo n.

    d(x) = r − (1+L²)l − Lh.

Only the pairs with d = 0 receive the signed terminal energy.
For each fixed h this is a perfect matching of the two periodic
lists. The inverse multiplier is 1−L² since their product is
1−L⁴. Thus there are n² priced addresses among n³ possibilities
in the period. Every step updates the two planar marks together
and adds its own difference to d. The period is repeated in all
directions. A site with zero price still carries a charge.

Let u = π/64. Each neutral phase gradient θ is dual to integer
steps b. The physical displacements are y = b F with the row
basis F in the ruler. Keep the 16 weights w equal to u times
their original multiplicities. On the two rails write X for
their interchange and β = diag(−1,1). Use a two-component tag.
The three derivative matrices Γᵢ have upper right block iσᵢ
and lower left block −iσᵢ. These five Hermitian matrices
anticommute in pairs and square to the identity. Define

    R(θ) = Σ w sin²(b·θ/2),     V(θ) = Σ w y sin(b·θ)/2,
    D(θ) = X R(θ) + Γ·V(θ),     s(θ)² = R(θ)² + |V(θ)|².

Then D² = s² I. The full single-charge generator per count
is D plus m β on d = 0, where m is the measured positive
terminal coefficient. Off that set the two electric changes
cancel. In particular no per-count coefficient depends on L.
The holding and comparison operations are those specified in
the [experiment](README.md). The measured low line need not be
given by averaging the diagonal terms.

## Exact elimination of every other wave

For physical pitch k take θ = F k/n. In reciprocal integer
coordinates the other waves that couple to this one are

    θⱼ = θ + (2πj/n)(−L,−1−L²,1),     0 ≤ j < n.

This follows by expanding the indicator of d = 0 in characters.
Use comparison intervals throughout the rest of the argument.
Writing Dⱼ = D(θⱼ), the diagonal kinetic blocks are nDⱼ.
The electric term between **every** pair of blocks is m β.
Let v be the contact contribution m β Σⱼ ψⱼ. For an eigenvalue
λ below the first nonzero folded frequency in absolute value,

    ψⱼ = −(nDⱼ−λ)⁻¹ v    for j ≠ 0,
    G(λ) = Σⱼ≠₀ (nDⱼ−λ)⁻¹,
    T(λ) = (β/m + G(λ))⁻¹,      v = T(λ) ψ₀,
    (nD₀ + T(λ)) ψ₀ = λ ψ₀.

Indeed the first equation summed over j ≠ 0 and the definition
of v give the second inverse. Where both inverses exist ψ₀ = 0
forces all entries to vanish. Write G = a I + C in the five
matrices, where C has no β component. Then

    T = (−a I + C + β/m) / (|C|² + 1/m² − a²).

Here |C| is the length of its coefficient vector. Thus |a| < 1/m
suffices for the inverse. The two eigenvalues of H = nD₀+T
are its scalar part plus and minus the length of its vector.
Each has multiplicity two, since the matrices are traceless and
the β component is nonzero. Moreover

    G′ = Σⱼ≠₀ (nDⱼ−λ)⁻² ≥ 0,        H′ = −T G′ T ≤ 0.

Each ordered eigenvalue μ of H can cross the increasing line
λ only once in this window. At zero they have opposite signs.
For a unit initial vector in either eigenspace at a crossing,
the omitted squared norm is the expectation of T G′ T. The
full squared norm is 1−μ′. To see the scalar factor even on a
doublet, differentiate H P = μ P and multiply on the left by
the projector P. This yields P H′ P = μ′ P.

The eigenvalues at opposite crossings have opposite signs,
equal normalization factors and complementary projectors on
the initial four components. Indeed a is odd and C is even
in λ. For the positive root let t be the unit vector in the
direction of the vector part of H. The low weights of a B
launch and a normalized A+B launch, each with first tag, are

    (1+t_β)/(2(1−μ′)),      (1+t_X)/(2(1−μ′)).

These include the probability of entering the empty band. The
total weight of all other bands outside the two low doublets
is 1−1/(1−μ′) for either launch.

## Why no low valley escapes this calculation

On the integer frequency torus s vanishes only at the origin.
Every primitive step occurs and every term of R is nonnegative.
At zero, V(F p) = c p + O(|p|³), R(F p) = O(|p|²), with
c = 3u by the second moment. By compactness, s is bounded
below by a positive constant times torus distance to zero.

In units of one full turn, distinct characters above are
separated by at least 1/(2L) in the maximum norm. Apply the
following argument to their difference j modulo n.

* If L does not divide j, the second plus the third coordinate
  equals −j/L modulo one and has distance at least 1/L to zero.
* For j divisible by L but not L² use −j/L² in the first
  coordinate.
* For nonzero j divisible by L² use j/L³ in the third.

For any translated orbit choose the closest wave to zero as
index 0. Every other wave is at least 1/(4L) from zero.
Packing disjoint cubes shows at most a constant times n r³
points inside distance r for r ≥ 1/(4L). Summing on dyadic
shells therefore bounds the mean of s⁻² over the remaining
waves by a constant and its contribution within distance r by
O(r). In particular minⱼ≠₀ n sⱼ grows at least as L². Uniformly
on every fixed bounded λ interval, G′ has norm O(1/n).
Since a(0) = 0 this gives a = O(1/n) and T bounded there.

Any bounded eigenvalue now requires n s₀ bounded by the
reduced equation, since D₀ multiplies norms by s₀. Hence
θ₀ = O(1/n), giving bounded k after choosing a representative.
This step checks the entire reciprocal torus. It would fail
if only waves initially close to zero were considered.

## The effective frequency

The orbit averages tend to uniform torus averages. On a
Fourier monomial of fixed nonzero integer index b the mean
is zero unless

    −b₁ L − b₂(1+L²) + b₃ = 0 mod L³.

This nonzero polynomial has degree at most two and eventually
has absolute value strictly between zero and L³. The same
zero mean holds for translates. Uniform trigonometric
approximation gives the result for continuous functions.
For D/s² omit a ball at zero and use a continuous cutoff.
The omitted mean tends uniformly to zero with the radius
by the shell estimate. The continuum integral obeys the
same estimate. The odd vector integrates to zero. Consequently

    G(λ) → X J,       J = mean over the torus of R/s²,
    T(λ) → (m β + m² J X)/(1 + m² J²),
    nD₀ → c Γ·k.

These limits hold uniformly on bounded k and λ. The two
limiting eigenvalues have opposite signs. On any window with
endpoints beyond them, continuity and monotonicity now give
exactly one crossing on each side for sufficiently large L.
Their frequencies and norms satisfy

    M = m/√(1+m² J²),     E(k) = √(M²+c²|k|²),
    λ± → ±E(k),           1−μ′ → 1.

In particular the positive B weight tends to
(1 + m/((1+m²J²)E))/2, at least one half. For any fixed
observation interval the total contribution of the other
positive bands vanishes, since their summed weights vanish.
The same reasoning applies to fixed packets of bounded
momentum by integration. A packet can spread. Stability here
means a surviving charged spectral line. In the limiting
equation the three velocity matrices transform as a vector
under common tag rotations. Both residual matrices are
spatial scalars. This is a supplied spin representation.

## Does the choice of digits set the limiting mass?

The same conclusion holds for any linear matching
r = A l + B h modulo n with A invertible and with distinct
reciprocal characters separated by at least δ n^(−1/3) turns
in the maximum norm, for some fixed δ > 0. Here n can follow
any sequence tending to infinity. The shell estimates are
unchanged up to constants. For the averaging step suppose a
fixed nonzero integer frequency b had nonzero average for
infinitely many such subgroups. The character sum then puts
all n points on b·θ = 0 modulo 2π. This fixed set intersects
the unit cube in finitely many planes. Disjoint cubes of side
δ n^(−1/3) about the points have total volume δ³. They lie
in a neighbourhood of these planes with volume O(n^(−1/3)),
a contradiction. Translation of a subgroup changes only
the phase of the average. This proves the same limiting J,
speed and mass throughout this class. The flat rule fails
the separation hypothesis. The proof makes no claim that
separation is necessary or that the sparse survey realizes it.

## Separation from additional pairs

The constant J is positive. One coarse upper bound is
J ≤ 3/u. For the proof set r = R/u and v = V/u. If r ≥ 1/2
then r/(r²+|v|²) ≤ 2. Otherwise the three primitive steps
and their reverses give |θ₁| ≤ π/3 and |θ₂|, |θ₃| ≤ π/(3√3).
For the latter use sin²(θᵢ/2) < 1/12 and convexity of
arcsin on [0,1/2]. Every phase has absolute value at most
(1+2/√3)π/3 < 3π/4. Thus sin(t)/t ≥ 1/4 there.
Writing θ = F p, the second moment gives r ≤ 3|p|²/2
and v·p ≥ 3|p|²/4, whence the ratio is at most 8/3.
The limiting value at zero is taken by continuity.

For m = 1/36 the bound gives M > .01409 and E(k) < .03917
for |k| ≤ 3/16. The charged free Fock construction fills the
negative doublets. Every additional particle and hole costs
at least 2M, so the first same-charge sector above one addition
starts no lower than 3M > .04227. At fixed momentum the
limiting one-charge doublet is isolated. The uniform exclusion
of other valleys also implies that the finite minimum tends
to M. Otherwise a sequence below M by a fixed amount would
have a bounded pitch subsequence contradicting the limit.
An analogous statement holds for vacancies. These claims are
for the isolated free construction. Gapless neutral radiation
or changes of the occupied-order rule require a new analysis.

## How the numerical bracket is made

The [calculation](limit.py) uses 128 shifted nodes per axis.
Put z = (r²+|v|²)/24². The same compression by the positive
step effects as in the [mirror proof](../frames/MIRRORS.md)
gives 0 ≤ z ≤ 1. For p = 32 put sin t = √z and use

    q(z) = (sin(p t)/(p sin t))⁴.

This is a polynomial of degree 2(p−1) in z by the sine
recurrence and parity. It lies between zero and one and
q(0) = 1. The lower integrand (1−q) r/(r²+|v|²) is a
trigonometric polynomial since the denominator cancels.
Add 3q for an upper polynomial. Each frequency in each
axis has magnitude at most 4(p−1) because every step
component is 0 or ±1. The shifted grid averages both
polynomials exactly in real arithmetic. Divide both means
by u. This bounds the integral without replacing a singular
sample by a fitted value. Floating-point evaluation is
numerical. The strict separation above uses the analytical
bound alone.
