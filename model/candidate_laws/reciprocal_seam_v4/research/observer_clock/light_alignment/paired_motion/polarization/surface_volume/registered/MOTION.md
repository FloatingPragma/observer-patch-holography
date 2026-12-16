# What does a charge crossing a shared face measure?

**2a · The limiting response of the registered construction
determines a rest term from motion alone.** The two oblique
faces test the axial prediction. The argument below proves
a local limit before a packet reaches a third booking.
The [rest test](CUTS.md) concerns the whole aperture.

[Settings](CROSSING.md) · [Prediction](PREDICTION.md) ·
[Position calculation](crossing.py) · [Independent wave sum](observe.py) ·
[Rotation constraint](turns.py) · [Finite controls](finite.py)

## Crossing a real contact

Use the all-positive frame, with fine locations
((x+½)/n−½) F, adding the half in each coordinate. The ruler
has row basis F. In a region where every proposed move is
open, the limiting generator acts on two rails and two tags,

    K = −i c Γ·∇ + B,     B = b β + e X,
    c = 3π/64,     b = m/(1+m²J²),     e = m J b,
    M² = b²+e².

Here J is the [neutral integral](../matching/THEORY.md) and
m the positive paid terminal coefficient. A common energy
offset relative to the store is zero by this construction.
The measured probabilities have a different interpretation
if that reference changes.

To verify the local limit, take a smooth compact packet φ
solving i∂ₜφ = Kφ. The squared equation is the wave equation
with mass M and speed c. Its solutions propagate at most
distance ct. This follows by integrating the local wave energy
over a backward cone. The outward flux is bounded by c times
energy density by twice-product ≤ sum of squares. For as long
as the cone avoids all cuts, sample φ on the fine sites and
multiply it at residue z by

    I + C(z),     C(z) = −Σⱼ≠₀ exp(2πijz/n) (n Dⱼ)⁻¹ T(0).

Use the notation of the [band proof](../matching/THEORY.md)
at zero pitch. The identity n H_count (I+C) = T(0) on
constant columns holds exactly. The zero harmonic receives
the contact term T(0) and each other harmonic cancels it.
The mean squared norm of C is O(1/n) by the inverse-square
shell bound. This estimate also holds on every fixed union
of complete bookings because each contains every residue
equally often.

Apply the same generator to the sampled product. The term
where only φ changes gives −i c Γ·∇φ with O(1/n) Taylor
error by the neutral first derivative. Terms containing
C times a first difference of φ, after multiplying by n,
have norm O(1/√n). The time derivative of Cφ has the
same bound. Since T(0) tends to B, integrating the residual
in time proves norm convergence for each fixed duration.
Normalize sums with volume element |det F|/n³. The initial
correction itself tends to zero. Approximation from inside
a slightly larger cone and unitarity extend the comparison
to the normalized ball windows used here. The resulting
amplitudes have no promised rate for a sharp window.

Each tested movement changes a single integer coordinate.
The two centres are at distance d/2 on opposite sides of
the face midpoint along its normal, with d = c in one
comparison interval. A ball has radius a d. At time t
every point reached is at most c(½+a+t) from the midpoint.
This is smaller than the nearest other face distance
minᵢ 1/(2‖F⁻¹[:,i]‖), over .327, for every test.
The digit cut moves the faces by only O(L/n). Thus for
large L a step in the required region either stays in a
booking or crosses just that real link. This proves the
claimed local transfer on the irregular bank.

## Missing route control

For a missing direct edge, propagate the source forward
and receiver backward for t/2 each. At either end a third
booking can be reached only after moving a projected distance
at least .327−c(½+a)−O(L/n) along one of the six oriented
face normals. This is strictly larger than ct for the
settings used. The same holds for the far side of the
starting booking. A jump directly to the intended other
booking is forbidden.

For completeness, first close every exit of the starting
booking. Conjugate its finite generator by exp(λ ν·x_phys)
for unit direction ν. Only actual translations change. For
each rail, the weighted row and column sums of the **positive
effects** with extra coefficient |ν·y| are at most 2c I.
Pair opposite displacements, use their complementary effects
and bound Σ w |ν·y|/2 by √(Σ w Σ w(ν·y)²)/2 = 2c.
At the receiver end the reversed steps give the same bound.
Removing any subset preserves the inequality. Factoring
through the square roots of these effects therefore bounds
the conjugation difference in norm by 2c λ exp(λ/n).
The weighted propagator grows at most exponentially at this
rate. Taking λ = √n makes the amplitude at the other exits
exponentially small in √n through t/2. Comparing closed and
actual evolutions by the time integral of their difference
costs at most a further O(n) factor. Only sites with at least
one open edge to a third booking can change their mirror test.
Thus the two half evolutions stay in disjoint bookings up to
vanishing norm. This explains the zero predictions even if
the other cuts support rapid motion along their walls.

## The detector does not need the occupied background

Use a source orbital s and an isolated reference. Replace s
by the first output of a balanced split of one stored lower
and one vacancy. The reference keeps the other output. The
previous occupant of s, including correlations, goes to
storage. Retain every outcome. On a receiver orbital v mix
with the reference using opposite phases on two fresh copies.
The difference of occupancy probabilities is the chosen
quadrature of ⟨v|exp(−itH)|s⟩. Indeed the cross covariance
with the reference starts at s with magnitude ½ and evolves
linearly. All other terms cancel. The simulation averages
complementary spectator fillings so each exit has probability
(1±quadrature)/2. A fixed filling can change the mean of the
two probabilities while preserving their difference.

This charge comparison samples both energy signs. Attribution
to the positive addition channel uses the paired sign spectrum
and the reference of the [store experiment](WORK.md). The
balanced split, coherent reference, ability to address a ball,
rotations of the analyser and occupation reset are apparatus
assumptions. The store test accounts for the active transfer.
The two tests do not price manufacture of those instruments.

## Inverting the wave response

Use units d = c = 1 for the following integrals. Take disjoint
balls of radius a with unit centre distance, equal constant
amplitude and unit norm. Their normalized autocorrelation at
separation r is W(r) = 1−3r/(4a)+r³/(16a³) through 2a,
then zero, by summing two spherical caps. Write

    f(ρ,d) = ∫ from |d−ρ| to 2a of r W(r) dr

on the intersecting interval, zero elsewhere. Here d can
vary near one while taking the derivative. The transfer
matrix at unit distance is

    A I + N Γ·ν − i S B,      A = ∂ₜ S,     N = −∂_d S.

S is the paired matrix element of sin(t√(−Δ+M²))/√(−Δ+M²).
The massless retarded kernel is the spherical measure
δ(t−ρ)/(4πρ), as can be checked by its Fourier transform.
Angular integration gives S₀ = f(t,d)/(2d). The first
correction is −M² S₂ with

    S₂ = ∫₀ᵗ ρ f(ρ,d) dρ /(4d).

Indeed the spacetime convolution of two such measures is
1/(8π) inside the cone. At distance ρ the two radii must
sum to t and the first ranges from (t−ρ)/2 to (t+ρ)/2.
The angular Jacobian gives 1/(8πρ) times this interval
length. This also fixes the normalization independently of
the [earlier failed check](PREDICTION.md).

For the full position replay the interior kernel is
−M² J₁(z)/(4πz), z = M√(t²−ρ²). Here J₁ is the Bessel
function. Substitution of its power series gives the first
coefficient above. Each additional power of t²−ρ² cancels
the preceding mass term since the wave operator on power j
in the interior gives 4j(j+1) times power j−1. Together
with the wave front this solves the initial value problem.
The independent momentum replay subtracts the analytic free
front and integrates the remaining radial terms. With p the
radial wave number the normalized ball density is
6a j₁(ap)²/π. The angular factors are j₀(pd) and p j₁(pd)
for the scalar and normal derivative, where j denotes a
spherical Bessel function. The remaining tail beyond P = 4096π
is small. For p ≥ P use |j₁(ap)| ≤ 2/(ap), |j₀(p)| ≤ 1/p,
|p j₁(p)| ≤ 2 and √(p²+M²)−p ≤ M²/(2p). These bound each
subtracted integrand by 1/p⁴ at the stated radii and times.
The position and momentum checks include numerical integration
error in their comparison.

The [reader](predict.py) uses the polynomials S₀,S₂ and
their two derivatives. In the interaction expansion around
the massless unitary, a term of order k has norm at most
(Mt)^k/k!. The remainder after k−1 terms has the same bound
by retaining the exact unitary in the final integral. The
real coefficients are even and the imaginary coefficients
odd for the chosen probes. Thus use (Mt)⁴/24 for the real
forecast and (Mt)⁵/120 for the imaginary one.

The two negative imaginary readings on h are b S and e S.
Start with 0 ≤ M ≤ .035. Divide the two count intervals
including the odd remainder by the interval for S₀−M²S₂.
Take the range of their Euclidean length and intersect with
the preceding range. Five iterations suffice for the
reported precision. S stays positive on all three apertures.
The two other faces then use the full box of possible b,e
and the range of M². Their directions are calibrated using
the neutral response. The whole inference assumes the
two-rail continuum equation and its offset reference.

## Do four resolved channels require a spinor action?

The [rotation test](turns.py) measures all entries of the
three transfer matrices on separate copies. Divide the
traceless Hermitian parts by their normalized Hilbert-Schmidt
norms and orient each by the neutral arrival. Invert the
three measured normals to get three derivative matrices.
Normalize the negative anti-Hermitian part divided by i
on the first face to get a fourth matrix. This reconstructs
the mass **direction** without specifying its two coefficients.

Use ‖A‖² = tr(A†A)/4. A component error p gives a complex
matrix error at most 2√2 p. Orthogonal projections do not
increase it. Dividing by the norm costs at most twice that
error divided by the observed norm. The inverse normals
propagate these bounds by their absolute entries. Denote the
four resulting matrices by Gⱼ with radii rⱼ.

Test X and Y half turns as **any** four by four unitaries
within this resolved space. They must preserve the rest
direction and implement the usual signs on the three measured
derivatives. The tolerated residual on each Gⱼ is 2rⱼ.
The supplied Pauli half turns V satisfy these inequalities
and anticommute. For any other admissible U, the commutators
of V†U with Gⱼ have norms at most 2rⱼ plus the measured
residual of V. Divide the Euclidean length of these four
bounds by the least singular value of A ↦ ([Gⱼ,A])ⱼ on
traceless matrices. This bounds the distance of V†U from
a scalar. Replacing the scalar by a phase costs at most
a factor √2 by unitarity. Call the resulting bounds δₓ,δᵧ.
The average common exit probability of the two opposite
orders is ‖UₓUᵧ+UᵧUₓ‖²/4 ≤ (δₓ+δᵧ)².

The bound is below .0000024 at both homes. Commuting turns
would give one. Dropping the third spatial comparison
admits a commuting rival. On ideal readings the product
i G₁ G₂ G₄ commutes with the three kept matrices, anticommutes
with the omitted one and reverses sign under the Y half
turn. Multiplying the X action by this product makes it
commute with Y. The code checks this competing action.

This inference fixes a projective sign for rotations that
act within the same four resolved channels. The free tag
representation was supplied. The test does not measure a
physical rotation of the whole irregular boundary. Unseen
degrees of freedom or moving to a different frame can change
the conclusion, as in the [frame control](../frames/MIRRORS.md).
