# Following the same release

**1 · The work and admission records predict which
receiver modes gain or lose an occupation.** The
test uses fresh copies at the reserved pitch. L
and R each compare their own launched and blank
copies. The transfer flag selects a whole bank,
leaving the positions unresolved.

[Apertures](bank.py) · [Work store](pointer.py) ·
[Price and error family](PRICE.md) · [Turns](rotation.py)

## What is inside a receiver?

At launch centre the [source packet](PRICE.md) on a
cube of side L₀/4. The source extends beyond the cube.
Use a translated copy of its spatial envelope restricted
to the receiving cube and normalized there. The sites
are symmetric about a half step. Summing the plane waves
in one coordinate gives the restricted overlap at integer
frequency difference r,

    (1/4) sinc(r/4)/sinc(r/L₀).

Take the product over coordinates and contract against
the source weights in amplitude. The [site check](test_bank.py)
performs the finite sum directly. In the internal
parities take (|+⟩ + iη|−⟩)/√2, η = ±1. In the original
two ends this is (w,−iηJw)/√2 up to phase. Both are
eigenmodes of the symmetry Γ in the [switch](WORK.md).
Since Γ takes the filled projector to its complement,
the blank on each fixed η subspace is I/2.

For each η measure the X positive and negative modes.
Also ask the Y positive question on separate copies.
On a forward transfer let s = +1 on L and −1 on R.
Subtract the blank and multiply by s. In the two-band
prediction the resulting rate is the squared projection
of the following spinor onto the chosen spin mode,

    Σℓ Cℓ Fℓ exp(i k_z D − i s e t/T)
        × [αℓ I − iη σ·y/(2e)] |X+⟩ / √(2A).

Here Cℓ is the normalized aperture overlap. The formula
comes from projecting the source parity onto the signed
energy and then onto the tap, up to a common phase.
The transverse terms sum to zero by reflection of
the aperture. The common stock fee gives a phase of
unit modulus. Measure (t,D) at (0,0) and at t = L₀
matched counts with D = ±s L₀/4. The four orthogonal
X readings count a part of the excess in each box.
They do not count every mode there.

## What survives a work record?

Tracing the translated store multiplies each pair
of energies separated by Δ by their amplitude overlap.
Integration over the shared part of the two cosine
profiles gives, for r = |Δ|/(2Λ),

    K(Δ) = (1−r) cos(πr) + sin(πr)/π   for r < 1

and zero otherwise. The replay retains this kernel
across the entire low band. Both source and tap
overlap the internal eigenvector. The omitted
amplitude therefore carries its squared weight.
Cauchy–Schwarz on the two normalized spatial profiles
bounds the omission by twice the maximum spill
10⁻¹⁴. This fits inside the rate padding.

For a separate forecast let δ be the price radius
plus .85 times the speed radius plus 2 × 10⁻⁹.
The matched momentum norm T|sin k| is below .85.
Thus δ bounds the operator perturbation at launch
in units per T. The opposite spectral subspaces
have separation above .39. For example, projecting
the perturbed positive band onto the original negative
one gives a Sylvester equation with forcing of norm
at most δ. Integrating between the two decaying
semigroups bounds this component by δ/.39. The same
holds with signs reversed. Normalization costs at
most a factor three since the projection has norm
at least √.5. Allow 3 × 10⁻⁹ each for source and
tap profiles, the former before normalization.
Duhamel's formula adds 512δ during flight.

The overlap K is also a mixture of time translations
with weights given by the squared Fourier amplitude
of the store. Its mean shift is zero by symmetry.
The variance is the squared derivative norm
π²/(4Λ²). On the retained band the full energy
width is below .036. Subtract the band midpoint
from the generator and I/2 from the measured
projector. The double commutator then has norm at
most .036²/2. Taylor's inequality adds at most
(π × .036/(4Λ))² to the probability error.
The [reader](reader.py) requires a flight allowance
below .01 before testing the count intervals.
The narrow store fails this resolution test.

## Two arrivals in the same box

Launch two packets on the same bank at pitches
+64 and −64, displaced so that the two forward
receivers coincide. Their Fourier supports are
disjoint. Give each release independent stores.
Use the normalized sum of both restricted carriers
in the common box, η positive and the two X taps.
Let M contain the two arriving amplitude columns.
For a fixed pair of store time shifts let P and Q
be their rank-one outer products. On copies with
launch flags i,j in {0,1} the joint occupation is

    det(I/2 + s(iP + jQ)).

The contrast p₁₁+p₀₀−p₁₀−p₀₁ equals |det M|².
When averaging, det P and det Q vanish for every
individual launch. Only the linear terms and the
mixed term tr(P) tr(Q)−tr(PQ) remain. Independence
allows the mean matrices in the mixed term.
The [mixture test](test_bank.py) averages the
individual determinants before comparing. The
forecast allows twice the single-launch error.
Indeed the joint contrast is a projection onto
the two selected modes in the antisymmetric product.
The disjoint input supports make antisymmetrization
an isometry with the normalized wedge convention.
Perturbing either input alone gives an effect on
that one input with spectrum in [0,1].

At depth eight on L the contrast is .0270730 to
.0270743. The independent alternative sums the two
assignments of distinct taps to distinct launches,
multiplying measured single excesses for each.
It gives .0135366 to .0135370. The comparison
excludes that factorization. Graded occupation
is part of this guide. A correlated alternative
can require other tests.

## Which charge and rotation?

On fresh copies couple the forward X positive,
η positive tap to initial fields f = ±1. With
occupation probability p and stock charge q in
thirds, the Ramsey hit probability is

    1/2 + p sin(φ_f)/2,     φ_f = ((f+q)²−f²)/108.

Take twice the hit change from blank and divide by
the measured occupation change. Enclose all endpoints
before applying arcsine. For |q| ≤ 3 the short branch
gives q = 27(φ₁−φ₋₁). The sign of the occupation
change converts stock charge to delivered charge.
The [exposed segment](WORK.md) has its own meter.

Take spatial half-turns about X and Y. Restrict the
internal lift to one common two-spin unitary on every
seat. The odd hopping blocks at ±π/2 along the axes
give the three Pauli matrices after normalization.
Each implements the corresponding half-turn by
conjugation. Any other such lift differs by a scalar
phase since the relative operator commutes with
all three matrices. The even term is invariant.
The orbital turns commute. Reversing the order
of the two lifted turns contributes −I on one
occupation, hence (−1)ᴺ on N occupations.

Coherently compare both orders with the receiving
frame turned as well. The blank has even N. Either
signed delivery changes the parity. The minus port
therefore fires on a delivered bank and stays dark
on the blank. Its joint rate with X negative after
the turns equals the original X positive occupation.
Bare address turns leave the minus port dark and
fail covariance. Recording the order separately
gives half the rate. This test assumes coherent
control over the whole bank and the cubic guide's
definition of rotation.
