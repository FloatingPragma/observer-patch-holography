# Does the excess work respond as the resting price predicts?

**The derivative test misses by about 0.35% at depth four
and 0.38% at depth three.** The field and current use one
comparison interval. Both charged signs give the discrepancy.
The finite drive is a phase threading a whole periodic
sample. A free recoil interpretation requires evidence that
this is the work of changing the momentum of one excitation.

[Settings](FLUX_PLAN.md) · [Drive and counters](flux.py) ·
[Integer check](certify.py) · [Geometry dependence](WEAK.md)

## Two independent readings

Multiply each material hop in the positive depth direction
by exp(iu) and each reverse hop by its conjugate. Keep the
field work and number reader fixed. Write E₀(u) for the
neutral ground energy in the balanced spin block and E₊(u)
for the ground in the block with one extra spin-up lower.
Use the block with one fewer for withdrawal. Let

    W(u) = E±(u)−E₀(u)        M = W(0)
    K = W″(0)                P = MK.

Complex conjugation reverses u. The analytic ground branch
near zero is even. The proposed relation
W(u)² = M² + c²u² + o(u²) therefore requires P = c².

For c² use the [first bottom transfer](../../FIELD.md)
at the degree-three AB owner. Its electric reading divided
by three is 1−9x/4+15x²/16, with x = c² on the stable
branch below .8. The reading −.25 in thirds, with absolute
error 10⁻⁶, gives .6666663–.6666671. This is a separate
field instrument. Applying its calibration to the periodic
sample assumes the same local update and interval.

| L | Rest work M | Neutral curvature | Charged curvature | K | Product P | Field value divided by K |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .012844840 | −102.200511 | −50.481769 | 51.718742 | .664318964 | .012890234 |
| 3 | .010681322 | −123.888000 | −61.711038 | 62.176963 | .664132181 | .010722085 |

Both ground energies decrease under the drive. The neutral
one falls faster. The relevant work comparison subtracts
the neutral change on the same clock. A removable gradient
with phases +.5, −.5 and zeros leaves all six energies
unchanged to 10⁻¹⁰. Concentrating the total phase Lu on
one link also preserves the uniformly driven spectra at
the measured thresholds. Both checks use direct
diagonalization. The change of basis is a product of local
number phases with the prescribed differences around the ring.

## Finite phase measurement

For u = 1/256 use 32 intervals. For u = 1/512 use 64.
Compare matched samples on the two arms. One evolves a
driven charged sample and an undriven neutral one. The
other evolves an undriven charged and a driven neutral
sample. The phase difference is −tΔ where Δ = W(u)−W(0).
Assume coherent ground preparation, inverse preparation
and equal calibrated preparation phases. This comparison
uses one total charge on each arm and cancels the common
store price. Preparation work and recovery overhead are
outside the reported holding energy.

The one-body derivative has norm c. The two number blocks
therefore bound the phase by (4L+1)c|u|t < π. Each home
uses independent real and imaginary quadrature counts
and the [disk radius](../../../read.py). Invert the
finite squared-energy prediction with no resting bin
as input. The [identity](Flight.lean) gives

    inferred price = (c²u²/Δ − Δ)/2.

| L | u | Hull across both homes and signs | Independent resting bin |
| ---: | ---: | ---: | ---: |
| 4 | 1/256 | .0128853–.0128898 | .0128445–.0128455 |
| 4 | 1/512 | .0128853–.0128936 | .0128445–.0128455 |
| 3 | 1/256 | .0107172–.0107202 | .0106805–.0106815 |
| 3 | 1/512 | .0107183–.0107243 | .0106805–.0106815 |

The bins disagree even at the smaller drive. A finite
difference can include higher powers of u. The following
independent derivative calculation excludes that explanation
for the entire mismatch.

## Enclosing the derivative

In a real occupation basis write H′ = iJ and H″ = D at
zero. J is real antisymmetric. For a normalized simple
ground vector g, energy E, solve on its orthogonal complement

    (H−E)y = Jg.
    E″ = gᵀDg − 2(Jg)ᵀy.

These equations follow by differentiating the eigenvector
equation with derivative −iy. Each charged doublet of the
[rest proof](../BOX.md) splits between the two opposite
spin-count blocks. Spin conservation and time reversal give
a simple ground in the measured block. The next energy is
at least the filled free energy plus a+3m−R there and
plus a+2m−2R in the neutral block. The filled free energy
is −4c Σ sin(πj/L) over j = 1 through L−1.

The [certificate](certify.py) reconstructs the forward
matrix in units c/2 by counting occupied bits strictly
between the exchanged slots. The two by two forward
coefficient is (−1,−s) in the first row and (s,1) in
the second at spin s. The backward term is its transpose.
Add the on-site bias 2 times the rail difference in the
same units. J uses the difference of the directed matrices
and D the negative sum. At κ = 1/12 the diagonal electric
entry for excesses rⱼ and total q is

    L = 3     (3Σ rⱼ²−q²)/162
    L = 4     (100Σ rⱼ²−25q²−11(r₀−r₁+r₂−r₃)²)/3840.

These follow by the nonzero Fourier values of the
up-owner Green function. They are 2/9 at depth three
and 5/16, 7/40, 5/16 at depth four.

Round both trial vectors in units of 2⁻⁴⁹ and divide
both integer vectors by the length of the first.
Call them z,v and the trial energy e. Using integer
matrix products and 192-bit balls compute

    ρ = ‖(H−e)z‖       σ = ‖(H−e)v−Jz‖.

The lower bound on the next energy exceeds e+ρ by
a verified distance d > .01. The spectral theorem gives
|E−e| ≤ ρ and, choosing the sign, ‖g−z‖ ≤ η = 2ρ/d.
With B = (2L+q)c bounding both derivatives, the error
of v perpendicular to g is at most

    b = (σ + ρ‖v‖ + Bη)/d.

Project the residual equation to obtain this bound.
The parallel component drops out of (Jg)ᵀv. Replacing
g,y by z,v in E″ costs at most
2B[η(1+‖v‖)+b]. Propagating both sectors gives
.6643189 < P < .6643191 at depth four and
.6641321 < P < .6641323 at depth three. These bounds
are at the declared price. Experimental uncertainties
in transferring a different price require a new enclosure.
