# Can first arrival strengths put the observers in three dimensions?

**No assignment of three-dimensional positions fits the
inverse-square comparison on any of the four prepared
v5 guides.** This remains true if every end can change
its own sensitivity and source strength. The test uses
only first arrival frequencies. No length in links is
treated as a physical ruler.

[Question](PLAN.md) · [Reader](strength.py) ·
[Independent controls](test_strength.py) · [Scalar steps](Ranging.lean) ·
[Preparations and receiver addresses](../README.md#what-was-observed-in-the-simulations)

## What is the physical hypothesis?

At each leaf i prepare a marker on a blank guide. On a
separate cohort for each stop, j reads the marker on its
own first, second and subsequent appointments. Keep the
first nonzero arrival probability Pᵢⱼ. Interchange the
roles. Use the same marker in both directions. Each
launch has its own fixed exterior. The measured strength
is Gᵢⱼ = √(Pᵢⱼ Pⱼᵢ).

Consider free isotropic dilution. If a fixed fraction
reaches each concentric sphere uniformly and a detector
samples a fixed small area, the received fraction scales
as the inverse of the area 4πr². Test whether the first
probabilities can be read that way. Allow different
launch efficiencies and detector areas at every leaf.
With common positions xᵢ and positive end factors gᵢ,
the weaker requirement on the paired readings is

    Gᵢⱼ = gᵢ gⱼ / ‖xᵢ−xⱼ‖².

Only this product is tested. The directed asymmetry
can be arbitrary. A partial aperture that depends on
the pair, losses along a route, trapping, angular
patterns or an integral over later arrivals would
change the hypothesis. Such changes require their own
calibration and held predictions. In particular, a
single appointment need not measure the total outgoing
flux of a freely propagating packet.

## How can the unknown gains be removed?

Put Dᵢⱼ = 1/Gᵢⱼ for distinct ends and set Dᵢᵢ = 0.
For any pivot p form the following table on the remaining
receivers.

    Δᵢⱼ = Dᵢⱼ / (Dᵢₚ Dⱼₚ).

Translate the proposed xₚ to the origin and map each
other position to yᵢ = xᵢ/‖xᵢ‖². Expanding the square
gives Δᵢⱼ = gₚ² ‖yᵢ−yⱼ‖². Every gain except a common
scale has cancelled. Conversely, given positions
realizing Δ, translate them away from zero and invert
again. With gₚ = 1 and gᵢ = ‖xᵢ‖²/Dᵢₚ the model fits
every pair. Thus the least possible dimension is the
affine dimension needed for Δ.

This dimension can be tested without having to estimate
ratios to one chosen receiver. Rescale row and column i
of D by 1/Dᵢₚ for every i other than p. The pivot now
has ones off the diagonal and the remaining block is Δ.
Write a vector on that block as s times a fixed unit
coordinate e plus a vector z with zero sum. With pivot
coordinate t the full quadratic form is

    2s(t+eᵀΔz) + zᵀΔz.

Shifting t splits off exactly one positive and one
negative direction. On zero-sum z a squared distance
table satisfies zᵀΔz = −2‖Σ zᵢ yᵢ‖² in units with
gₚ = 1. Conversely if this form is nonpositive then
the matrix with entries (Δᵢₑ+Δⱼₑ−Δᵢⱼ)/2 is positive
semidefinite. Factor it as a Gram matrix. Its vectors
have precisely those squared distances and the
dimension is the rank on the zero-sum subspace.

Consequently two positive directions in D exclude all
Euclidean realizations. With compatible exact data,
**q negative directions give minimum dimension q−1**
when q is the full negative index. Finding any q such
directions gives a lower bound. This implication also
holds for directions supported on a subset of receivers.

## What does the release predict exactly?

This argument is independent of the numerical sign
test. For an n-leaf tree and the [first transfer](../README.md)
with 0 < T < 1, let d count links and B count forks
on the unique path. In the opposed comparisons each
fork causes one stay in one of the directions. Hence

    Gᵢⱼ = T^d (1−T)^(B/2).

Even allowing a common arbitrary exponent α > 0 in
place of 2, the proposed squared distance table before
gain correction is Dᵢⱼ = Gᵢⱼ^(−2/α). For distinct
leaves this is exp of an additive path length. Give
each link length −2 log(T)/α and add −log(1−T)/(2α)
for each incident fork. All lengths are strictly
positive. These are algebraic weights for the calculation.

Root the tree at p. The normalized Δᵢⱼ is exp(−2h)
where h is the weighted depth of the last common
ancestor of i and j. Give each internal vertex at
depth h the height exp(−2h) and each terminal leaf
height zero. Use one orthogonal coordinate per edge.
For each leaf put the square root of half the height
drop on each edge leading to it and zero elsewhere.
The squared distance between leaves is the sum along
their separated branches, exactly Δᵢⱼ. Each leaf
has a positive coordinate unique to its own final
edge. The n−1 remaining leaves are affinely independent.
Pairwise squared distances fix the Gram matrix after
translation to one of them.

Thus **n leaves require exactly n−2 dimensions** for
this reading, even with arbitrary end gains. Six
receivers already suffice to exclude three dimensions.
This conclusion for exact rates applies to any fixed
positive power. The finite count test below uses α = 2.

## How decisive are finite counts?

Use the [original guides, seeds and input hashes](../README.md#what-was-observed-in-the-simulations)
and the same two markers, 1 and 5. The changed release
sets the electric term to zero and preserves the
alphabet, tree, swaps and appointments. Use seed
components 2026120113, level, tag, 61, sender, receiver
for that control. A missing first reading leaves the
test unresolved. All eight stops enter the risk bound.

The table reports **lower bounds** from simulated
counts. The last column follows from the separate tree
argument for exact probabilities. Each control entry
gives the bounds for markers 1 and 5 in order.

| Level | Leaves | Marker 1 | Lower 5 | No electric term | Exact minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 9 | 6 | 6 | 6 / 6 | 7 |
| 2 | 7 | 5 | 5 | 5 / 5 | 5 |
| 3 | 9 | 7 | 7 | 7 / 7 | 7 |
| 4 | 6 | 4 | 4 | 4 / 4 | 4 |

The Level 1 witness uses addresses 2, 9, 10, 12, 20,
21, 27 and 28. On the other levels all leaves enter.
Removing electric work fails to rescue this reading.
The exact result identifies the product along a single
path as the source of the obstruction.

For positive controls use seven fixed points, then
project them onto the first two axes. The [control
reader](strength.py) gives sender i strength .15+.01i
and receiver j area factor .25−.015j, with zero-based
indices. Stream 62 supplies simulated binomial counts.
The dimension bounds are three and two. The supplied
positions attain them. In both tests direct inversion
at **every** possible receiver reproduces the specified
distances after inversion up to a common factor.

### Frequency and sign certificates

Use N = 2^36 trials and h = log(2·10⁹)/N. Let a be a
measured rate and δ = 2·10⁻¹¹ the allowance for numerical
propagation. Bernstein's inequality for a Bernoulli mean
p bounds the error by √(2ph)+2h/3, using variance at
most p. With b = 2h/3+δ the upper bound on √p for the
simulated mean is (√(2h)+√(2h+4(a+b)))/2. Substitution
gives the radius in [interval](strength.py). Include
the original Hoeffding check for locating the first
nonzero stop. The joint sampling risk is at most
.000013908 for both checks on 6,912 guide frequencies
and the Bernstein check on 84 control frequencies.
All matrix and subset tests use the same intervals.
The numerical allowance is checked by comparison with
the separate first-path calculation on the guides.
The probability statement concerns sampling in the
specified simulators.

To certify a negative subspace, propose columns V by
ordinary eigendecomposition. For each sign pattern of
x = Vu up to global reversal, form a matrix from the
intervals for −D. Take the lower endpoint where xᵢxⱼ
is positive and the upper where it is negative. This
minimizes the quadratic form for that x. Require the
restriction to V to be positive definite for **every**
one of these matrices. The check uses positive pivots
in symmetric elimination with 160-bit ball arithmetic.
A proposed basis need not be an exact eigenbasis. The
positive subspace test exchanges D and −D. Failure of
a certificate supplies no upper bound on dimension.

Run `python -m model.candidate_laws.reciprocal_seam_v5.research.surface.ranging.strength`.
[Lean](Ranging.lean) checks scalar identities. The
finite geometric and sign arguments above are informal.
These tests leave the existence of another three-dimensional
observer reconstruction and the stability of any charged
excitation in that reconstruction open.
