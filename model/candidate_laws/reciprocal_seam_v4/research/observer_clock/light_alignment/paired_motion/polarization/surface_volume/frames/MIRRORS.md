# How many direction signs must a return remember?

**2a · In the class tested, three binary signs suffice to
reverse a missing move at the same report while retaining
independent mirrors about all three axes.** The charged line
in a regular slab then has the bulk frequency at nonzero
tangential pitch. The finite survey has additional holes.

[Comparison](README.md) · [Routing](routing.py) ·
[Turn detector](spin.py) · [Three-dimensional check](volume.py) ·
[Independent tests](test_frames.py)

## Local rule on the paired records

Use the [recovered basis](../RULER.md) and the actual allowed
moves. Each frame f is a diagonal matrix of signs. Attempting d
in frame f asks for physical displacement y = f d. A real leg
keeps f. For a missed leg form the sum of **all** missing
physical displacements at that report weighted by their relay
strengths. Compare the three squared components exactly in the
integer grid with factors 3, 1, 1. If there is a unique largest
component choose its axis j. Let Sⱼ reverse just that component.

Return to the same report with frame Sⱼ f if this frame exists,
yⱼ is nonzero and the displacement −Sⱼ y is also missing.
Otherwise use −f. With a mirror the reverse attempt −d now
asks for −Sⱼ y. The same test succeeds and restores f.
After a full reversal the reverse attempt asks for y again and
the mirror test fails again. Real edges already have inverses.
The argument uses no continuous normal on an irregular chart.

Every sign change permutes the sixteen directions and preserves
the four large and twelve small weights. The replay checks every
inverse. The two-frame control is the [original rule](../WALL.md).
Four frames use a common tangential sign and a separate depth
sign. Eight give every sign triple. If fixed frames must admit
the independent three coordinate mirrors from every frame,
their orbit already contains all eight. One independent depth
mirror and full reversal similarly need four. These lower bounds
apply to that inventory and closure requirement. They say
nothing about memory costs of more general instruments.

| Reports | Frames | Real attempts | Misses | Single-axis mirrors | Rotations retained on 299 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 299 | 2 | 3,104 | 6,464 | 0 | 8 |
| 299 | 4 | 6,208 | 12,928 | 1,288 | 4 |
| 299 | 8 | 12,416 | 25,856 | 5,984 | 8 |
| 11,778 | 2 | 225,832 | 151,064 | 0 | |
| 11,778 | 4 | 451,664 | 302,128 | 25,824 | |
| 11,778 | 8 | 903,328 | 604,256 | 182,464 | |

Every lifted graph is connected. With P_d = (I+σ·d)/2
and S_d now denoting the full attempted permutation, set
Q = Σ w P_d (I−S_d) as in the [original motion](../../MOTION.md).
Its Hermitian part is the scalar nonnegative graph Laplacian
Σ w (I−S_d)/2 since the opposite permutation is the adjoint
and P_d+P_−d = I. Both Q and Q† have exactly the two constant
tag columns in their kernels. The same compression of the
unitary permutations by the column of √(w P_d) gives
‖Q‖ ≤ Σw = 3π/8. No additional rest degeneracy occurs on
either of the two finite banks.

## When does the detector distinguish a spatial spin?

On the smaller bank rotate the address by R in the tested
dihedral group, send f to R f R⁻¹, and preserve the names of
both rails. The frame action is measured by comparing the
retained signs on a separate trial. The local rule is covariant
under these rotations, including ties. Four frames fail this
test under an X quarter turn.

Under that assignment the [two oriented real-edge
identities](../../rotated_chart/README.md) force a common
two by two matrix on each frame. In detail the on-site block
is a nonzero scalar and equates the two rail actions at
each address. The two oriented blocks of a real edge are
complementary effects with the same weight. Adding their
intertwining relations equates the rotations at its endpoints.
The real graph is connected in each frame. The complete central
star spans three dimensions. Thus the tag action must rotate
all three Pauli axes by R. Two solutions differ by a scalar
phase because a two by two matrix commuting with those axes
is scalar. The nonzero reflected blocks, sums of positive
effects, equate those phases on adjacent frames. Connectivity
finishes the argument. As in the original comparison,
commuting with one full count suffices since the generator
spectrum lies in a single logarithm branch.

For the pulse experiment start with uniform B, use the two
opposite position phases ±Xⱼ/4, one count and the inverse
phases. Difference the two paths and compare against A weighted
by the jth frame sign. The [calibration](../../electric_turn/READOUT.md)
uses tag-independent spatial sorting to bring these outputs
to a common pair of seats. The three strengths are .004265,
.016636 and .016636. The Y and Z coefficients agree by the
quarter turn. Each axial transfer is proportional to its Pauli
matrix by the frame decomposition below. The sum and difference
paths produce the two opposite X quarter turns. The test
uses all 2 × 8 × 299 tag pairs for the occupied lift. Its
two-interchange amplitude allowance is below 6 × 10⁻¹⁰.

**If the observer discards the frame labels there is a rival.**
For either axial half turn change f to R f, leave the tag alone
and apply the same report rotation. This commutes with free
motion, the two operations commute with each other, and the
report permutation is identical. Every frame name differs from
the declared one. The test checks both complete matrices.
Therefore the claim about a spinor action needs the comparison
of frames. It does not follow from measuring locations alone.

## Why the ordinary tag contrast vanishes

Fourier transform the eight signs with characters χ_b(f) equal
to the product of those signs selected by bit vector b. Use tag
basis U_b = σₓ^bₓ σᵧ^bᵧ σ_z^b_z in that character. In physical
direction y the destination multiplies the frame by a sign
triple r determined by y and the report, including r = I on
a real leg. Each input of character b acquires χ_b(r).
The identity part of P stays in b. Its ith tag term contains
fᵢ σᵢ yᵢ, which toggles bit i. Since

    σᵢ U_b = (−1)^(sum of bits before i) U_(b with bit i toggled),

every block in this basis is scalar on the two tags. In
particular a launch coherent and uniform over all frames lies
in character zero, with U₀ = I. Its B return has exactly the
same amplitude for every initial tag, even on the irregular
survey. This equality does not imply absence of boundary
excitations. It explains the need for the separate spatial
and spectral tests. The forecast uses the resulting real
matrix. The charge trial evolves both tag inputs in the
original basis and retains the full frame inventory.

## Do the three directions work together?

On an ordered slab the missing directions at each boundary
layer have a sum strictly along the normal. Each has a missed
mirror partner. In every tangential sign sector the motion is
the [ordinary mirror](../WALL.md#can-a-different-reflection-remove-the-wall-line)
with the corresponding signs on the pitch. The flat branch
at nonzero fixed tangential pitch disappears from this slab
limit. There are four equivalent tangential sectors. The
calculation does not identify those sectors as one species.

To close all three pairs of faces, take integers (h,u,v) in
1 through L with even sum. They encode surface increments
l = (u−h−v)/2 and r = (u−h+v)/2. Keep every interior move of
the measured list and use the same local rule on the rest.
This is a filled box, a separate construction from the
registered survey. Let a = 1/n, L = 64n and
D = diag(√3,1,1)/2. At frame f use unfolded coordinates

    x = a f D ((h,u,v) − (1,1,1)/2),    kᵢ = π/(64 Dᵢᵢ).

Prepare the normalized B column b proportional to the product
of sin(kᵢ xᵢ) with first tag. It has no constant component.
For the [uniform symbol](../LIMIT.md) at a k write its scalar
part r₀, vector w and singular value s. Form a partner column
g by replacing the product in b with

    [ r₀ b + Σᵢ σᵢ wᵢ (b with its ith sine replaced by cosine) ] / s.

Here b in the formula retains the same normalization. The eight
sign choices of k have identical s and exactly the corresponding
signs on w. Expanding the sine product into plane waves gives
Q† b = s g and Q g = s b away from boundary layers. The sum
of each squared norm before normalization is L³/2. Products
of squared sines or cosines sum equally on either parity
because their nonconstant harmonics sum to zero. Cross terms
also vanish on summing frame signs.

At one face, the unfolded reflected location and the desired
translation are O(a) apart on the doubled period. At edges
or corners a full reversal can also change the tangential
coordinates by a finite amount. Both b and g are O(a) there
relative to their normalization since every term retains at
least one sine near a wall. Hence the error of either operation
is O(a) per affected sample before normalization. At most an
O(a) fraction of samples are affected. After division by a
the resulting norm error is O(√a).

For a finite bound take the measured residual norms
r₁ = ‖Q g − s b‖ and r₂ = ‖Q† b − s g‖. In the Hermitian dilation
with Q/a and Q†/a off diagonal, the normalized pairs (g,±b)/√2
have residual n √(r₁²+r₂²)/√2 at ±n s. The frequency function
√(M²+x²) is 1-Lipschitz. By the spectral theorem applied to
each pair and the triangle inequality on their difference, the
RMS energy error on b against E = √(M²+c²|k|²) is at most

    n √(r₁²+r₂²) + |√(M²+n²s²) − E|.

This uses the [changed scaling](../LIMIT.md) of electric prices.
The bound and the nonzero B residue prove concentration on a
propagating free line for these launches. Weight outside any
fixed energy interval about E is at most the squared bound
divided by the squared half-width. The limit concerns this
family of preparations. It allows unrelated low modes.

| Layers per axis | RMS bound at E = .03548678 | Complex return bound at 46 |
| ---: | ---: | ---: |
| 64 | .001395 | .08927 |
| 1,024 | .000307 | .01963 |
| 65,536 | .0000380 | .002432 |

The [finite sum](volume.py) retains the first and last two layers
of each axis individually. All other coordinates of each parity
have the same allowed exits. Every translated sine or cosine is
linear in the initial sine and cosine. Squared residuals thus
only need the two by two matrix of their summed products in
each interior parity class. Its Cholesky factor supplies two
representative rows. Take tensor products and keep even parity.
This evaluates the full sum without allocating the large box.
A direct application on all addresses and frames at L = 8 and
10 checks the reduction. These are analytical predictions and
finite sums on a specified array, not new Collider runs.
