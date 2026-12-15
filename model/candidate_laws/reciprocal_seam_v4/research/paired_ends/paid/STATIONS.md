# How many dimensions do the colour distances require?

**2a · Four stations admit a curved surface. Five exclude
all complete simply connected constant-curvature surfaces
with geodesic distance.** Seven give two separate estimates
of a tetrahedral volume in colour units. The clocks measure
when to read the filters. They supply no travel distance.

[Four-station ambiguity and design](SURVEY.md) ·
[Signal propagation](relay.py) · [Reader](surface.py) ·
[Controls](test_surface.py) · [Interior signals](INTERIOR.md)

## Which observer records enter?

Use the [nine enrolled holders](../../../openwave/row_26/nine_markers.md)
on `20261203-electric-seams-v1`, run `level202-r3000`,
seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [registration](../../../openwave/row_26/seven_registration.json)
has SHA-256 after LF normalization
`05438a78febc2f6fd4efb61b51adfd4baeda35f8d682c46c5eda2c45011de6f5`.
These are simulated follow-ups using the registered
contacts and a supplied periodic schedule.

| Holder | Address | Filter port |
| --- | ---: | ---: |
| G | 1549354373 | idle |
| D | 1549354381 | 8 |
| H | 1549354375 | 0 |
| I | 1549354418 | 2 |
| C | 1549354378 | 3 |
| E | 1549354383 | 1 |
| F | 1549354430 | 10 |
| A | 1549354427 | bystander |
| B | 1549354425 | bystander |

For each unordered station pair the upper row sends.
Replace only that sender. All other colours start
independently uniform. Keep the exterior fixed and
the common electric phase. Start just before DG.
The five repeating layers are DG, GH, BC with GI,
CD with BF, DE with AB. Each receiver counts its
own continuing records including waits. Stop on
first possible influence. For example H reaches C
at nine and F at fourteen. No intervening readout
is made.

The first-arrival calculation follows all affected
holders until reception. Trace the required contacts
backwards. For every path each such contact has just
one input affected by the launch. The other input is
independently uniform because the unused product of
identities is invariant under every unused turn.
Trace out the unused output. The exchange
cos θ I + i sin θ Swap multiplies contrast by cos² θ
for retention and sin² θ for transfer. The ordinary
θ is π/4. The full two-site calculation agrees with
separate scalar propagation and with the four-site
calculation on all six original paths.

Use the [three-sign reader](../../../openwave/row_26/colour_ruler.md).
Launch a uniformly chosen positive port ray and compare
the matching positive, negative and remaining outcomes.
Each end turns its filter by zero, a quarter or a half
turn on separate copies. Let r, q, h be the corresponding
plus frequencies less minus frequencies. Compute

    y = (4q−h)/5,       d² = (9−15y/r)/4.

The ratio cancels path contrast under equal visibility
across the three settings. It gives unit squared length
from G. Between oriented tips the quarter and half
trace factors are x²+2x and 4x²−1 for axis dot product
x. Each trace is divided by three. Thus d² = 2−2x.
The axis coordinates below follow from the calibrated
port filters. Their relation to material directions
requires a further experiment.

For all three panels take 2⁴⁸ independent synthetic
draws per setting, seed 4077605828. The 378 component
frequencies have simultaneous Hoeffding bounds at
error probability .01. Each sign allowance is

    e = 2√[log(2·378/.01)/(2·2⁴⁸)] + 10⁻¹² < 2.83 × 10⁻⁷.

The same applies to y. Require r > e and enclose the
ratio at all four corners. Include zero outcomes.
The minimum ordinary reference is 1/64. Changing
every exchange angle to π/6 gives a minimum 3/4096.
Both panels pass the five-station test below.

## 1 · Why the fifth station decides the surface test

For the four GDHI stations a spherical solution has
curvature about .38027 in these units. Add C. On any
putative surface move D,H,I,C along minimizing rays
from G to unit radius. Each radius differs from one
by at most .01. The HC lower bound ensures that a
sphere has diameter above one. The change in each
length is at most the sum of the two radial corrections.
After widening by the measured corrections the
intervals fit inside these limits.

| Tip pairs | Minimum | Maximum |
| --- | ---: | ---: |
| DH, DI, HI | 1.69 | 1.72 |
| DC, IC | 1.04 | 1.07 |
| HC | 1.99 | 2.01 |

For equal radii, half the chord between unit tangent
directions at G is S(d)/S(2) by the cosine law.
Here S(d) is d in the plane, sin(kd/2) on a sphere
of curvature k² and sinh(kd/2) at curvature −k².
On the sphere the projected HC length implies
π/k ≥ 1.99. Thus S(2) is positive and the relation
holds even when one exceeds the hemisphere radius.

**Positive curvature.** Four directions in two dimensions
lie on a circle. Ptolemy's equality requires the largest
of the three products of disjoint chords to equal the
sum of the others. This also follows by expanding the
sines of the intervening half angles. HC times DI gives
the largest product by the ordered lengths. But S(d)/d
decreases on the short branch. Thus each smaller product
divided by the largest is at least

    (1.04/1.72)(1.69/2.01) > 1/2.

Compare each short side to DI and the other side
to HC. The sum is too large.

**Zero or negative curvature.** For any of D,H,I the
minor angle between two corresponding directions is
at most 2 arcsin(1.72/2) < 120 degrees by convexity
of S. The three directions therefore lie in a semicircle.
Otherwise the three successive gaps would all be minor
angles and sum to less than a full turn. Within a
semicircle the longest chord divided by the shortest is
at least √2. Indeed the shorter of the two successive
gaps is at most half the total angle, which is at most π.

In the plane the ratio is at most 1.72/1.69. In negative
curvature the HC chord obeys the triangle inequality via
D. Thus sinh(.995k) ≤ 2 sinh(.86k), implying
k < log(2)/.135. The ratio for the old three tips
is at most (1.72/1.69) exp(.015k) < 1.11 by decreasing
(1−exp(−x))/x. Both bounds contradict √2.

A Euclidean three-dimensional representation exists
for the exact comparisons. Write P for each colour
ray. The matrices P−P̄ are imaginary antisymmetric
and span a real space of dimension three with inner
product tr(AB)/2. The [checks](test_surface.py) verify
all 21 squared lengths on those axes with zero for G.
The dimension conclusion concerns the stated distance
models. Variable curvature, network delays and further
dimensions containing this chart are outside the exclusion.

## 2a · Which way do two faces join?

The [design](SURVEY.md) calls for conjugate ports.
The trial identification by reciprocal port numbers
fails. H and C are conjugate, as are I and E. D uses 8
whose conjugate is 11. F uses 10. Inverting all three
axes predicts 14 of the 15 reserved comparisons. It
predicts DF squared near 4 against 2.89441 to 2.89446.
Reversing C's filter spoils five more comparisons
and removes the five-station exclusion. Reducing the
exchange angle preserves the original DF discrepancy.

A separate analysis asks how to join GDHI and GFHI
along GHI. It uses nine squared lengths without DF.
Let B be the Gram matrix at G on H and I. Each entry
for tips j,k is (Gj²+Gk²−jk²)/2. Form the vectors
vⱼ of dot products with H and I for j = D,F. Put

    Pⱼₖ = vⱼᵀ B⁻¹ vₖ,       hⱼ² = Gj²−Pⱼⱼ,
    DF² = GD²+GF²−2P_DF ± 2h_D h_F.

The two signs are the two possible placements in
three Euclidean dimensions. The minus sign puts the
tips on the same side. For the ordinary counts the
same side gives [2.89389,2.89498] and the other
[3.99946,4.00055]. Only the same side agrees. This
is a retrospective test. Replacing F with the true
antipode in the matrix control preserves all nine
inputs and selects the other answer.

For midpoint B and error norm r use the Frobenius
norm of the entry radii. Require b = λmin(B)−r > 0.
For midpoint vectors x,y with errors a,c an allowance
on xᵀB⁻¹y is

    [a(‖y‖+c) + c‖x‖ + r‖x‖ ‖B⁻¹y‖]/b.

Expand the vector errors against the perturbed inverse
and use the resolvent identity for the inverse change.
Take endpoint bounds on the heights and products.

## How much volume do the surface triangles encode?

For a Euclidean tetrahedron its four triangular faces
supply all six lengths. Use the same Gram construction
with three tips. Bound every eigenvalue by the
Frobenius radius about its midpoint value. One sixth
of the square root of the product gives the volume.

* GDHI gives [.078359,.078384] in cubed colour units.
* GCEF gives [.078344,.078401] on separate copies.

Their common exact value is (1+1/√5)√(1−2/√5)/6.
Even the reversed C control preserves the volumes.
Agreement on volume alone misses an incorrect joining.
The [interior experiment](INTERIOR.md) tests what
points between the tips mean for these receivers.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p.surface" --raw
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_surface"
~~~
