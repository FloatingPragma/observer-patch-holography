# Can a neutral trip predict depth?

**One signed contact survey fixes a three-dimensional distance rule
if the complete local response is isotropic.** The two readers then agree
on distances even for reversed pairs. A second question remains for
an observer who receives lists of many arrivals. Which arrivals belong
together?

[Experiment and scope](README.md) · [Ruler](metric.py) ·
[Addresses](reader.py) · [Coincidences](coincidence.py) ·
[Scalar identities](SurfaceVolume.lean)

## From two marks to a ruler

Home 1597151106 starts with report 0 and the positive endings of
the two signed transfers at each other booking. On each terminal,
three integrated route counts u, v, w satisfy u+v+w = 1. Thus (w,v)
suffices. The two w readings agree within a pair. Order the two v
readings increasingly and call the resulting address (h,l,r).
The actual input to this step is the pair of planar marks (h,l) and
(h,r). The two terminal lists are disjoint here. No height, optical
order or table of spatial coordinates enters the inversion.

Follow the registered two-contact paths between terminal names.
Allow an unchanged mark on either side. Each distinct reachable
pair contributes its integer displacement d once. On all 933
complete neighbourhoods the sums of d dᵀ for one and two moving
ends are

    A = diag(0,2,2)       B = [ 8 -4 -4 ]
                             [-4  8  2 ]
                             [-4  2  8 ].

A neutral upper on a two-link relay arrives with probability p = 1/4
in the declared two-contact calibration. Use independent success
weights p(1−p) and p² for a specified single and a double move.
This is the [motion prescription](../MOTION.md). It sets the relative
coefficient t = (1−p)/p = 3. Treating those weights as coherent
transfer strengths is a separate choice for the charged experiment.

Suppose a linear embedding with row basis F makes the complete
second moment isotropic. Write D = t A + B. Then
Fᵀ D F = κ I, so F Fᵀ = κ D⁻¹. D has rank three, since its list
includes each primitive step. In the span of the measurements the
only freedom after choosing one length is an orthogonal change of
frame. Give displacement (0,1,1) from 0 to 1631 length one. Direct
multiplication gives

    G = F Fᵀ = [ (t+5)/8  1/4  1/4 ]
               [     1/4  1/2   0  ]
               [     1/4   0   1/2 ],       D G = (t+3) I.

Thus 0 to 2388, displacement (2,−1,−1), has squared length
(t+3)/2. Observer 0 can recover t from that ratio alone.
The [two-lag optical reader](../../../../../../openwave/row_26/paired_screen.md)
gives 3.00000000015. The last digits reflect rounded inputs.
There is no fit of the contact weights to those ratios in this calculation.

For t = 3 one realization is

    X = √3 h / 2,    Y = (h+l+r)/2,    Z = (r−l)/2.

Only differences enter ordinary distances. In particular the plane
where the readings coincide is located by the absolute pair, before
subtracting the origin report. The two equal planar squared forms
whose mean is G have arguments (h,l) and (h,r). Their common
matrix has diagonal ((t+5)/8,1) and off-diagonal 1/2.
This follows by comparing coefficients of the mean. At t = 3
they give ΔX² + (ΔY ∓ ΔZ)². Interchanging the marks of reference
5385 now tests the depth origin. No reversed return enters this
calibration.

Observer 0 uses the coincident pilot lag and the optical length
0 to 1631. Insert the two planar forms into the supplied scalar
product response at the first lag and twice that lag. The maximum
absolute discrepancies over all 11,778 reports are

| Comparison | First lag | Second lag |
| --- | ---: | ---: |
| Five ordinary references | 1.98 × 10⁻¹¹ | 1.57 × 10⁻¹¹ |
| Reversed fifth | 2.16 × 10⁻¹¹ | 5.46 × 10⁻¹¹ |

Ignoring the reversal gives .962 on the first lag. Squared distances
in units of the 0 to 1631 length squared differ by at most
1.35 × 10⁻⁸. Equal move weights give 90.25 maximum error.
Averaging the second moments over **all** starts with absent moves
counted as zero gives 40.83. Applying the same inverse to an
aperture with missing directions changes the answer. These are
comparisons within a shared design. Both algorithms and these
registrations were available in development.

## What does a list of positions on each surface tell us?

In a single trial one coincidence gives a location. Conversely,
the two surface lists aggregated over trials give only marginals.
Make the 1,177 terminal names vertices of a bipartite graph. Its
11,778 allowed coincidences are edges. Pairing every name of the
same h would give 12,868 edges. Only two of 29 columns are full.

The matrix taking joint frequencies to the two lists has rank
1,177 − 29 = 1,148. Flip the signs of the second list to obtain an
oriented incidence matrix. The left kernel consists of a constant
on each connected component, here one per h. Thus an arbitrary
strictly positive distribution has 10,630 independent variations
that leave both lists unchanged, including normalization. Any
additional **linear** readings that distinguish all distributions
need at least this rank.

A spanning tree per component attains the bound. Count the joint
events on every edge outside the trees in the **same trials**.
Subtract their contributions. The residual at each leaf determines
its last edge. Subtract it at the parent, remove the leaf and repeat.
A negative count or a nonzero root rejects the record. The replay
recovers every simulated count exactly. This argument concerns
outcome distributions. Coherent phases need other questions.

The scan finds 1,180,359 complete two by two rectangles.
On one of them choose each listed report with probability one half.

| Preparation | Reports | (h,l,r) relative to report 0 | Mean squared relative depth |
| --- | --- | --- | ---: |
| Aligned | 21609, 21852 | (−3,−12,−10), (−3,12,12) | .5 |
| Crossed | 21660, 20559 | (−3,−12,12), (−3,12,−10) | 132.5 |

The lists agree on each side. The difference in the two means
has magnitude |Δl Δr|/4 by expanding (r−l)²/4, also checked
in the scalar identities. Even the two individual reduced
density matrices coincide for these incoherent mixtures of pairs.
After 23 matched counts in the full reflecting construction,
the endpoint distributions have the following total variation
distances between preparations.

| Surface | Observer 0 | Home 1597151106 | Allowance |
| --- | ---: | ---: | ---: |
| Lower mark | .235237 | .235236 | .003205 |
| Upper mark | .386694 | .386696 | .003200 |

Each launch uses the first tag and first copy in the decoded
positive charge band, localized at one report. The read sums both
tags and copies. Thus the initial lists alone cannot even determine
the later lists under this evolution. The same test with all
coincidences recovers the distributions.

## A code for one excitation

For one addressed addition the map

    |h,l,r⟩ ↦ |h,l⟩ |h,r⟩

is an isometry onto the span of permitted pairs with the same h.
Carry the tag and copy unchanged. For example, a matrix unit
between two addresses is the product of the corresponding planar
matrix units restricted to this span. Sums of these products give
every single-addition observable. Relative phases can be tested
by interfering two permitted addresses with relative settings 0
and π/2 and differencing the two exits. Under this encoding the
two shifts in a single move update h together. An operation on
either surface alone need not preserve the code. A reader that
can compare records still needs a physical implementation of the
joint operation to perform that interference.

A complete 23 by 23 subgraph occurs in one column. If a reader
admits 23 simultaneous additions there and distinguishes every
matching, fixed endpoint occupations leave at least 23! choices.
A supplementary classical record that distinguishes them all
needs at least 75 binary positions in the worst case. More
generally two sheets of N² cells of fixed local dimension d
have dimension d^(2N²). Encoding every occupation string of N³
binary modes would require 2^(N³) orthogonal words, impossible
for N > 2 log₂ d without further resources or constraints.
Neither bound forbids a restricted quantum code. The filled
reference and the many-charge operations of the fork are still
supplied. Their realization by the two sheets remains open.
