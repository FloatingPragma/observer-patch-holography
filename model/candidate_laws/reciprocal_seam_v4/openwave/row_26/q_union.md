# What changes when observers add one more record?

**The same counting rule balances entropy on all 64 subsets of six holders.**
To apply it, observers who know a regional charge count how many orders of
the split contacts could give that charge. They can check this count using
exchange measurements on fresh copies. The balance is stationary at equal
order frequencies. Interpreting the count as a common physical boundary
fails a comparison on four connected regions.

[Registered dynamics](../../SPEC.md) · [Simulated records](q_union.json) ·
[Experiment](q_union.py) · [Controls](test_q_union.py) ·
[Finite comparisons](QUnion.lean) · [Choice of summary](q_summary.md)

## 2a · Which observers and which release?

Use the [Q chart](surface_metric.md#registration-and-replay) from Level 202
r3000, release `20261203-electric-seams-v1`, seed 2026120202, shot 0,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. This test supplies a different tree and
preparation from the [original four homes](q_release.md). Add 1597170000
to each address.

| Matched holders | First | Second | Priority |
|---|---:|---:|---:|
| AJ | 7764 | 7432 | 23 |
| DL | 7739 | 7738 | 23 |
| BC | 7784 | 7736 | 40 |

Each holder counts one continuing material record from release. All three
contacts act together. AB and CD wait (priorities 42 and 43). Hold the
external comparisons fixed. Start with lower 5 at A,D,B and positive 1 at
J,L,C. In thirds the charges are −3 and +1. The electric entries on AJ, DL,
BC, AB, CD are −2, −2, −2, +1, −1. Six fixed positives close the exterior.
The replay checks mutual enrollment and the electric sums on every one of
the twenty label orders. Record all outcomes. No free field visit is needed.

## Vary one comparison at a time

Write 0 for lower at the first end of a contact and 1 at the other.
Each bit includes the matching electric change. Exactly eight orders
occur in the experiment. On that support a visit multiplies each
pair by (I+iS)/√2 up to a common phase, since its electric square is
unchanged. S exchanges both labels and electric readings. Take

    cos θ |000⟩ − α sin θ |110⟩,      α = 1 or i.

With xᵢ = +1 for a first-end lower at closure and −1 otherwise,

    p = Pr(A agrees with D) = (1+sin(2θ) Re α)/2,
    Pr(x) = [1+(2p−1)x₁x₂]/8.

The two launch amplitudes interfere
with opposite signs for equal and unequal outcomes. In particular
θ = −π/12, 0, π/12 gives p = ¼, ½, ¾ for α = 1. The imaginary control
gives ½. At either end of the first visit the three individual signs
have mean zero. Flipping just one bit takes the launch off its support.
The active signs commute through the visit. The panel electric square
is 14 and the mean price per count in phase units is 14/108 + 3π/4.
For this pure launch the product of the first two signs has mean 1−2p.

**Stronger control with the same reference on all three directions.**
On each contact i supply (|0⟩+i sᵢ |1⟩)/√2 with sᵢ = ±1. Select the
three phases with probabilities [1+t sᵢsⱼ]/8 on a specified pair i,j.
Keep settings out of the recorded charge summary. Every setting has
the same eight equiprobable launch orders and the same eight equiprobable
joint exchange signs. The entire active price distribution agrees.
Preparation costs and subsequent matchings are outside this statement.

The balanced visit gives xᵢ = −sᵢ. Now p = (1+t)/2 for the selected
pair, with a common uniform reference at t = 0. Measuring the orders
before the visit and discarding the results gives p = ½ for every t.
The imposed correlation selects the input. Its conversion to a charge
comparison tests the visit. All derivatives below are **per unit p**.

## Count the unresolved orders

For a subset R the observers read the total charge, equivalently its
lower count K from |R|−4K. A whole contact inside contributes exactly
one lower. Ignore these constants. Suppose m contacts have one end
inside and n of those ends carry a lower. There are dₙ = binom(m,n)
unresolved split orders. Write Pₙ for the recorded frequency and
bₙ = dₙ/2ᵐ for its reference value.

A separate bank measures the sign of the exchange between two inside
ends a,b of distinct split contacts. Move one label down the unique
tree path by booked full exchanges, then read the last sign with the
[calibrated interference measurement](../../SPEC.md). On a fixed-exterior
tree the labels determine the electric entries. Equal labels fix
the order. Unequal labels would put two lowers at the same contact and
leave the eight orders. Hence the measured mean wₐᵦ is exactly the
equal-label probability, including for coherent superpositions on
this support. Agreement of the signs and counts can therefore test
the apparatus. Both contain the same information for this comparison.

For m < 2 set Z = 0. For m = 2 or 3, a mixed order has exactly
m−1 unlike unordered pairs and multiplicity m. All equal orders have
multiplicity one. Thus, with logarithms in nats,

    Z = ln(m)/(m−1) Σ_{a<b} (1−wₐᵦ) = Σₙ Pₙ ln dₙ,
    H(P) + Z = m ln 2 − D(P ‖ b).

The first equality uses at most three signs. The second line follows
by expanding the relative entropy. It gives a maximum and zero first
variation at the reference in **every** probability direction. It
holds simultaneously on all 64 subsets, including empty and full.
Each sign mean within ε gives an error at most 3ε ln(3)/2 in Z.
Numerical tests use exact model probabilities up to roundoff, with no
claim about sampling precision. Z counts possible orders. It equals
their conditional Shannon entropy only for uniform conditional orders.

For the [original two-contact release](q_gauss.md) after the second
material visit, the same sign comparison gives w_AC = w_BD = q and
w_AD = w_BC = 1−q where q = Pr(AC or BD). Thus Z_AC = (1−q) ln 2
and Z_BC = q ln 2. This reproduces the [two opposite slopes](q_scale.md)
on all [three preparation directions](q_tangents.md).
A third contact makes the distinction between multiplicity and
geometric area testable.

## 2b · Can one ordinary boundary explain all the readings?

First test the values. Compare ABC and BCD, their intersection BC and
their union ABCD. Each of the first three has Z = 0. The union has
Z = (1−p) ln 2. The resulting contrast is negative at the reference.
[Submodularity](overlap_cuts.md) requires a nonnegative contrast for
positive interfaces or minimum cuts of one fixed network. Adding a
volume term that sums over cells cancels. Unknown region-specific
reference areas can evade that test.

Now test the changes even with arbitrary baselines. Take i in {A,J},
j in {D,L}. Let σ = +1 for AD, JL and −1 for AL, JD. Set r = p on
the first two and 1−p on the others. With h the binary entropy,

| Question | Outcome probabilities | H | H′ at p = ½ |
|---|---|---|---:|
| Count on ij | r/2, 1−r, r/2 | h(r)+r ln 2 | σ ln 2 |
| Count on ijB | r/4, (2−r)/4, (2−r)/4, r/4 | h(r/2)+ln 2 | σ ln(3)/2 |
| Keep ij count and B separately | First row times a fair bit | h(r)+(1+r) ln 2 | σ ln 2 |

Suppose each region is a union of the same cells in one spatial
section. Let A be its boundary area, V its additive volume and
aᵢᴮ a shared interface. Whatever the individual responses,

    A_ijB = A_ij + A_B − 2aᵢᴮ − 2aⱼᴮ.
    M(Y) = (Y_AD − Y_AL − Y_JD + Y_JL)/4.

Adding B preserves M(A′), while M(V′) vanishes both times. At fixed
volume put F = H′ + η A′. The result also covers F = H′ + η A′ − μ V′
with one volume multiplier per table. The same area coefficient η
must apply on both. Hence for the first two questions

    M(F_pair) − M(F_triple) = ln 2 − ln(3)/2.

At least one of eight absolute residuals reaches **0.0719205 nats per
unit p**. This bound applies to the true derivatives. Subtract any
uniform absolute residual error from the bound when testing measured
derivatives. The [Lean proof](QUnion.lean) `eight_unions` starts at
the stated slopes and interface relation.

**Why keeping B separately can mislead.** A candidate boundary
C_R equal to half the sum of all crossing sign means gives 2−r for
both ij and ijB. This follows by counting equal labels across the
cut. For k holders including K lowers the conditional half-count is
[K(3−K)+(k−K)(3−k+K)]/2. With coefficient ln 2 the first and third
questions balance. In fact on every subset, keeping the AJ,DL total
separate from BC balances to first order on this one preparation.
Only regions splitting both AJ and DL have a changing entropy or
boundary. Vary AJ and BC instead. At ADB the same retained summary
has zero entropy slope, while C′ is still −1. With pooled totals,
rescaling C by the mean of ln 2 and ln(3)/2 attains exactly the
eight-region bound. This extremal comparison grants a fitted scale.

**Even allowing different detectors on different triples.** For each of
the three directions, average M on triples over the two choices of the
third end. Each triple may have its own fixed projective refinement of
its total on the eight supported orders. Multiply each of its slopes by
the orientation σ for that direction. By the [rank bound](q_summary.md)
the sum of its three oriented slopes is at most 3 ln(3)/2. Averaging over
the eight triples gives the same bound on the sum of the three averaged
contrasts. At least one has a gap from the corresponding pair contrast
ln 2 of at least ln 2 − ln(3)/2. The same residual bound follows by
`cyclic_average` and `aggregate_bound`. This assumes the pair questions
stay fixed. Ancillary random outputs can change the result.

## Which premise has been tested?

The [finite proofs](QMultiplicity.lean) `split_balance`,
`split_maximum` and `split_stationary` establish the information
statement, including the derivative along a differentiable path through
the binomial reference with zero total slope. The [sector decomposition](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
has the same numerical form with the count as centre, zero entropy
inside each logical block and edge dimension dₙ. The physical choice
of that algebra is still open.

A [positive network with movable cuts](q_submodular.md) reproduces the
changes in Z on all regions at once after adding fixed reference
values. Its fit is an existence proof. A network built to reproduce
the readings supplies no independent survey of area. The exclusion for
ordinary unions leaves such cuts and independently adjusted balls open.

For [fixed-volume stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
the next comparison must identify the physical regions, the admissible
volume constraint and a boundary variation on the same records.
Reserve the third direction before calibrating a clock or a ruler.
Check whether the [same projection from clock and signal records](../row_27/q_triangle.md)
predicts that variation without deriving both sides from the charges.
The [Einstein chain](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RegisterSurface.lean)
also needs the stress and small-ball premises on that geometry.
OW-26 stays open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_union`
from RER.
