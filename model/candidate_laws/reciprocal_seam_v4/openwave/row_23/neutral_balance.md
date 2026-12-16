# A conserved exchange reading for the two exterior receivers

**The stationary price contrast picks out a unique conserved total among sums
of effects on up to four consecutive slots, up to the choice of zero.**
A moving input needs a correction. Extending the price to *every* stationary
input without that correction requires access to all six slots together or
to their later evolution.

[Exact calculation](neutral_balance.py) · [Rates](neutral_balance.json) ·
[Native replay](test_neutral_balance.py) · [Exterior calibration](../row_26/entropy_chords.md)

## 2a · What the receivers can test

Take entry 1235 of the six-slot comparison, Level 202, release
`20261203-electric-seams-v1`, seed 2026120202, r13952, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Use 1370901816, 1370901768, 1370899716, 1370899719, 1370899718,
1370899724 in that order. The assignment and priority order are supplied
inputs here. Three neutral 4s share the six places with vacancies. The
exterior is fixed. Count continuing local records including waits from
just before B=(23,45), followed by A=(12,34,56), repeatedly.

These are calculated follow-ups. On fresh copies resolve odd exchange on
each active pair at the terminal visit. The supplied analyser distinguishes
the antisymmetric combination of 04 and 40, retaining every outcome.
There is no prior reading on that copy. With swap S, write P=(I−S)/2.
Both letters have zero charge, so after removing a common electric phase
each [native turn](../../SPEC.md#the-local-comparison) is T=I−(1+i)P.
Write F=AB. At a B origin put

    M=P23+P45,  L=P12+P56,  l=B†L B,  i=B†P34 B,
    G=M+l+i,    W=M+2(l−L).

The two-visit mean exchange price is πG/4 radians per count in expectation.
Equivalently G times π/2 is the action derivative iF†∂F for a common
fractional increase of the two exchange exposures. This specifies a
derivative of the gate interpolation. The observations use the fixed turns.

## 1 · Exact correction and uniqueness

Use the positive [ordered total](../row_26/source_transport.md) Q. Each end
contributes twice its adjacent P. On each consecutive triple add
Pₐ+2Tₐ†PᵦTₐ with a the upcoming active link and b the other one.
It is conserved through each visit when the order follows the layer.
Direct multiplication on all 20 words gives

    Q = 2G + 3l + F†W F − W.

Here l measures both end contacts on A. Each half of W acts on one end
triple and satisfies 2w³−2w²−3w=0. Its eigenvalues lie between
(1−√7)/2 and (1+√7)/2. The difference telescopes, so even for moving
inputs the mean of G+3l/2 over N sweeps is within √7/N of Q/2. On the
word 000444, G goes from 1/2 to 7/8 after one sweep. Q remains 2.

For a sweep-stationary difference with unchanged simultaneous exterior
1,2,5,6 at both appointments, Δl=0. Each active P commutes with its layer,
so its mean agrees at the two origins. With c the middle odd change and
b either crossing odd change,

    (π/8) ΔQ = (π/4) ΔG = (π/4)(c+2b).

The exterior contrasts x,y in the linked calibration therefore predict the
same conserved difference. For c=1/2048 this is π/4096 at equal switch
work and π/8192 at fixed crossing price. The exact steady space has real
dimension 22. Both crossing means agree there. Requiring zero exterior
change twice leaves four directions, with rank two in (b,c). Every hidden
direction with b=c=0 is invisible to this total. This does not force other
receivers to be blind to the spatial distribution.

To check uniqueness, span **all** Hermitian effects on each contiguous
block, compressed to the inventory. Pair each local matrix unit with its
adjoint in both quadratures, leaving other entries untouched. For widths
1 through 4 the real span and the rank of X ↦ XF−FX are respectively

    (6,5), (21,20), (59,57), (154,152).

The calculation clears dyadic denominators and uses integer ranks.
Identity and Q exhaust the kernel from width three. This requires neither
a common colour symmetry nor uniform site gains, unlike the different
[three-colour extension](../row_26/pair_extension.md). A single nonzero
matched contrast fixes the gain π/8. The density assignment is not unique.

## 2a · A held sixth visit and the cost of a broader claim

Number visits from one. Let m be the sum on B, l the end sum on A and i
the middle odd rate on A. Evaluate the identity above at the second B
origin. Since the previous A preserves its end rates,

    Q = 2l₂ + m₃ + l₄ + 2i₄ + m₅ + 2l₆.

All five terminal comparisons have positive weights. Even all joint
active parity histograms through visit five have rank 24, rising to 25
with Q. Their span includes identity, so a small perturbation of the
uniform mixture along the orthogonal residual separates Q while preserving
all those probabilities. This minimum concerns separate unprobed runs
from B and active parity outcomes only.

Supply (040404 ± 404040)/√2. All proper subsets agree at launch, hence so
does Q. Subtract the minus arm from the plus arm. The rates agree through visit three and
on the ends at four. The middle rates at four are 23/64 and 55/64,
changing the second-sweep price by −π/8. With Δm₅=3/4 the identity predicts
**Δl₆=+1/8**. The [independent Sector test](test_neutral_balance.py)
exponentiates both layers with all five initial links −1. The combined
sixth-visit residual costs at most 16ε for absolute error ε per arm per
pair rate in the formula for Δl₆. This allows a test against zero for
ε<1/128. Removing the relative coherence makes both launches identical.

Finally any conserved Hermitian score matching G on *all* stationary
inputs equals the orthogonal projection of G onto the commutant of F.
Indeed the stationary densities span its Hermitian part, by perturbing
the uniform mixture. For an integer row basis Y in real Hilbert–Schmidt
coordinates the projection matrix is Yᵀ(YYᵀ)⁻¹Y. Its output on G has
real entry −25340374993/1323813888285 between the two alternating words.
Every effect missing even one slot has zero there. Thus the wider
calibration cannot come from any additive sum of proper subsets at launch.

The [discrete stress](../row_26/stress_balance.md) supplies a transport
identity including walls. The [clock control](clock_flux.md) cautions
against assigning such scores a point location. Scheduled switching and
preparation work, absolute energy zero, proper time, coupling at distinct
physical scales and metric stress remain separate comparisons.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.neutral_balance`
from RER.
