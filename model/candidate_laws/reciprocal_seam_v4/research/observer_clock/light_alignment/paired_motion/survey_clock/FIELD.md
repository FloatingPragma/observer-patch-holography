# How much does the finite survey change the electric price?

[Observers and results](README.md) · [Calculation](field.py) ·
[Checks](test_survey_clock.py) · [Scalar identities](SurveyClock.lean)

## What changes when the marker moves?

Keep 5 on the first terminal and 4 on the second.
The [two-contact control](tag.py) uses the common relay
of the two moving terminals on the registered patch.
Initialize its two oriented fluxes to zero. Compare the
last word with the first in the [v4 tree](../../../../../dynamics.py).
The paid paired field instead compares the two bookings
by a unit source at one and an opposite source at the
other, allowing all paths in this register.

| Reports | Moving stock | v4 writes in thirds | v4 price | Paired dipole |
| --- | --- | --- | --- | --- |
| 0 to 5 | 5 | 3, 3 | .166667 | .031444 |
| 0 to 6 | 4 | 0, 0 | 0 | .025043 |

On 0 to 6 the first address stays 1597152270. The
marker moves from 1597158414 to 1597150214. Any field
depending solely on the first address with a fixed return
predicts zero for the difference of these two sources.
In the comparison that distinguishes bookings, all 8304
moves of this kind have positive dipole price. The
smallest exceeds .01323. The 9014 moves of 5 alone have
minimum above .01322. These are different source maps.
The native signed writes of 4 cannot implement the required
change of divergence on the paired graph. This conclusion
allows field couplings sensitive to a second record.

## Grounding and the price of a single charge

Use the [paired electric construction](../bulk/FIELD.md)
on the connected set of available moves only. A single
change carries three parallel paths, a double change one.
Use κ = 1/6 for unit current on a path. Costs are in
radians per matched count. Let D be the path Laplacian
and G its inverse on zero-sum columns, zero on constants.
Write π for a fixed unit return distributed over the
bookings. On a sharp preparation at i let

    Fᵢ = κ (Gᵢᵢ − 2(Gπ)ᵢ + πᵀGπ),
    Rᵢⱼ = Gᵢᵢ + Gⱼⱼ − 2Gᵢⱼ.

The voltage drops minimize the sum of squares. A further
flow with the same divergence differs by a circulation
orthogonal to those drops. The opposite dipole costs
κ Rᵢⱼ. For unit return choose one vote per booking or
one per incident path. A signed return can also be
evaluated for comparison. Opposite copies are joined
by fixed currents πᵢ on single-contact bridges. Add
κ Σ πᵢ²/2 separately on loading the two copies.

## Can any nonnegative return make the price constant?

For a star of outgoing multiplicities wᵢⱼ put

    qᵢ = 1 − (Σⱼ wᵢⱼ Rᵢⱼ)/2.
    (DF)ᵢ = 2κ (qᵢ−πᵢ).

Expand the difference of two squared radii and use
DG = I−11ᵀ/n. The sum of the qᵢ is one by taking the
trace. Since the graph is connected, q is the only
fixed return giving constant price. A negative qᵢ
forces an adjacent price strictly above Fᵢ for every
nonnegative π. The excess at some neighbour is at least
−2κ qᵢ divided by the weighted degree. The signed solution
has 5950 negative entries and gives 6.73908 throughout.
It lies outside the declared angular range.

There are two local tests independent of the full inverse.
Allow trial voltages only at i and j, shorting all other
sites together. With weighted degrees a,b and mutual
weight w the two voltages are (b−w,w−a)/(ab−w²).
This gives Rᵢⱼ ≥ (a+b−2w)/(ab−w²) by the minimum
voltage energy principle with a unit imposed difference,
or by substituting the trial in the dual formula below.
Summing at report 17448 proves an excess above .01906.
At report 16529 with all 16 exits the bound exceeds
.00653. This already excludes fitting all the prices
within one percent of the periodic .00926. A 1% relative
band with any free centre also fails on the uniform
and incident-path returns by their observed ranges.

For an integer check at every complete star put z = eᵢ−eⱼ.
For any column v, completing a square gives

    Rᵢⱼ ≥ 2 zᵀ v − vᵀ D v.

Solve with zero voltage outside one step of i. Round
each proposed voltage to a multiple of 2⁻¹⁸. If the
sum of the 16 weighted bounds does not exceed two, use
two steps. The test only uses the rounded column and
integer path lists in its verdict. Outside neighbours
contribute their full boundary degrees. Check magnitude
at most 1.01 before rounding. With fewer than 2¹⁴ rows,
degree at most 24 and scale 2¹⁸, even the sum of absolute
quadratic contributions times the total weight is below
2¹⁶ × 12 × 1.01² × 2³⁶ × 24 plus rounding, below 2⁶³.
Equivalently each of 2¹⁴ rows contributes at most
48(1.01 × 2¹⁸ + 1)² before weighting.

| Paths on a single change | One step suffices | Two steps needed | Smallest excess numerator over 2 |
| --- | ---: | ---: | ---: |
| 3 | 865 | 68 | 5429329 |
| 1 | 909 | 24 | 27705724 |

The denominator is 2³⁶. Every complete star forces
a strictly higher price somewhere next to it. This
excludes an exactly flat price on this graph under
the hypotheses above. The witness need not connect
two complete stars. It does not exclude other continuations
outside the survey, a position-dependent return or an
intrinsic mass distinct from the electric work.

## Independent reconstructions

For ground r use H = (D+eᵣeᵣᵀ)⁻¹. On a zero-sum source
the solution vanishes at r by summing the equations.
All radii and differences above are unchanged on
replacing G by H. The first home groups the optical
bookings by h and grounds the first booking. The other
groups them by negative l from the signed reconstruction
and grounds the last. Each move changes either layer
index by at most one. For leading diagonal block A
and next coupling B eliminate to the Schur complement.
If U is the first inverse block of the remaining system
and V = A⁻¹B, the inverse starts with A⁻¹+VUVᵀ and
−VU. Walking back gives every diagonal and every
incident cross entry. Solve once more per chosen π
for Hπ. The homes agree to 10⁻¹¹ on every ordinary
price and incident dipole. Dense pseudoinverses check
small examples. The numerical agreement is a cross-check.
The integer exclusions bypass both inversions.
