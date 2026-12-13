# How much preparation freedom can prevent the first split?

**Every original signed launch can give two neutral colour determinants above
the minimum price at count 12.** The simulated lower bound is 23.5 per
million attempts. All these splits still cost less than the initial mean on
the same fourth-matching reader. Allowing all 162 weak-seat amplitudes to
vary independently leaves a smaller positive bound. The comparison tests
an instantaneous price. [Switching contacts](work.md) changes this price,
so it cannot establish conserved separation work.

[Calculation](first_gap.py) · [Receipt](first_gap.json) · [Tests](test_first_gap.py) · [Original minimum-price comparison](escape.md) · [Other gaps](extended_veto.md)

## One release, three nested comparisons

Use the [six signed inputs](escape.md#one-launch-and-one-release) on the
twelve holders 1557806156 through 1557806862, including the two mobile end
vacancies and moving companion. Release `20261203-electric-seams-v1`,
Level 202 radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
supplies wiring and priorities. These are fresh simulated trials, with zero
exterior, parked faces, calibrated detectors and matched continuing records
including waits. Count every miss. Do not measure during flight.

1. At count 12 ask holders 5 and 6 (1557804864 and 1557804352) for vacancies.
2. Also require zero middle flux and alternating colours on both sides.
   Each five contains one U, one L and three colours. There are 20 × 20
   arrangements. Read the charges, preserving all six permutations of the
   three colours on each side until testing their determinant.
3. Resolve the squared prefix sum Q in thirds squared. On these passes
   the active exchange S₅ is even on two vacancies. The price
   H₄ = Q/108 + (π/4)(I − S₅) is exactly Q/108. Sixteen arrangements
   have Q = 12. The **384 higher** arrangements have 12 < Q ≤ 46.

On fresh copies measure the initial mean H₄ using the same cuts and
calibrated exchange sign on separate trials. This comparison at release is
supplied, since matching one actually acts first. On the original six
inputs the central contact is odd. Swapping two colours gives the minus
sign of their pair. Swapping a colour with the weak seat flips the launch
sign. Therefore the initial mean is at least 1/9 + π/2, above 46/108 for
every superposition or mixture. The 36 stored binary frequencies of the
higher test certify 23.5 per million by the [six-input bound](escape.md#how-36-binary-frequencies-suffice).
At absolute error 10⁻⁸ per frequency over 23 per million remain.
Blocking the contacts entering the gap gives zero even before testing
colours, as in the [blocked control](escape.json).

## Why every compact input can open the middle

For this part drop the colour and price requirements. Allow **all 113,400**
orders of two copies of each of five names on seats 1 through 10 and
arbitrary coherent superpositions with their electric readings. The two
vacancies must start at 0 and 11.

The first possible central gap occurs at 11, and the next visit preserves
it. The left vacancy must hop at counts 1, 2, 3, 6, 9 and the right one at
3, 6, 9, 10, 11. Delaying any crossing misses the last available visit.
The forward and backward vacancy sets intersect in exactly one pair at
every intermediate count. This restricts which amplitudes contribute
without measuring a path.

Every hop maps each occupied order to itself with a nonzero factor. Other
visits are unitary on the occupied orders. For a hop with change δ in Q
the squared factor is (g sin(w)/w)² with g = π/4 and w² = g² + (δ/216)².
The prefix lies between −6 and 6 before and after the hop. Changing it by
0, ±1 or ±3 gives |δ| ≤ 27. Thus g ≤ w ≤ √(g² + 1/64). The sinc decreases
here. Bounding it below by 1 − w²/6 + w⁴/120 − w⁶/5040 and using
3.1415 < π < 3.1416 gives, by ten successive norm bounds,

    .000924 < probability of the two middle vacancies ≤ 1/1024.

The [test](test_first_gap.py) checks the rational lower bound. The original
six give .00097092 to .00097541. A coherent yes/no branch with transfer K
could in principle be followed by √.000924 K⁻¹, a contraction on the output
support. This would return any private input on that fraction of attempts
given coherent access to both pieces. Recovery in the sense of
[row 04](../row_04/SCOPE.md) can coexist with this separation. The vacancy
bound alone implies neither neutral fragments nor permanent escape.

## Could a conserved price completely separate the splits?

**No sharp threshold can put all six launches entirely below it and all
384 higher splits entirely above it.** This holds for *any* Hermitian
price J commuting with the sweep U on this same release, including the
[conserved duration response](../consensus/lapse.md) averaged over the
four visits. The argument needs no choice of energy zero.

Write W = U³ and S for the projector onto the 384 higher splits. For any
normalized signed launch x, the pass probability p = ‖S W x‖² exceeds
c = 23 × 10⁻⁶ at the stated frequency tolerance. On fresh trials ask the
binary question S at count 12, keeping alternatives within yes coherent.
A pass prepares y = S W x/√p. Compare J on y and on separately prepared x.
The test S can change J. There is no joint reading along a trajectory.

For any price band with spectral projector E let δ be the chance of
missing it at launch, and z the chance of finding it on y. Since E commutes
with W, splitting the overlap ⟨y|W x⟩ across E and its complement gives

    √p ≤ √((1 − δ) z) + √(δ (1 − z)),
    z ≥ max(0, √(c (1 − δ)) − √(δ (1 − c)))².

The second line follows by taking the difference of the angles of the
two unit vectors in the first line. Even a launch tail of one per million
leaves over 14.4 per million in the band on y. If the band misses every
split, every launch has a tail larger than c.

If E contains all prices seen by the six launches, let P project onto
their span. Then E ≥ W P W†, so S E S ≥ S W P W† S. The latter has six
nonzero eigenvalues above c by the same transfer bound. Its trace is the
sum of the six recorded pass rates. Dividing by 384 shows that at least
one individually prepared higher determinant has band probability above
2.69 per million, even at the stated tolerance. This does not identify
which one. Now take P to be **all** compact orders, S all central gaps
and E all price lines seen anywhere in that larger launch span. The two
dimensions agree. The vacancy proof therefore gives S E S ≥ .000924 S
on the entire gap space, including every higher determinant. The larger
band need not be present on a single signed input.

**Means can still differ.** For the same x and y, let μ and σ denote price
means and standard deviations. Even allowing ‖[J,U]‖ ≤ ε,

    |μᵧ − μₓ| √p ≤ (σₓ + σᵧ) √(1 − p) + 3ε.

Expand ⟨y|[J,W]|x⟩ about the two means. Each centered vector is orthogonal
to its own input, leaving at most √(1 − p) of the other vector. Three
sweeps cost at most 3ε. This bounds a proposed narrow-line contrast.
Randomized visit readings give the conserved mean only. Testing widths or
bands would require separate calibration of J. No separation work, fragment
lifetime or measured J spectrum is inferred here.

## Can different weak-seat phases rescue the original price comparison?

Keep the original signed colour tensor. Give the 27 weak-seat choices in
each of the six inputs **independent amplitudes**, allowing all mixtures as
well. At count 12 the higher-only test still has a lower bound above .459
per million for these 162 columns. But the initial odd sign can now fail.
Compare only splits cheaper than this preparation's own launch mean.

Write μ = 108 ⟨H₄⟩ at release. Let Gᵣ give the probability of the central
neutral determinant test with Q ≤ r. Use the first applicable row below.
The quantities are in squared-cut units. The weakest bound here requires
exceptionally fine resolution.

| r | Upper limit T on μ | Lower probability in the rounded bank |
|---:|---:|---:|
| 12 | 13.005 | 5.98 × 10⁻¹² |
| 13 | 14.2 | 2.999 × 10⁻⁹ |
| 14 | 16.015 | 2.30 × 10⁻¹³ |
| 16 | 17.1 | 2.999 × 10⁻⁹ |
| 17 | 20.1 | 4.999 × 10⁻¹⁰ |
| 20 | 29.1 | 7.999 × 10⁻¹⁰ |
| 29 | unrestricted | 1.999 × 10⁻⁷ |

Each selected r is strictly below μ. For the first row, eight launch words
have Q = 12. Two are odd under S₅ and the other six exchange with words
costing at least 13 electrically. On a mixed two-word block the minimum is
at least 12.5 + a − √(a² + 1/4) > 12.49 for a = 27π. The other blocks
already cost at least 13. Later rows overlap by at least .005. A measured
interval for μ of width less than .005 therefore suffices when the upper
endpoint selects the row. The comparison is between an ensemble mean and
a possible lower outcome on other copies. It does not compare energies of
the same individual trial.

**Control.** The [receipt](first_gap.json) gives an exploratory launch with
18 nonzero coefficients. Normalize the listed complex integers in the
original order of the six columns, then the 27 layouts in lexical order,
starting at index zero. The simulated probability through Q = 28 is below
10⁻¹⁹, rising above 2.14 per million through 29. This rules out assigning
the last row's guarantee to the smaller detector.

## How to check the bound

For each cutoff reconstruct Gᵣ from 162² binary frequencies using the same
sum and quarter-turn settings as for the six. They are computed by
polarization and rounded to 10⁻¹⁶. All thresholds use the same terminal
outcomes. Put B = Q + 27 × 3.1415 (I − S₅) on the launch columns. Since
B ≤ 108 H₄, a positive certificate

    Gᵣ + λ(B − T I) ≥ c I,     λ ≥ 0

implies probability at least c when μ ≤ T. The last row and higher-only
test use λ = 0. The [script](first_gap.py) records the chosen multipliers
and regenerates the banks. It checks a rounded Cholesky factor by exact
integer products. An absolute row sum below 2 × 10⁻¹⁴ bounds the Hermitian
residual. The stored lower bounds already subtract it.

An absolute frequency error ε adds operator uncertainty at most
(1 + 322√2)ε < 457ε. Even the weakest row retains over 1.8 × 10⁻¹³ at
ε = 10⁻¹⁶. The higher-only bound retains over .459 per million at ε = 10⁻¹².
These are sufficient calibration requirements. Integer checks certify the
rounded banks. Direct unrestricted propagation checks selected coherent
inputs. Neither supplies a formal enclosure of simulation error or an
achieved counting precision. The price and cutoff choices are exploratory.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.first_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_first_gap"
~~~

Use `--mounted` on the first command to check the mounted priorities.
