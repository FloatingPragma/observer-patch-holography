# How much does an opened group weigh on the active price meter?

**The same three N tags can pass with both gaps open and an active
price below the launch price.** Start with the [G16 test](credit_sector.md).
Let all eleven visits run without a further check. At D11 the least
price in the terminal test is 14.498526 rungs. On other trials the same
tags and gaps pass above 184 rungs. The [16.404265 threshold](credit_sector.md)
concerns a ceiling at every switch. A low final price alone cannot certify
a low peak or persistent binding.

[Calculation](credit_free.py) · [Readings](credit_free.json) · [Independent checks](test_credit_free.py)

## 2a · A joint terminal check

Use the [same path and low pairs](first_credit.md), Level 202 radius 7,904,
release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep companion 1557807087, faces and exterior parked. These are simulated
follow-ups. Start on 446…455 before A and count continuing records
including waits. Use each original preparation directly. On a separate
N arm require the three tags and electric price 16 at G before launch.
Count all misses. One rung is 1/108 radian per record with the same
444 × 9 subtraction on P.

At D11 let 1557806156 through 1557806862 in [path order](credit_free.json)
compare their twelve reports. C denotes a positive, U the upper, L a
lower and a dot a vacancy. Require all three positive pairs even. Accept
the following alternatives together, preserving coherence.

| Guide | 444…447 | 448 | 449…451 | 452 | 453…455 |
|---|---|---|---|---|---|
| N | .CCL or .CLC | . | CUC or UCC | . | CLC or LCC |
| P | .UCC or U.CC | . | UCC or CUC | . | CCL |

The D turns on 446–447 and 449–450 preserve this test. No other turn
touches stock on it. At 446–447 the N cuts for CL and LC have equal
square and the P pair is even. At 449–450 the first middle order in
the table gives total electric price 14 N or 40 P. Swapping to the
other order changes it by δ=+1 N or −1 P. With g=27π and
h=√(g²+1/4), the active totals on the even 446–447 branch are

    14.5 + g ± h on N,   39.5 + g ± h on P.

Odd 446–447 adds 2g. Read the active total and the high or low branch at
449–450 together with acceptance. No individual stock order is recorded
in this experiment. At the least price both branches are low.

| Input | Joint rate at the least price | Joint rate with 449–450 high |
|---|---:|---:|
| Original N | >2.7 × 10⁻⁶ | >3.0 × 10⁻⁶ |
| Original P | >5.7 × 10⁻⁶ | >1.4 × 10⁻⁶ |
| N with G16 | >7.8 × 10⁻¹¹ | >9.0 × 10⁻¹⁰ |

The high column starts at 184.1474769 N or 209.1474769 P. Both bounds
hold for every mixture or coherent sum of the two launch lines.
A [sharp conserving supplier](spread_bank.md#how-the-instrument-pays)
on G16 gains 1.50147 rungs at the low answer. Use the full guard for
intermediate switches. The answers commute with the terminal price.
Preparations, available interim credit and detector reset are separate.

**An independent comparison.** On other copies distinguish the first and
second middle orders, with rates x,y. Put α=(h+δ/2)/g. The low vector
has ratio α:1 in these coordinates. Thus the high frequency is at least
(√x−α√y)²/(1+α²) by the reverse triangle inequality. On the first
original N line this predicts at least 75 per million before errors.
The actual detector gives about 139. A prepared low vector alone passes
both order checks on separate copies but has zero high probability.

## 1 · A bound independent of age

The same argument applies at **every** unmonitored count n≥3, with
one neighbouring sweep of price readings. Use the 456 mobile sites.
At n require the ordered charges and two positives per triple, at least
d≥1 vacancies in both gaps and electric price at the
[idle bound](idle_gap.md), 12+2d N or 56−16d P. Call its frequency x.
Any subset of these words can be chosen. Internal charge order,
translation and colours can vary.

At equality the middle triple in N must be CUC. Its first C faces
U or a vacancy to its right, on the zero field cut. In P the middle
triple is UCC or CCU. Its first C faces U or a vacancy to its left,
on the −1 cut. These statements follow by testing the 27 packed orders
and allowing additional vacancies only on zero-cost cuts after inserting
the two d gaps. Swap that C with the indicated neighbour. The change
is exactly δ. These partner words have frequency y on the same
occupancy reader. The map is injective since the moved C is the third
positive in both words. One can also keep the same three positive-pair
signs in x and y.

On fresh copies read one active matching at a time, visits n−2 through
n+4. Each link occurs once. Let pⱼ count any upper active link branch
on visit j. Each local price consists of its squared cut plus g times
identity minus g times the swap. The upper branches cost at least 2g,
the lower at most 36. One may restrict the count to matching orbits
intersecting the selected words or partners. This collective yes test
preserves coherent alternatives in each orbit. Then

    (√x − α√y)² ≤ 53 Σ pⱼ.

To prove it, partition the pairs by the visit serving their distinguished
link. At that contact the vector of differences of paired component
norms, first minus α times second, has norm at most
√(1+α²) √pⱼ. This follows from the two-link-order projection above,
summing over disjoint pairs including spectator degrees of freedom.

Between that contact and n, a full visit acts as a common phase on
its all-low subspace within each matching orbit. Extend that phase
to the entire orbit. The error from using it has norm at most 2√pᵢ
on the selected words and partners, since the two unitaries agree on
the low sector. The same bound holds backwards. Thus the difference
vector for each visit gains at most √(1+α²) times twice the sum of √pᵢ
for strictly intervening visits. On each side of n, starting nearest,
these bounds form a lower triangular matrix with ones on the diagonal
and twos below it, of size at most four. Its squared norm is below 26.
For size four the leading minors of 26I−MᵀM are 13, 121, 741, 11441.
Sum the squared group bounds and use 26(1+α²)<53. The reverse triangle
inequality gives the displayed result. No assignments of work to
individual unseen histories enter it. A common error ε per pⱼ costs
371ε on the right. Use intervals for √x and √y.

This controls a contrast of two observable populations even when
the duration greatly exceeds the [launch-to-stop bound](credit_sector.md).
Their ratio can make the contrast vanish. The result gives no upper
bound on all unmonitored openings from the launch price alone. It
leaves long-term survival of the three tags, mass ordering and both
absolute masses outside the [OW-04 persistence result](../row_04/SCOPE.md).

## Checks

The calculation uses the [first opening cone](test_first_credit.py)
and every electric phase. The tests diagonalize the whole D generator
on the accepted words. Use the [four input probes](release_gap.md)
at scale 10¹⁸. Allow 10⁻¹³ numerical error per rate, hence 4 × 10⁻¹³
on its reconstructed form. Subtract the [launch allowance](free_pair_gap.md#numerical-scope)
10⁻⁵ in amplitude before squaring. For G16 multiply this allowance by
the recorded transfer Frobenius norm plus 10⁻¹⁰. No sample resolving
the rare answers is assumed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.credit_free"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_credit_free"
~~~
