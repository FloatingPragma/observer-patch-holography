# How far must a correction to the price reach?

**Four means on exactly separated preparations suffice to test a conserved price.** For one group of four, a sum of terms on at most six consecutive holders must miss at least one isolated-fragment mean by over .00147 radians per sweep. Arbitrary terms confined to either half are allowed. A test at the opposite end gives the same range requirement. Any conserved price matching all the means must have a term spanning at least seven holders. Whether such a term suffices remains open.

[Twelve readings](outer_pair.json) · [Calculation](outer_pair.py) · [Full visits and finite support check](test_outer_pair.py) · [Independent calibration](fragment_meter.md) · [Near separation without a range restriction](near_split.md)

## What is measured

Use the [signed ten](escape.md#one-launch-and-one-release) and same four-count sweep U on holders 0…11 from 1557806156 to 1557806862. The two halves meet between 5 and 6. Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac supplies the wiring. These are simulated follow-ups. Keep zero exterior, parked faces and all electric writes. Match continuing records including waits.

Use C for a colour, L for a lower, A for an upper and 0 for a vacancy. Each side has the alternating combination of its three colours. The following sharp stock reports are possible in the count-20 split. Choose the six original launches uniformly. Their individual outcome rates, including misses, range from 8.69 to 28.62 per million attempts for these four reports.

| Test | y | z | Tracked pair |
| --- | --- | --- | --- |
| Right | CLCCA0 0ACCLC | CCLCA0 0CCLCA | 10 and 11 |
| Left | ACLCC0 0ACLCC | CLCCA0 0ACCLC | 0 and 1 |
| Right, second | CCLCA0 0CCLCA | CCLCA0 0ACLCC | 10 and 11 |

S accepts the original inventory and alternating colours in each half with at least one central vacancy, as in the [marked comparison](near_split.md#what-if-all-tested-fragments-must-remain-separated). Set u = SUz and v = SU†y. Their squared norms are the success probabilities on fresh trial copies. Prepare independently the following four normalized inputs for each row,

    (y ± i u/‖u‖)/√2,    (v/‖v‖ ± i z)/√2.

Each passes S with certainty. Supply these coherent launch amplitudes and the phase calibration. The inverse sweep defines v by the source matrices. It can be synthesized with an independently calibrated analyser on the two isolated halves because the last bridge acts trivially on y. No reverse observer time is required. The four inputs are additional preparations. Detecting the sharp reports in the original release does not itself prepare the superpositions.

Measure each mean on fresh copies. For the reference F use the sum of the two separately calibrated duration responses. For either candidate X = F or X = J, subtract the plus mean from the minus mean in each pair and divide by two. Multiply the first result by ‖u‖ and the second by ‖v‖, then subtract the second from the first. This reads

    D(X) = Im(⟨y|X|u⟩ − ⟨v|X|z⟩).

| Test | ‖u‖ | ‖v‖ | D(F) | D(F) without bridge exchange |
| --- | ---: | ---: | ---: | ---: |
| Right | .707148 | .866026 | .00276827 | 0 |
| Left | .707108 | .866048 | .00236102 | 0 |
| Right, second | .707147 | .866049 | .00075939 | 0 |

The control recalculates u without the bridge exchange while retaining the electric wait. The isolated price commutes with that independent sweep. Fy and Fz each act on one half at a time, so both lie in S.

## Why a correction near the bridge fails

Let J be a Hermitian reading conserved by the joined sweep on this sector. With O = I−S, commutation gives

    D(J) = Im(⟨U†y|O J|z⟩ − ⟨y|J O|Uz⟩).

For the first two rows follow just the upper count on the tracked outer pair. On the right, z's upper at 11 can only reach 10 or 11 during U. The upper at 7 in y can get at most to 9 during the reversed visits. On the left, z's upper at 4 cannot pass 2 going left during U, while y's upper at 0 can only reach 0 or 1 during the reversed visits. The other upper cannot enter the tracked pair. Thus y and u are orthogonal, as are v and z. S commutes with these counts. If the part of J taking y and z outside S preserves the corresponding count, D(J) is zero.

For a range statement, project to the fixed inventory and count the span from the first changed holder to the last, inclusive. Every term on a consecutive interval leaves holder labels outside it unchanged. It may depend on diagonal records. Include any longer transfer made by an apparatus in the span. The bound concerns matrix elements of the price itself. A long evolution of short contacts can generate much longer terms in a conserved reading.

* In both O matrix elements it suffices to reject only on stock counts or on both middle holders being occupied. The first three visits preserve the two colour determinants. At the bridge with a vacancy, any actual transfer changes the stocks of the halves. Staying preserves both determinants. The inverse starts at two vacancies. Thus the extra colour rejection contributes nothing to these matrix elements.
* A term acting wholly in one half cannot reach a rejected stock layout from y or z. The opposite vacancy remains and the total inventory is fixed. A term across the bridge on at most five consecutive holders cannot reach either outer pair. This gives D(J) = 0 on the first two tests.
* On the left test, going from y to a rejected output of Uz requires changing holder 0 and reaching at least 6. In the other matrix element a rejected output of U†y has both central seats occupied, since its halves have the right inventories. In reverse order the vacancy at 6 must move through 7, moving the upper at 7 into 6. Holder 7 then has no upper. Going from z to that output must change 7 and at least one of 0 and 1. Each span is at least seven.
* For the second right test the upper at 7 in z cannot reach 11 during U. In U†y the upper at 11 can travel to 10, 9 and 8, stopping short of 7. Thus the two pairs of inputs are orthogonal before superposition here too. From y to any rejected output of Uz, holder 11 and some left holder must change. For a rejected output of U†y both central seats must be filled. Vacancy 5 must have moved to 4 in the last reverse visit. The suffix LCA on 9,10,11 either keeps A at 11 or has A or L at 10 after the reversed visits to links 10 and 9. These last two sites are CC in z. Changing 4 and at least one of 10 and 11 again requires a span of seven.

If the maximum span is exactly seven, agreement requires **at least two different intervals**. The left test needs 0…6 or 1…7. The second right test needs 4…10 or 5…11. This counts possible transfers and leaves open their magnitude and compatibility with conservation.

The [checks](test_outer_pair.py) enumerate all 2¹¹ choices of staying or swapping for each direction and replay all three tests in the 415,800-dimensional signed sector. No histories are measured during the sweep. These are exploratory choices among the sixteen minimum-price reports.

## Precision and scope

If e is the largest absolute mean discrepancy on the four inputs, then

    (‖u‖ + ‖v‖) e ≥ |D(F)| − |D(J)|.

For the stated sums D(J) vanishes. With error at most 10⁻⁶ on each F mean and each norm, allow 22 × 10⁻⁶ on the numerator and 2 × 10⁻⁶ on the denominator. F lies between 0 and 20. Each half-difference of its means is at most 10. This leaves e above .00173 on the first right test for span at most five. For span at most six the lower bounds are .00147 on the left and .00046 on the second right test. The tolerance is conditional on the specified inputs and schedule. Allow further error for J readout and for preparation. For approximate conservation subtract the commutator norm as well.

The [two-sweep comparison](outer_delay.md) reaches the required span and still fails the isolated calibration. The three tests constrain transferring the isolated calibration to a joined guide. A different nonlocal energy, a radiative contribution or a different physical separation criterion would require another test. No binding energy or mass ordering follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.outer_pair" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_outer_pair"
~~~
