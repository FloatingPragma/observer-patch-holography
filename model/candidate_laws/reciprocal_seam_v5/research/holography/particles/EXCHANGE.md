# What the centre can read

The centre starts with a single charge. Three neighbours each
have the same different charge. Can a detector that sees only
the return of the first charge say anything about the other three?
It can read **every permutation average** of their colours. On
the declared release those averages suffice for any later history
of charge measurements.

[Experiment](PLAN.md) · [Grouping](GROUPS.md) · [Second setting](PULSE.md) · [Numerical receipt](replay.json)

## The charge detector

Use the ordered four-home tree of the [Collider experiment](https://github.com/muellerberndt/large-defect-collider/blob/bdc6d678ede93b2f9f143dc8f764bf515510fa3f/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--recover-spacings-from-a-single-receiver).
All four loads are one and the three internal links start at zero.
Hold the exterior fixed. Each return counts three further contacts
at the centre in the recorded order. Each stop uses separate copies.
Write q for the absolute difference in thirds. A displaced central
charge changes just the link to its present neighbour by magnitude q.
Thus the [law](../../../SPEC.md#release-and-detection) gives on each layer

    H = (π/4)(I−S) + (q²/108)(I−P) + bP.

S swaps the active ends with the prescribed field update. P asks
whether the central charge is home. The ordinary setting has b = 0.
The second instrument adds b = 0.001 at the starting position
on every layer. This is a controlled comparison. An extra 0.25 I
gives only a common phase at fixed layer count.

## Proof of sufficiency

Order the three remaining slots at each possible position of the
central charge. A swap either carries a colour past that charge or
exchanges two colours. In either case it gives a permutation between
the input and output orders. Each block between positions therefore
lies in the linear span of the six permutations. This property
survives sums, products and limits, including exponentials. It also
holds for the position projectors and for operations on position
alone. A retained history gives a product of such blocks summed
over unrecorded intermediate positions. Distinct retained records
contribute separate probabilities. Pulling any such question back
to the launch gives a Hermitian combination of the six permutations.

Write T, U, V for the expectations of the swaps (23), (12), (13)
and C+iD for the expectation of the cycle taking (a,b,c) to (b,c,a).
The inverse cycle has the conjugate expectation. The six real
numbers (1,T,U,V,C,D) therefore determine each probability. The
argument uses a fixed launch position and allows an arbitrary
spectator density matrix, including the reduction of a larger
preparation. A reading of individual colours requires another analysis.

For computation use three formal distinct letters. Their six orders
give the regular representation, in which the first column of an
effect lists its group coefficients. This gives a universal linear
formula, also when the physical letters repeat. [Implementation](exchange.py)
checks every column. [Native tests](test_exchange.py) compare all
four positions for all 62 sharp words and a coherent mixture with
an intermediate record.

The [interval test](test_certificate.py) exponentiates the three
24-dimensional generators at 448-bit precision. It bounds every
coefficient used in the forecasts within 10⁻¹⁰ and proves positive
Gram determinants after removing the normalization column.
In particular returns 20, 16, 28, 25 and 24 at the centre suffice.
For three available colours all five coordinates vary independently
near the maximally mixed distribution on six different orders.
Indeed the five traceless Hermitian combinations are linearly
independent there. A small traceless Hermitian perturbation preserves
positivity. Fewer than five fixed scalar probabilities therefore
leave some mixtures tied. At q = 4 two examples agree at the first
four stops to 10⁻¹¹ and differ by over 0.039 at stop 24.

## Separating the charge differences

Let f denote the ordinary return probability. Use just the two
combinations

    X = −f(4) + 2f(11) − 3f(29),        Y = f(29).

For a row (a,t,u,v,c,d) acting on (1,T,U,V,C,D), the two one-dimensional
representations give a ± (t+u+v) + c. In the two-dimensional
representation, the three swaps are reflections with traceless
matrix directions 120 degrees apart. The cycle has real part −I/2
and imaginary part along the remaining axis, with magnitude √3/2.
The two eigenvalues are

    a − c/2 ± √((t−(u+v)/2)² + 3((u−v)²+d²)/4).

These exhaust the regular representation since 1² + 1² + 2² = 6.
Take extrema to include every mixture. At q = 3 the two charges
are zero and −3 thirds. Each has only one letter among **singles**,
so only the symmetric representation occurs. The interval test proves

| q | X | Y |
|---:|---|---|
| 1 | above 0.490 | below 0.167 |
| 3 | unused | above 0.632 |
| 4 | below 0.477 | below 0.412 |

Test Y against 0.52 first. Below it, test X against 0.483. Abstain
if a confidence interval touches a needed threshold. Every opening
resolves correctly against the independently recorded charge difference.
The [pair calibration](RECEIVERS.md) preserves the separation.

## Reading exchange on one opening

The symmetric and alternating weights are
S₊ = (1+T+U+V+2C)/6 and S₋ = (1−T−U−V+2C)/6.
These projectors average the permutations with constant or alternating
sign. They commute with every permutation after transporting slot
order. Total weights persist under the unobserved release and
nonselective charge measurements. Conditioning on a selected outcome
can change them. A nonzero S₋ requires at least three available colours.
Even three distinct sharp letters have S₋ = 1/6. Its presence alone
proves neither entanglement nor statistics of the moving charge.

The ordinary three readings can hide that weight. At q = 4 compare
three distinct sharp letters to a mixture with S₊ = 4/15 and S₋ = 0.
Choose the remaining two-dimensional block by solving the three
ordinary equations for its three traceless coordinates. The
[certificate](test_certificate.py) proves the resulting vector has
length below 11/15, so this block is positive. Both preparations give
exactly the same three ordinary readings. Their shifted returns at
29 differ by more than 0.0017.

[Invert](pulse.py) ordinary 4, 11, 29 and shifted 11, 29. Test each q
separately. Exclude impossible unit moments, negative or excessive
projector probabilities and a two-dimensional vector too long for
its weight. Its coordinates are T−S₊+S₋, (U−V)/√3 and 2D/√3 up
to orientation. The shortest vector in the interval box must fit
the upper bound on 1−S₊−S₋. These necessary tests alone retain
one q for each opening. All shifted readings at 4 agree, with
largest residual below 0.61 of its allowance. Across all six
settings every opening also fits a sharp equality pattern. A fit
leaves any other preparation with the same averages tied.

| q | Openings | S₊ below one | S₋ above zero | Upper bound on S₋ half width |
|---:|---:|---:|---:|---:|
| 1 | 22,283 | 16,761 | 4,225 | 0.00655 |
| 3 | 2,313 | 0 | 0 | 0.00087 |
| 4 | 22,370 | 16,974 | 4,319 | 0.00047 |

The 4,319 have negative centres and the 4,225 neutral centres,
both with positive neighbours.

## Can an observer infer the sign?

The generator is even in the charge difference. The **multiplicity**
of a charge among the [single stocks](../../../base/electric.py) gives
an extra test. In thirds the letters read +1, +1, +1, 0, −3.
Both zero and −3 have just one letter. If three surrounding singles
have either charge, their colour state must be fully symmetric,
even after tracing out a reference. Thus S₊ strictly below one forces
the neighbours to have charge +1. This is a deduction using the
specified alphabet. Without its multiplicities it would fail.

With that background, q = 4 forces a negative centre and q = 1
forces a neutral centre. Use only the binary return frequencies,
the load-one launch contract and the stated controls. Compute the set
of allowed centre charges before looking at either signed charge.
The [reader](pulse.py) identifies **16,974 of 20,201 negative** and
**16,761 of 20,025 neutral** centres. It excludes no true charge.
The remaining **13,231** are tied. For a fully symmetric environment,
reversing the roles of the central and surrounding charges while
using identical letters for each new neighbour leaves every charge
return unchanged. Measuring one signed neighbour could break that
tie. The test assigns no unique positive centres.

The binary question itself needs a detector that can compare the
charge to its launch reading. These frequencies do not independently
derive the alphabet, the unit of charge or a lepton family.

## Comparison of instruments

The [first instrument](forecast.py)
independently recovers compatible mean weights. For the negative
centres in this group it gives S₋ = 0.16727 ± 0.00472.
Across all 14 groups ordinary and common-phase return 29 pass.
Twelve groups resolve the local change. The individual first-bank
forecast passes all 140,898 ordinary readings and rejects only
227 locally shifted readings. Direct paired comparisons resolve
136,673 changes and reject zero common shifts. The reader that
assumes completely symmetric surroundings fails on 33,735 openings.

## Can the centre predict where the charge goes?

The [motion comparison](motion.py) uses one published example of
each of the 62 sharp words. Selection uses the published sample,
but the predictor gets just eight ordinary centre frequencies.
Use 4, 11, 29 to select q. Add 20, 16, 28, 25 and 24, then solve
for the exchange averages with all eight. These are unperturbed
settings. They need no direct colour reading or phase control.

Predict the centre at 33, 41, 55, 64 and 101. Also reconstruct
all four detectors at 3, 5, 8 and 13, using the given order of
contacts. None of the latter stops enters the fit. They test spatial
transfer, including earlier stops, on separate copies. The published
sample and its rates have been inspected. This is a retrospective
test of the reduction.

All **310 later returns** and **992 position rates** pass. The
largest absolute errors are below 0.000033 and 0.000027 respectively.
The largest fraction of an allowance is below 0.531. Cyclically
displacing the three neighbouring detectors breaks at least one
comparison for every word. The upper endpoint for S₊ is below
one on exactly the 48 words where the published rank exceeds 13,
the limit for a sharp return in a four-position unitary.
Thus 1,008 of the comparisons concern examples outside that scalar
description. The 62 records do not supply separate later counts for
all 46,966 openings.

Use 2³⁶ copies per setting with M = 62·(2+3·22) in the following
bound. This includes both contrast tests and, for each possible q,
the 21 detector rates and the symmetric weight.

## Finite counts

The first instrument uses 2,768, 870, 19,077, 2,671,112, 35,377 and
35,377 trials in stop order 20, 16, 28, 25, 24, 30. The transfer
instrument uses 2⁴⁰ per setting. Take independent binomial trials
as in the simulated comparison. For a fixed linear forecast with
weights w on frequencies with counts N, use the simultaneous radius

    √(log(2M/0.001) Σ(w²/N) / (2n)).

This follows from Hoeffding's inequality and a union bound. Include
the independent tested frequency with weight −1 for a residual.
Here n is the number of openings averaged, one for individual tests.
Use an inverse weighted by √N and retain the constant term. Add
the absolute row residual on the five unit moments and
6·10⁻¹⁰(1+Σ|w|) for coefficient errors. Report unclipped estimates.

For the first instrument use M = 600,000 covering twelve comparisons
per opening and five per group. Condition group averages on the
disjoint 24 and 30 readings. Fit them with 20, 16, 28, 25 and
ordinary 4 and 11. For the second use M = 44·46,966 covering eleven
functionals and one held return for each q, six paired differences
and X and Y. Only the true q needs simultaneous coverage. The risks
are per analysis under the stated trial model. The settings and
contrasts were studied on public data. A future selection procedure
would need its own risk budget.
