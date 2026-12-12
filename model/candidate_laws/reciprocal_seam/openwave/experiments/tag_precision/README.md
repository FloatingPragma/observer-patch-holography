# How much precision do the charged tags require?

**The same 36 assignments fail the original angle comparison.** The
high precision replay agrees with the historical probabilities and inferred
weights to the original absolute tolerance of 10⁻¹⁰. It finds 44 of the
108 historical angle coordinates outside that tolerance in degrees. Every
assignment still misses at least two of the three registered intervals.

[Design](DESIGN.md) · [Independent calculation](check.py) ·
[All assignments and precision failures](receipt.json) · [Tests](test_precision.py)

## What the two observers compare

In the [registered instrument](../../row_10/charged_tags/DESIGN.md),
source 1569405423 and receiver 1569405420 on the Level 202 opening
compare a charged work label at each end of a neutral passage. Sites 4
and 7 play the corresponding roles on Level 1. These are commissioned
copies on registered wiring. Each end uses the same three work filters.
The source reads a separate dimer on calibration copies. Its clock value
is twice the probability of return after half the dwell, less one.

The [signed columns](../../row_10/charged_tags/columns.json) give identical
work matrices on the two openings. The checker constructs each exchange
projector from its two displaced slots, adds the electric work and common
contrast, and exponentiates the resulting six-slot matrix. It verifies
the selected probe outputs on both openings. Each successful coherent
probe contributes amplitude 1/3. It retains the source probability,
independent arrival and joint tag counts before correcting for the
combined factor 1/81. Three of the twelve waits have unresolved delivery
and retain their joint readings without conditional fractions.

At clock values 3/4, 1/2 and 1/4 only the same-tag returns enter the
inversion. For each starting tag the three unknowns are the pairwise
products of the three mode weights. The three coefficients are
1−x, 1−cos(2 arccos x) and 1−cos(3 arccos x). Their scalar product
with those unknowns equals half the loss of same-tag probability
conditional on delivery. Positive weights follow by taking square roots
of ratios of products. The checker tests both normalizations, a unique
real frame up to signs, appearances and all reserved joint predictions.
The work overlap supplies an independent check after inversion.

## What the precision check changes

The calculation starts from the original columns and wait settings in
private 60-digit and 90-digit arithmetic contexts. They agree to every
digit printed in the receipt. Normalization and prediction residuals are
below 10⁻⁴⁵ in both runs. The work-ordered angles are 19.99318939159°,
1.79552340430° and 8.14440311682°.

| Numerical test | Largest absolute discrepancy | At 10⁻¹⁰ |
| --- | ---: | --- |
| Historical clocks and probabilities checked here | 5.00604 × 10⁻¹³ | Pass |
| Historical mode weights | 3.63865 × 10⁻¹¹ | Pass |
| Historical angles across 36 assignments, degrees | 4.78673 × 10⁻⁹ | Fail on 28 assignments |
| Mode normalization after one binary64 spacing change | 2.18579 × 10⁻¹⁰ | Fail |
| Mode normalization using only rounded historical fractions | 6.22289 × 10⁻⁷ | Fail |

The small product in the third tag enters a denominator. This amplifies
rounding at the receiver. Adding just 2⁻⁵³ to its survival probability at
x = 1/2, keeping every other input fixed, trips the mode-sum check.
This reproduces a route to the failure seen in a mixed test run. The
failed run did not retain its unrounded inputs, so the specific cause
remains unknown. The isolated historical replay passed. Its
[receipt](../../row_10/charged_tags/readings.json), code and tolerances
remain unchanged.

This retrospective numerical audit covers the equal-delivery, zero-winding
setting. The original contact audit and remaining controls retain their
own scope. No charged line is identified as a lepton flavour. No
propagation baseline, mass or new OW-10 evidence follows.

## Offline verification

Run from the RER root with Python and mpmath.

~~~sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/tag_precision/check.py --verify
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.experiments.tag_precision.test_precision
~~~
