# Is the electric stream already the quiet current?

**2a · Measurement and 2b · agreement.** The direct identification
of raw seam readings with disjoint pixels of the quiet sky fails
a sign test. The first four readings on the eight smooth projections
alone are inconclusive. [Longer comparisons](WINDOWS.md) reject
this direct identification on those projections too. Furthermore, their angular average is identically
zero. They cannot give the required central correlation by simple
averaging.

[Question fixed before counting](CURRENT_PLAN.md) · [Reader](sky_current.py)
· [Products and counts](sky_current.json) · [Checks](test_sky.py)
· [Four-event clock comparison](MODULAR_CLOCK.md)
· [Connection to the proposed ball](SKY.md)

## A necessary consequence

In the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
before **prop:cut-six**, the proposed quiet sky current has an
angular delta correlation and a negative inverse squared delay
correlation at separated times. For the same angular test at
four disjoint time windows with nonnegative temporal weights,
all six off-diagonal covariances must therefore be nonpositive.
Positive detector gains and independent centred readout errors
preserve this sign. The probability bound further assumes the
commuting separated reports, **including the detector errors**,
are jointly centred Gaussian. Finite cutoffs, broad overlapping
windows, time derivatives or a driven background need a new test.

For four centred Gaussian readings with this sign property and
positive variances, the probability all signs agree is at most
1/8. Normalize variances to one. Interpolate the covariance to
identity by scaling the off-diagonal terms to zero. The derivative
of the Gaussian density with respect to a symmetric off-diagonal
entry equals the mixed spatial derivative in those two variables,
as is seen by Fourier transformation. Integrating over the positive
orthant gives the integral of the density at the two zero faces,
which is nonnegative. Increasing those entries to zero therefore
bounds the positive orthant probability by \(1/16\). Sign
symmetry gives the result. Singular endpoints follow by continuity.

## The test on recorded signs

**1 · Preparation.** Use the first four writes of every one of
the [eight settlements](manifest.json), with receivers 0 and
79 or 319. Every history has at least five active writes. Do not
select a window by its readings. Each trial uses a fixed orientation
across writes. Count each seam or corner once.

* For the proposed stream use all eight orthonormal angular
  coefficients of the closing electric reading. Under the
  isotropic Gaussian hypothesis they are independent.
* Separately try the closing readings as independent disjoint
  angular pixels. Also test averaging the closing with the
  independent next opening, treating those two readings as
  measurements of one event. For the loop alternative take
  the central imaginary trace combination.
* As controls, reverse just the fourth sign or use the fresh
  opening differences, for which the common electric part cancels.

The binomial upper bound uses independence **under each proposed
identification**, including independent angular tests, preparations,
and noninformative availability of the initial window. It does
not assume independent histories for multiple observations of
a single seam. Distinct tests in the table share records.
The opening differences drive the transfers and can affect the
stopping time. Their row is a descriptive control with a nominal
tail. For the other rows noninformative availability belongs to
the hypothesis being tested.

| Reading | All four alike | Total | Upper tail at 1/8 | Count if fourth flipped |
|---|---:|---:|---:|---:|
| Transverse modes | 8 | 64 | 0.556 | 11 |
| Closing seams | 398 | 2,400 | \(3.75\times10^{-9}\) or less | 285 |
| Closing and next opening | 521 | 2,400 | \(2.87\times10^{-36}\) or less | 281 |
| Central loop reports | 122 | 816 | 0.0215 | 146 |
| Fresh comparison differences | 317 | 2,400 | 0.154 | 299 |

Both seam comparisons survive multiplying the tails by five.
The loop comparison does not. Excess persistence could come
from shared drive, temporal smearing, a different angular
covariance or a different detector. The calculation excludes
the stated joint reading, without identifying which clause fails.

The four-event ratio predicted with matched modular units is
0.044991, against 0.25 with equal optical steps. A ratio of
sample products with the wrong signs would have no calibration
under that argument. The four-window test here checks a prerequisite
of this specific direct reader. It gives no independent estimate
of the ratio and leaves other currents and scales open.
