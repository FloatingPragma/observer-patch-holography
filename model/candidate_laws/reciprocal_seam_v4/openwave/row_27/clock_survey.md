# Which added clock survey would decide the sign?

**One weighted average of clock and ruler readings separates the baseline from both reversed-bend controls by sign.** Two of them agree on every [measured stress moment](clock_null.md). A finite survey can determine whether the sufficient sign used by [the bearing prediction](clock_closure.md) holds if variation between stations is independently bounded.

[Survey](clock_survey.py) · [Synthetic readout](clock_survey.json) · [Checks](test_clock_survey.py)

## 2b · A prospective observer comparison

Keep the same static spherical hypotheses, flat reference, uniform admixture and fixed areal stations as in the [Level 4 clock comparison](clock_closure.md). Let x be circumferential radius in units L from 1 to 2. The numbers below are slopes per unit admixture divided by the positive κ defined there. A common positive scale drops out of a sign test, provided the uncertainty and regularity bounds use the same units.

Inner sends two identified pulses to a stationary observer at x on the same path. Compare their proper spacing there with the emitted spacing at Inner. Subtract calibrated service drift. The slope of the log ratio gives n(x). Independently survey the local proper radial length per increment of area radius. Its slope gives h(x). Include the same ruler comparison at Inner. Record

    D(x) = n(x) + h(x) − h(1).

This needs neither synchronized clock origins nor a pressure detector. It does require calibrated clock rates, proper radial rulers and identified radii on the same preparations. The five registered holders have not supplied the intermediate stations. All survey rates here come from the synthetic optical controls.

With w(x) = 1/√(x²−1/4), the weighted radial null integral is

    J = ½ ∫₁² [w(x)−w(2)] D′(x) dx
      = ½ ∫₁² [−w′(x)] D(x) dx.

Both boundary terms vanish since D(1) = 0. Take y uniform on [0,1] and put

    Δ = w(1)−w(2),    x(y) = √(1/4 + [w(1)−Δy]⁻²).

The mean of D at this station times Δ/2 gives J. No derivative across clock stations enters the estimator.

## Finite resolution

Divide the y interval into N equal bins. In each bin draw one uniform location and also read its mirror about the bin centre, with all answers retained. Take the ordinary mean times Δ/2. This is unbiased for exact readings. Suppose g(y) = D(x(y)) satisfies |g″| ≤ M and each combined score is accurate to ε. The absolute error for **every draw** is at most

    (Δ/2) [ε + M/(12 N²)].

For a bin centred at c with half-width a, let F(v) be the mean of g(c+v) and g(c−v). Then |F′(v)| ≤ Mv for v ≥ 0, so the error at distance u from the centre is bounded by M/2 times the average of |u²−v²| over 0 ≤ v ≤ a. Convexity in u² gives the maximum at u=a, where the average is 2a²/3. This also allows deterministic endpoint pairs.

With N = 2048, M = 66,000,000 and ε = .25 the total is below .499. Allow .5 including decimal rounding. The error allowance includes calibration, finite-difference remainders and shared errors at Inner. For instance three slope errors of .06 each leave .07 for placement. With |D′| ≤ 640017, an error at most 10⁻⁷ in x suffices for this last part. These are requirements on the combined slope estimates, not single-shot precision.

| Control | Estimated J | Guaranteed interval rounded out |
|---|---:|---:|
| Baseline | .927 | [.426, 1.428] |
| First reversed bend | −22.748 | [−23.249, −22.248] |
| Reversal preserving all three moments | −22.137 | [−22.638, −21.637] |

A positive lower endpoint supplies the required sign under the other premises. A negative J alone does not determine the bend. The tests independently integrate D′ and check agreement.

## Where the smoothness bound comes from

On [these controls](clock_null.py), h has the form a+b(10t³−15t⁴+6t⁵) with t=x−1, b<9. Thus |h′| < 17 and |h″| < 54. For the larger perturbation put u=2x−3 and r=u². The first and second derivatives of u(r−3/11)(1−r)³ with respect to u are

    (1−r)² (−3+54r−99r²)/11,
    2u(1−r) (60−360r+396r²)/11.

Their magnitudes are below 2 and 18 respectively. Including the factor 160000 and both changes of variable gives |D′| ≤ 640017 and |D″| ≤ 11520054, also sufficient for the smaller perturbation. The derivatives of x(y) are Δ(x²−1/4)³ᐟ²/x and Δ²(x²−1/4)²(2x²+1/4)/x³. Both increase through x=2 and are below 2.32 and 6. The chain rule gives M above. No general bound on v4 geometry follows from smoothness of these examples. The [gap construction](clock_null.md) explains why finitely many readings without such control cannot decide the sign.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.clock_survey"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clock_survey"
~~~
