# An area measurement that could distinguish two explanations

Move one ordinary grant between homes 0 and 3. Keep the other three grants fixed. Observer 47 repeats the same six measurements for each placement: the first detectable response from 13, 51 and 1, with immediate answers and with a two-mark wait at the target. A missing return is itself retained. There are eight matched pairs on each of three bounded Level 202 openings. All six readings agree within every pair on 1501 and 1502. On 1503 seven pairs agree. Only the following pair differs. [All paired readings](pairs.json) · [Original instruments](../README.md)

| Source placement on 1503 | 13, immediate / waited | 51, immediate / waited | 1, immediate / waited |
|---|---:|---:|---|
| 10, even | 5 / 7 | 8 / 14 | silent / silent |
| 11, odd | 5 / 7 | 8 / 12 | silent / silent |

Each entry is counted between reference payments on 47’s own clock. The wait is counted on the responder’s clock. The three targets are measured on separately mounted repeats of the same source clearing.

## What the entropy prediction would require

Take the triangle with vertices 13, 47 and 51 as the **whole** physical face. The fixed-proper-volume argument then requires η times the odd-minus-even mean area to be ln(3)/2. Here η is the independently calibrated coefficient converting proper area to entropy. Write each pair’s normalized difference as δ = η(A_odd − A_even). Across eight pairs the required sum is **4 ln(3)**. If one rule assigns area from the six return readings alone on opening 1503, every pair whose readings coincide receives the same area. The whole sum must then appear in **δ₁₁,₁₀**. On the other two openings all eight differences cancel. [Entropy and whole-face hypotheses](../../README.md)

There is also a bound from 47’s independent, unsteered flights on 1503/11. On grant 43, 47 records the bounding issue at its credit 1921 and the receipt at 1923. The intervening path traverses each side twice. Allowing for both endpoint positions within their credit windows gives a three-credit upper bound. If c bounds signal speed and T bounds the elapsed time per enrolled credit window, the perimeter is at most 3cT/2. An equilateral triangle with each side cT/2 satisfies every recorded within-flight inequality. Its area, **√3(cT)²/16**, is therefore the largest compatible with those inequalities. No positive lower bound for the area on placement 10 is needed. Combining the two experiments requires the physical triangle to describe the same preparation across the different instruments and stay sufficiently stationary during that flight. Both the Euclidean triangle description on this scale and the independent clock and speed calibrations are premises. [Flight reconstruction and certificates](../../README.md) · [Exact replay](read_pair.py)

Let K = η(cT)². A reader of the six return intervals alone on 1503 could meet the entropy requirement only for **K ≥ 64 ln(3)/√3 ≈ 40.59**. There is also a direct prediction for a new ruler even if area depends on other records. At least one of the seven pairs with identical return readings must have

**δ ≥ [4 ln(3) − K√3/16]/7.**

This follows by subtracting the largest possible contribution from pair 11/10 and averaging the other seven. At the [previous illustrative calibration](../../README.md) K = 8√3 ln(3), the lower bound is **5 ln(3)/14 ≈ 0.392** in normalized area. That calibration was chosen to illustrate feasible triangles. It has no independent physical measurement here.

An observer experiment could now compare independently calibrated areas on those seven specified pairs at matched proper volume. A simultaneous upper bound below the predicted contrast on all seven would falsify the combined premises at that calibration. The experiment must identify the same face and propagate the errors in area, K and the volume match. The present records establish the six signal timings and the conditional bound. [Finite inequality](Bounds.lean)

Run `python3 -ISB read_pair.py`. It checks all pairs, the flight inequality, attainability of the area cap and the exact coefficients.
