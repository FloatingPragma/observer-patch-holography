# Can a pulse reveal depth while every station stays in the plane?

**Yes for three specified optical geometries. The charged guide fails that calibration.** In the same plane, all fifteen separations agree in the three geometries. A point pulse spreading in three dimensions predicts different intensities on just four paths. The earliest charged arrivals on the registered guide give the same probabilities on all neutral preparations. A later reading changes even on a control with the same source profile.

[Native rates and geometric sensitivity](normal_focus.json) · [Calculation](normal_focus.py) · [Native test](test_normal_focus.py) · [Ray integration](test_normal_geometry.py) · [Lean](NormalFocus.lean)

## 2a · Four arrivals, one matched source

Use the [six holders of 1235](guide_scale.md), Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. Reuse the [balanced launch](visitor_balance.md) and [visitor calendar](visitor_flight.md). Start a colour at L or R, attached to 2 or 5 respectively. Read charge at 1 or 6 at a single specified count on a fresh copy. Count every trial, including injection failures. The two arms of each sender have the same preparation. The receivers count their own continuing writes, including waits, from matched releases.

Prepare the uniform three-upper reference and add ±816 F / 2²⁰, +816 R / 2²⁰ or −V₀ / 4096 in the [profile convention](../row_26/bin_profile.md). The source R here names a redistribution, distinct from the right-hand guest. Use fresh copies for the unprobed exchange measurement. The [class comparison](../row_26/shared_ceiling.md) assigns the positive F change ΔQ = 1632/2²⁰ a fractional loss of mean log extension count ℓ = 9 ΔQ / 40 = .0003501892. This follows from the reference (5/4) ln 2. Positive R gives the same loss, the control gives zero.

Let Iᵢⱼ be a probability per launch through i towards j. Define

    W = ln(I₂₁ I₅₆ / (I₂₆ I₅₁)).

A positive factor per sender and per receiver cancels even if it changes between preparations. The proposed optical comparison treats 2 and 5 as the effective emitters. The actual launches at L and R require injection through 2 and 5. That gain cancels only if it is common to both destinations. A different angular response towards each partner would change the test.

| Choice of stop | Near at 1 or 6 | Far at 6 or 1 | ΔW on +F | −F | +R | Control |
|---|---:|---:|---:|---:|---:|---:|
| Earliest, writes 3 and 6 | .12499907 | .03124883 | 0 | 0 | 0 | 0 |
| Three writes later, 6 and 9 | .20331981 | .17561011 | .015298 | −.015369 | −.004339 | .007447 |

The rates in the first two columns use the uniform reference. No earlier questions are asked. For the earliest arrival the only paths from L are L221 and L234456. Each maps all twenty neutral inputs isometrically up to a common amplitude. With w²=(π/4)²+(1/216)² and P=((π/4) sin(w)/w)², the probabilities are P²(1−P) and P⁵. Reflection gives the two other paths. At the later stops histories interfere. Recording the earlier answer on the way changes even the blank rates.

## 2b · A comparison that could sense the normal direction

Use the three smooth rest metrics proposed for the spacetime paper as **supplied alternatives**. We give the entire construction here. In a ball of radius R, write s for radial length, u=s/R and μ for polar cosine. Take

    ds² + s² [1 + α u⁴(1−9u²/7) μ²] dΩ²,       |α| < 1/2.

The radial ranges are identical. The volume correction vanishes since the integral of u⁶(1−9u²/7) from zero to one is zero. The boundary area ratio is 1−2α/21. In radius units, a path joining planar points distance D apart in unit parameter time and rising to height h has energy at least (1−|α|h²)(D²+4h²) ≥ D² for D≤2. A straight planar path attains the lower bound D².

Assume an ultrastatic extension with this optical metric and a lossless point pulse with calibrated emission per solid angle. This is a specific use of [geodesic deviation and the Jacobi map](https://pmc.ncbi.nlm.nih.gov/articles/PMC5255571/). Locate the centre at the midpoint of 34. In contact units take R²=5. All fifteen [stopped field squares](guide_scale.json) agree with coordinates

    (−2,−b), (−1,−b), (−1/2,0), (1/2,0), (1,−b), (2,−b),     b=√3/2.

On the line of the four stations use axial coordinate t and height z normal to the plane. All first metric derivatives vanish at z=0. In Cartesian coordinates the correction to component tt there starts with α z² b² [1−9(t²+b²)/(7R²)] / R⁴. The normal sectional curvature is minus its z² coefficient. The in-plane transverse spreading at distance L is L. The normal separation j per initial angle satisfies

    j″ = α b² [1−9(t²+b²)/(7R²)] j / R⁴,       j(start)=0, j′(start)=1.

The beam area per solid angle is L j(end), so the intensity is proportional to its reciprocal. At first order integrate the coefficient of α with weight x(L−x)/L, measuring x from the sender. For a segment with axial midpoint c this gives

    j(end)/L = 1 + α f + O(α²),
    f = b² L² [1−9(b²+c²+L²/20)/(7R²)] / (6R⁴).

[Lean](NormalFocus.lean) checks the coefficients, the gain cancellation and the derivative of W given these two spreading slopes. The near and far values of f are 151/140000 and 3951/140000. Thus **dW/dα = 19/350**. Use α = 0 and ±21ℓ/2 only to set three trial sizes. The predicted shifts are 0 and ±.000199608 within .000000165.

For the error bound let β = |α| b² 9/(6R⁴). The integral operator for j(x)/x has sup norm at most β on either segment. The deviation from one is bounded by q=β/(1−β), with linear remainder at most βq. The four logarithms cost at most 4[βq+q²/(2(1−q))]. Relative errors ≤10⁻⁵ on each of eight intensities add at most −8 ln(1−10⁻⁵), small enough for disjoint predictions. This states a required precision for the optical model.

## What the comparison excludes

On the blank, exp(W) should be 81 for these point intensities. The front gives 16.00095. Even allowing a fixed correction per arm, it lacks the predicted response for either nonzero α. The later reading would also assign a shift to a change with no exchange or pressure signal. These facts exclude these particular readings as a calibrated measurement of the proposed response. The stopped field and the live charge trial use different contacts and clocks.

**The optical test itself has a limit.** Replace u⁴(1−9u²/7) μ² by u⁶(1−11u²/9) μ⁴. This smooth correction starts at z⁴, so the metric through second derivatives on the entire plane stays flat. The volume change again integrates to zero, but the boundary area ratio becomes 1−2α/45. Even ideal equatorial Jacobi data miss this family. An independent off-plane survey or a theorem restricting the metric is still needed for a general area inference. Neither ℓ nor the chosen trial α determines the gravitational coupling.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.normal_focus` from RER. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_27/NormalFocus.lean`.
