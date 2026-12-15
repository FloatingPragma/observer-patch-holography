# Can the pulse be distinguished from a change of clock?

**Four marks suffice in the calibrated central field.** The interval entropy by itself admits a perfect imitation by a conformal vacuum with a changed clock. The same imitation predicts a change in correlations between marks on opposite sides of the pulse. The displaced field has zero such change in the limit. Combining both readings also bounds the energy without knowing the shape of the centred pulse.

[Detector](clock_rectangle.py) · [Numerical results](clock_rectangle.json) · [Checks](test_clock_rectangle.py) · [Four finite identities in Lean](ClockRectangle.lean) · [Six-mark reconstruction and replay](six_marks.md)

## 2a · Compare the same marks twice

Use C's aligned continuing records in the [signed experiment](mark_limit.md). Choose the two early marks a=1/8,3/8 and the two late marks b=5/8,7/8 on C's comparison clock m. On fresh trials C compares each interval's entropy response Y and the log derivative H of the absolute real ordered correlation between its ends. Subtract vacuum with fixed cutoff and take derivatives at zero pulse strength. The ideal displaced field has central blank kernel −1/[4π²(b−a)²] in the flat gain convention. Separate endpoint gains can vary. Define

    R(X) = X₁₁ + X₂₂ − X₁₂ − X₂₁,
    z = Y/(2π) + c H/(24π).

R cancels independent additive terms from the two ends. In particular it cancels local log gains. With no assumptions on these offsets, an informative set of comparisons must have a cycle in its early-to-late graph. A forest allows arbitrary edge readings by assigning the endpoint constants in order from a root. Four edges are the minimum.

**Clock control.** Take as the alternative a chiral conformal vacuum of known positive central charge c and a weight-one current under a single smooth increasing change m↦m+t v(m). The [interval formula of Bianchi and Smerlak, eq. 9](https://arxiv.org/pdf/1404.0602#page=3) gives

    D(a,b) = [v(b)−v(a)]/(b−a) − [v′(a)+v′(b)]/2,
    Y_clock = c D/6,         H_clock = −2D.

The second identity follows by transforming the two factors of the current and its inverse squared separation. Thus R(z) cancels the clock contribution even in a sum of independent first variations. The chiral interval is a comparison model for the central scalar channel. This argument requires the same endpoints and regulator prescription in both measurements. It makes no assumption that the whole four-dimensional theory is chiral.

**Why every entropy reading alone can be copied.** For the compact wave h take v and its first two derivatives zero before the pulse, with v‴=−24π²h²/c across it. Work on a bounded domain containing the observations and take t sufficiently small. Two integrations by parts with f=(m−a)(b−m)/(b−a) give D=−∫f v‴/2. Hence cD/6=2π²∫f h², exactly the [enclosing entropy slope](compact_current.md). Beyond the pulse v(m)=−12π(Mm²−2Em+P)/c for the [three moments](six_marks.md). The [finite check](ClockRectangle.lean) verifies the equality on every enclosing interval. This imitation concerns the first derivative. It asserts no equality of the preparations.

**What separates them.** In the signed displacement limit the excess two-point kernel is t h(a)h(b). It vanishes on neighbourhoods of all four pairs of marks. In contrast the clock imitation requires R(H)=−12R(Y)/c. For the two pulses at c=1 it predicts **+133.73636** and **+267.64658** per unit strength. Regardless of endpoint offsets, at least one log derivative differs by at least a quarter of that amount. Any finite positive c gives a nonzero difference. No upper bound uniform in arbitrarily large c is presumed. For arbitrary enclosing early and late pairs the mixed derivative of f with respect to a,b is −2f/(b−a)², so R(Y)<0 for every nonzero smooth interior pulse.

## What can be weighed

For a pure displacement, or one with the common clock contribution removed, put I=P−E+M/4=π∫(m−1/2)²h² dm. On the four marks above

    B = −8R(z) = M/2 − 32 I/3.

For a pulse centred in energy at 1/2 with support within w of the centre, E=M/2 and 0≤I≤w²M. Therefore B≤E≤B/(1−64w²/3) for a positive denominator. Endpoint-independent errors at most ε in each corrected score cost at most 32ε in B. Propagate them before dividing. A moving centre requires the [six-mark rule](six_marks.md) on z, which also removes the clock error.

| Half width w | B in the field limit | Upper bound | Independent stress estimate | B from finite mode counts |
|---|---:|---:|---:|---:|
| 1/80 | 14.189869 | 14.237326 | 14.202166 | 14.189864 |
| 1/160 | 28.398184 | 28.421869 | 28.404333 | 28.396777 |

The intervals use the limiting field. The final column is a separate finite detector calculation with ideal endpoint response H=0. Its truncation does not carry the rigorous continuum bound.

## Which instruments support the comparison?

**Finite colour paths.** Two pairs with the same hidden sign test the displacement product. Their independent tap readings are blind to changes within one pair. The [simultaneous control on one pair](pair_control.md) uses two local settings to recover that missing real response. On the shorter experiment the log rectangle has a nonzero derivative .08768138/K for K equally weighted pairs.

For the six standard marks the displacement is exactly zero at each tap time by the imaginary contact law. For the same pair the product of two J operators has norm ≤8. Odd terms vanish by parity, so with squared launch norm d before normalization the absolute covariance derivative on the full weighted field is at most 4d N² max(wⱼ)/π. Divide each bound by the absolute blank covariance N²|Re Wₖ|/(4π) at that lag. Add the four bounds for R, or weight by the absolute [six-mark coefficients](six_marks.py) for E. At N=960 and K=N⁴ the first error is below .000009 and the second below .000007 for c=1. This is an analytic bound using the pilot tapes. No such large array was run. The bound tends to zero under the [collective scaling](mark_limit.md) for separated fixed marks. It concerns the specified displacement. A changed propagation law is a separate hypothesis.

**Counts on the effective field.** For each interval use the [thermal number instrument](compact_current.md) in modular coordinate s=log[(m−a)/(b−m)] with the origin reset to s(1/2). Integrate the signed displacement against exp(i x s) before squaring. In a band of width Δ with midpoint x, the normalized √frequency mode gains occupation

    Δ |∫h(m) exp(i x s) sinc(Δs/2) dm|² / x,     sinc(v)=sin(v)/v.

Weight this by the entropy derivative of the clipped thermal count and sum. Keep Δ=1/8 from 1/8 up to 960, giving 7679 disjoint bands. Clip at 1+ceil[36/(2π times the left frequency)]. For inverse thermal parameters β≥50 the discarded correction to the derivative β is below 10⁻³⁹ per unit occupation by the [geometric tail formula](field_entropy.py). Compute the means in log units. Extending the upper edge from 600 to 960 changes the narrow six-mark energy from 28.33491 to 28.39885. At 960 the middle normalized score differs from the other eight's prediction by less than .000033 in both examples. Increasing the time quadrature from 144 to 216 nodes changes each score by less than 10⁻¹⁰. The reference probabilities of some counts are extremely small. These are numerical expectations with supplied field modes. Finite counting accuracy, actual mode access and a physical area calibration remain open.

**Consequence for OW-26.** A measured pulse can be separated from a common vacuum retiming under the stated apparatus assumptions. Its entropy can coexist with different physical volume changes. The [shell comparison](mark_geometry.md) exhibits that ambiguity and specifies an independent optical test.
