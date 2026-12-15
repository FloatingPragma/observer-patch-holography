# Can a fixed timing comparison resolve the held field settings?

**Yes, at the specified numerical resolution.** The seventh reading predicted by the first two pairs misses by less than .000088 in each incoming field. The held odd and even residuals are below .0000007. One overall calibration at the centre also brings every reading within .000274 of the ideal centred curve. The calibration matters. Without it the seventh differs from −560 by about .048.

[Rates and weights](refined_lags.json) · [Calculation](refined_lags.py) · [Checks](test_refined_lags.py) · [Original measurement](surface_readout.md) · [Held comparisons](field_contrast.md)

## 2a · Keep the preparations and change the time averages

Use the [same six homes, timing settings, two guides and six-return triggers](surface_readout.md) for group 4077605815. The receipt pins their recorded inputs. Keep all eight axial settings at N=2560, the same 32 polar directions, the same two signs and separate fields 0 and −1. This is a refinement following the first precision miss, using the same calculated experiments. The seventh setting is a replay after inspection. The detector still uses no inverse separation. Only the comparison weights change.

For each requested endpoint use that sweep and the following eight. Weight the readings in order by

    p = (10103,−25440,−45212,209760,438858,209760,−45212,−25440,10103)/737280.

These are signed scores, obtainable by averaging each stop on separate copies. Equivalently, choose a stop proportionally to |p| and multiply its sign by sign(p) Σ|p|. Draw the two endpoint offsets independently. Use their **same resulting lag and order** for both E and D paths before multiplying the returns. For two endpoints use the product of the scores. Thus a requested lag n gives Σⱼ qⱼ Wₙ₊ⱼ with qⱼ=Σᵢ pᵢpᵢ₊ⱼ. The common delay cancels. The absolute lag is always 25 through 768, inside the measured tape. Negative lags use reversed order.

### Derivation from the guide alone

Put rₙ=−π n² Re Wₙ for positive n. From the [return recurrence](guide_current.md), for even n≥2,

    rₙ₊₂/rₙ = 1−1/n²,       rₙ₊₁/rₙ = (n+1)²(n−1)/[n²(n+2)].

Using rₙ→1 gives

    rₙ = 1 + 5/(8n²) + 83/(128n⁴)
         + (−1)ⁿ [1/(2n) + 11/(16n³) + 143/(256n⁵)] + O(n⁻⁶).

Indeed the even expansion leaves an O(n⁻⁷) difference in the first recurrence. Summing backwards from infinity gives O(n⁻⁶) error since the product of (1−1/n²) over even n is bounded away from zero. The second recurrence gives the odd expansion.

At frequency θ put L=sin²(θ/2). Up to delay, p has response (1−L)²(1+53L/24+10103L²/2880). Its squared magnitude gives q and vanishes to order eight at π. Thus the alternating terms cancel through the displayed orders. The ordinary moments μⱼ=Σₖ qₖ kʲ have μ₀=1, μ₂=−5/24 and μ₄=251/1920. These solve

    5/8 + 3μ₂ = 0,       83/128 + 10(5/8)μ₂ + 5μ₄ = 0

by expanding Σⱼ qⱼ [n/(n+j)]² rₙ₊ⱼ. No positive timing lottery alone gives negative μ₂. A separate rational check with the binomial coefficients bounds the resulting relative tail error below 6.1·10⁻⁷ at **every** integer lag 33 through 760. The recorded detector uses the signs themselves.

## 2b · Which angular errors cancel?

Write G=twice the six-return odd probability. For X=(.5,0,0,0), u=(1,0,0,.5) the continuum forecast on these finite triggers is −G(X)G(X+su)/(.75s²). The polar factor relative to this forecast is .75 Σⱼ wⱼ/(1−νⱼ/2)². For the equal midpoint weights this is .99953047, the same on both signs and all four steps. It cancels in the slope and scales every homogeneous residual equally, yet shifts the absolute seventh by about .263.

Use positive weights on the **same** midpoints, solving for the least Euclidean norm among rules integrating polynomials of degree ≤12 against dν/2. This uses the angular rule alone. Every weight is between .019 and .038. The polar factor differs from one by less than 3.6·10⁻⁸. With this rule the maximum discrepancy from the finite-trigger forecast is .000068 or less. The seventh miss below is the signed difference from the extrapolation in [the original test](surface_readout.md).

| Field | Seventh | Seventh miss | Held odd | Held even | Seventh after centre calibration |
|---|---:|---:|---:|---:|---:|
| 0 | −559.9518760 | −.00008731 | −.0000000631 | −.0000006282 | −560.0002726 |
| −1 | −559.9517149 | −.00008731 | −.0000000631 | −.0000006282 | −560.0002732 |

The last column sets G(X)=.5 by multiplying all responses in that panel by [.5/G(X)]². This uses only the reference preparation. The comparison to the ideal −.5(.5+s)/(.75s²) requires this additional choice of units. The finite-trigger forecast and extrapolation use the original gains throughout.

## A sufficient rate tolerance

Keep the original axial word tolerance 10⁻⁸ with fixed calibration, so the stop choices remain unchanged. Allow 5·10⁻¹³ absolute error per guide sign probability and 10⁻⁹ per doubled trigger rate including calibration. On lags 25…768 the two return magnitudes are below .116 and .005. With the [pilot error factors](surface_readout.md) 4 and 4√2 the product error is below 3.4·10⁻¹³. Since Σ|q|<1.34 and both gains exceed .29, the reading error is bounded by

    π N² · 1.34 · .351 · 3.4·10⁻¹³ + 561 [(1+10⁻⁹/.29)²−1] < .0000073.

Here .351 bounds the perturbed product of gains. The sum of absolute coefficients including the seventh itself is 42, and the two held residuals cost at most 20 times the error. The centre calibration adds at most 561[(1−10⁻⁹/.4999)⁻²−1] beyond scaling the reading error by less than 1.001. The .0005 bounds survive these assumptions. They are sensitivity requirements on computed rates. Neither finite sample feasibility nor a physical choice of gain or clock follows.
