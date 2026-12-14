# Can one clock and two returns measure the missing area?

**One equilibrium reference and two changes give a test that cancels both the unknown gain and the area zero.** On the same three colour experiments the reciprocal rule predicts an area fraction between .3210 and .3321. The product rule predicts .2690 to .2789. Angular radar would measure this fraction independently. Only the colour readings have been taken on v4. The radar controls are synthetic.

[Calculation](area_ratio.py) · [Readings and controls](area_ratio.json) · [Independent checks](test_area_ratio.py) · [Why a second equilibrium is harder](unique_reference.md)

## What observers 0, 16 and 12 compared

Use the [first-arrival experiment](prompt_balance.md) on the Level 1 0–16–12 path, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The follow-up uses the same two ordered contacts, independent copies, supplied launch mixtures and colour measurements. Keep all outcomes. The third preparation mixes one part of the reference with four parts uniform on the high branch. Hide the draw. All 26 channels retain positive weight.

| Preparation | Repeat at 0 after two counts | After four | After six | Pooled contrast C in either direction |
|---|---:|---:|---:|---:|
| Reference ★ | .694031 | .459845 | .453130 | .208954 |
| Uniform U | .673077 | .427885 | .448317 | .240385 |
| High mixture H | .601010 | .398664 | .551261 | .348485 |

The two-count repeat predicts p = 3 − 4R₂, then C = (1+3p)/8. Both directions are measured separately with the twelve tag rays and their blanks. The four- and six-count repeats also recover the mixture without using the two-count reading. These are simulated probabilities. The assumed accuracy below is a design tolerance.

## A prediction before any radar measurement

Test one prescription A = α f(C) + β for proper area throughout this family, with α positive, β common and either f(C) = 1/C or f(C) = −log C. A term proportional to volume cancels only for matched proper volumes or after an independent correction. The [two entropy ceilings](product_zero.md) alone do not imply either finite prescription. At the reference their linear slopes agree after calibration. A finite comparison can still separate them.

    F = (A★−A_U)/(A★−A_H) = [f(C★)−f(C_U)]/[f(C★)−f(C_H)].

Both α and β disappear. The fraction increases with the first and last areas and decreases with the middle one, so corners suffice for interval errors. At ±.0001 in each tag and blank probability the normalized contrast error is at most .0003. The two intervals above are disjoint. An intermediate result could reject both rules. No second equilibrium or flat target is needed.

## A radius from one local clock

Let Inner sit at the boundary of a ball of unknown area 4πR². Inner compares two round trips on its own clock, launching at positive sines a < b relative to the outward radial direction. Two stationary reflectors on a common outer sphere reply along the reverse rays. Subtract the smaller round trip from the larger and halve the difference to obtain D. Equal turnaround delays cancel. A central observer independently measures the separation ΔΦ of the reflectors about the centre. Use one plane with angles measured from the Inner radial line, on the same side, with known winding. If ΔΦ is common across the three trials even its absolute size drops out of F.

Assume a static spherical annulus and direct transparent rays in the [same clock and optical geometry](../row_27/exterior.md#the-records). Normalize the lapse to one at Inner and light speed to one. In optical radial distance u the metric on the plane is

    ds² = N(u)² (−dt² + du² + W(u)² dφ²),    W(0)=R.

For an outward ray of launch sine s, angular momentum divided by energy is Rs. Integrate to the common outer optical radius, with y=R/W. Flight time in Inner units and swept angle satisfy

    T(s) = ∫ (1−s²y²)^(−1/2) du,
    Φ(s) = ∫ sR W⁻² (1−s²y²)^(−1/2) du,
    Φ′(s) = ∫ R W⁻² (1−s²y²)^(−3/2) du,
    T′(s) = R s Φ′(s).

Thus D/ΔΦ is R times the mean sine weighted by Φ′ on [a,b]. It needs no synchronization with the reflectors and no assumed strength or density profile. The lower bound on that mean is (a+b)/2 since Φ′ is increasing. The upper bound b always works on a regular outward branch. A third direct outward ray clearing the annulus at sine at least g > b gives a tighter bound. Then y ≤ 1/g everywhere. Each integrand of Φ′ divided by (1−s²/g²)^(−3/2) decreases or stays constant with s. So does their integral. Weighting the comparison distribution by this decreasing ratio can only decrease its mean, by pairing any two s values in the covariance. Integrating the comparison density gives

    L = (a+b)/2,    h(s) = √(1−s²/g²),
    U = [a h(b)+b h(a)]/[h(a)+h(b)],
    D/(U ΔΦ) ≤ R ≤ D/(L ΔΦ).

Both bounds on the mean increase with either endpoint by truncation of a positive density. Squared radii suffice to measure F. A common multiplicative clock scale cancels too. A varying reflection delay, unrecognized change in angular separation or different light and clock geometries can invalidate the inference.

## How sensitive must the measurements be?

Try a=.46, b=.50, g=.79. Allow ±.00002 on each launch sine and ±.0002 relative error separately on D and ΔΦ, including all delay and angle corrections. The upper radius divided by the lower is less than 1.00191. For the **instrument control only**, supply separate flat annuli from R to 2R with radii proportional to √f(C). For each sine use the flat chord length R[√(4−s²)−√(1−s²)] and angle asin(s)−asin(s/2). Give only time differences, angular differences and launch information to the estimator. This yields .3182–.3348 and .2633–.2846 for F respectively. The two controls illustrate resolution at these particular radii. A large offset can shrink the area differences below that resolution. Independent checks integrate rays through curved optical profiles and show a 1% unaccounted error in D can exclude the correct radius.

The [Level 1 phase marker](phase_ruler.md) supplies no such pair of outward rays. The [Level 3 detector](../row_27/front_current.md) measures a different preparation. Neither establishes a surveyed annulus around this source. A successful ratio test would check the shape of a proposed area response. The absolute normalization, the fixed proper volume variation, the identification of stress on that region and the exterior propagation still require the [Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L266-L292). No clock shift or bend used to test OW-27 should also be used to fit this calibration.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.area_ratio"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_area_ratio"
~~~
