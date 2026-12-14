# Can a rim clock and bearings check equal proper volume?

**Yes, with a calibrated lapse.** A survey of light crossing a static spherical region gives its radius and volume ratios across preparations without an absolute volume standard. Under the stronger constant-curvature calibration, one timing and one bearing determine both. A second launch can disprove that calibration.

[Predictions](chord_survey.json) · [Calculation](chord_survey.py) · [Independent integrations](test_chord_survey.py)

## 2a · The part supplied by v4

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [timed colour comparison](live_prompt.md) on the supplied reference and uniform releases gives contrasts .208954 and .240385 on all six directions. Their ratio is 1+a with .147 < a < .154 including .0001 error per probability. The [paired tags](live_lapse.md) compare separations of statistical arrivals. Neither measures a first light exit or a lapse profile. All optical records below are controls.

## 2b · A proposed comparison on one region

Test the candidate ball of 481 with 291 on its rim. At 291 send an identified pulse inwards at local sine b to the radial normal. At its first rim crossing have an array register it and immediately return it on the reversed path. Let T be half the elapsed proper time at 291 with delays removed. Have 481 compare the two rim directions to obtain the swept angle Φ in radians. Resolve windings and missed signals separately. Compare the two preparations using the same proper tick calibration and c=1. No common clock zero is needed.

Require a transparent regular static spherical ball with metric −N²dt²+dℓ²+r²dΩ². Use proper radial distance ℓ, area radius r, rim radius R and N=1 at the rim. Assume calibrated null propagation and w=r/(RN) increasing from 0 to 1 with positive derivative, so each nonradial launch has one simple turn. With U=dℓ/(RN dw), angular momentum conservation gives local sine b/w. Thus

    T(b) = 2R ∫ᵦ¹ U w / √(w²−b²) dw,
    Φ(b) = 2 ∫ᵦ¹ U b / (w√(w²−b²)) dw.

Take M=∫₀¹ 2bT db and J=∫₀¹ 3b²Φ db. For W use the same average as M, weighting each time element along the ray by the local N³ from an independent clock survey. Interchange the positive integrals. The integrals of b and b³ divided by √(w²−b²) from 0 to w are w and 2w³/3. Hence

    M = RJ = 4R ∫₀¹ U w² dw,
    W = 4R ∫₀¹ N³ U w² dw = 4V/A.

Here V=∫4πr²dℓ and A=4πR². For changed over reference ratios, denoted by brackets,

    [A] = ([M]/[J])²,        [V] = [A] [W].

This tests volume before using the fixed-volume entropy implication. With positive uncertainty intervals use opposite endpoints on division. Bounds n ≤ N ≤ m give n³M ≤ W ≤ m³M. Ordinary residence alone leaves room for error. The tests hold U fixed and change N to 1 ± w²(1−w²)/2. The same T and Φ then yield different volumes even though centre and rim clock rates agree. Trapped paths, angular selection and uncorrected waits can also invalidate the comparison.

## A finite bearing test

For the [common static spherical interpretation](static_clocks.md), overlapping centres force constant lapse. Here W=M. Assume a flat reference, matched volumes and zero area offset for the following **predictions**, separately from testing those assumptions above. Then [M]=1/[A] and [J]=[A]⁻³ᐟ², with J₀=4/3. The [reciprocal proposal](overlapping_balls.md) is a competing prediction taken separately at full strength. Its extension through all mixtures already conflicts with a common uniform linear source.

| Full preparation | [A] nominal | [M] nominal | [J] nominal | [J] with contrast uncertainty |
|---|---:|---:|---:|---:|
| Reciprocal | .869247 | 1.150421 | 1.233916 | 1.228–1.240 |
| [Linear curvature](volume_control.md) | .838394 | 1.192757 | 1.302650 | 1.291–1.313 |

Use 47 internal angles at b³=i/48, plus Φ(0)=π and Φ(1)=0 as limits. Require nonincreasing Φ, verified for the control family below. Average the left and right sums and multiply by 3/4. Their difference before normalization is π/48. Even with .001 rad total error per setting including launch and placement, the normalized error is below .02531. **A threshold of 1.266 separates the predictions.** The exact check bounds the linear area between .834 and .843 by integrating 24 terms of the binomial expansion of (1−5a[A]x²)⁻¹ᐟ² against 3x² on [0,1] and bounding the tail by a geometric series. The result times [A]³ᐟ² must equal one. An unconstrained area offset can erase the separation.

## Shorter test with an extra assumption

On a spatial sphere of constant positive curvature let θ be proper radial length divided by curvature radius, below π/2. Then U=(1−w²sin²θ)⁻¹ᐟ². For c=√(1−b²) the ray equations give

    Φ = 2 atan(c/(b cos θ)),       T = 2R atan(c tan θ)/sin θ.

A single 0 < b < 1 determines cos θ from Φ and then R from T. It gives V=(4π/3)R³ × 3(θ−sin θ cos θ)/(2sin³θ). Neither time nor angle alone fixes both parameters. Use the flat limits for the reference. The numerical controls below use T in flat reference radii. The inverse calculation uses only the first pair of readings, with no volume constraint.

| Calibration | T, Φ at b=.8 | Predicted T, Φ at b=.6 |
|---|---|---|
| Reciprocal | 1.45924, 1.66739 | 1.80916, 2.19736 |
| Linear curvature | 1.53320, 1.77947 | 1.86217, 2.28616 |

**Why test another path?** Add (w/d)²(1−w²/d²)³ to U only below d=.8, leaving N=1. This preserves both first readings exactly and increases V by 1024/48125 of the Euclidean ball volume at the same R. For the held b=.6, substituting x=√(w²−b²) gives an extra sweep of 2b(1−b²/d²)³√(d²−b²) × 16/(35d²) = .037981 rad. Total prediction and observation error below .018 rad each separates the two cases. Passing this check alone cannot exclude changes deeper than the second turn.

These predictions require independently identified regional boundaries, clocks, rays and angular apparatus on the same releases. They establish no measured volume, gravitational strength, free acceleration or bending on v4.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.chord_survey"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_chord_survey"
~~~
