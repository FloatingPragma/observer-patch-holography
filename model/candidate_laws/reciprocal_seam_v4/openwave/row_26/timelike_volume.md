# Can a slower crossing distinguish volumes that light cannot?

**One rim clock and exit bearings bound the proper volume if light and a freely moving slower probe share a static spherical geometry.** In two controls with identical light paths and clock readings, four launch directions per speed suffice. For the first variation at flat reference, just two averages of the angles give the change of shape.

This is a conditional geometric implication. The [actual v4 guide](timelike_probe.md) fails an exact velocity test for the ideal slower probe. A [separate bound](timelike_band.md) uses its measured dispersion under explicit calibration assumptions. No slow crossing of a shared v4 ball has been observed. A [separate first-order comparison](bearing_drift.md) allows the frequency offset, clock rate, gap parameter and transfer probability to change.

[Calculation](timelike_volume.py) · [Synthetic controls](timelike_volume.json) · [Scalar bound in Lean](TimelikeVolume.lean) · [Direct trajectories](test_timelike_rays.py) · [Checks](test_timelike_volume.py) · [Four directions](timelike_sampling.md)

## 2a · One observer's record

Use the [inner, middle and even inner preparations](six_radii.md) on 288–291–290–481–483–480. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These follow-ups supply local entropy contrasts. Establish the region independently. On the proposed outer ball use 288 as launcher only if its placement at the rim is established. Additional detectors have to identify actual exits and their directions. The guide gives neither a spherical array nor a trajectory.

At inward launch sine b send light or release a body of fixed rest mass at speed u=1/√2 relative to local light. The same detector must distinguish each incoming signal from its returned partner. At first exit reverse the local velocity. On 288's own clock take half the elapsed time T with independently measured service delays removed. Have rim observers agree on the angle Φ swept about the centre up to first exit, including any winding. Retain misses. Resolve search coverage, trapped paths and nonreciprocity before applying the formula. There is no clock synchronization between interior stations.

Average T with density 2b and Φ with density 3b² on [0,1]. Call the light means M,J and the slower means Mt,Jt. First use units with null speed one. Then form

    R = M/J,     a = u Mt/M,     d = Jt/J,     D = d−3a+2.
    B = 3V/(4πR³),             area = 4πR².

A negative D outside errors rejects the comparison. For c₋=√2−2 and c₊=√2−1 the two expressions

    (3J/4) [4−3a+c D]

bound B from below and above, respectively. The shape uses clock ratios. A calibrated length standard is still needed for the absolute area. To compare two actual volumes with these bounds use V=4πR³B/3 and propagate uncertainty in R as well.

## 2b · From paths to the bound

Use a regular static spherical ball with metric −N²dt²+dℓ²+r²dΩ². Normalize N=1 at the rim. Let x=r/N, dy=dℓ/N, and assume positive lapse. The time t here is the time translation reconstructed from the rim comparisons. For geodesic motion of fixed rest mass with no other force, the conserved energy per mass is N/√(1−v²)=1/√(1−u²). Thus the local speed divided by its rim value is

    f = v/u = √(2−N²).

Take f>0 throughout. For light use u=f=1. Conservation of angular momentum gives sine b/w relative to the radial direction at each crossing, w=x f/R. Both w profiles must increase from zero to one with regular simple turns. On the two radial legs

    T = 2∫ w dy / (u f √(w²−b²)),      Φ = 2∫ b dy / (x √(w²−b²)),

integrated from w=b to 1. As in the [chord calculation](chord_survey.md), interchanging positive integrals gives M=4∫x²dy/R² and J=M/R. Weight each shell by x²dy divided by its total. The slow averages give

    a = mean f,      d = mean f³,      B = (3J/4) mean N³.

In particular a³≤d≤2a. The [Lean proof](TimelikeVolume.lean) verifies the following pointwise algebra given f,N≥0 and f²+N²=2. The path and averaging identities above are mathematical derivations and remain outside the Lean file.

    Δ=f³−3f+2=(f−1)²(f+2)≥0,
    4−3f+c₋Δ ≤ N³ ≤ 4−3f+c₊Δ.

One way to see the squeeze is to subtract 4−3f from N³ and use
(N−1)²(N+1/2)−3(f−1)²/2. Substitute (N−1)(N+1)=−(f−1)(f+1). The ratio of the remainder to Δ increases from c₋ to c₊ on 0≤f≤√2, with the value at 1 understood by continuity. Averaging proves the bounds. Their width is 3JD/4. With a strictly positive shell weight, D=0 forces f=1 almost everywhere. No equation for the stress or the gravitational coupling was used.

### Two angular means suffice at first order

For smooth changes around N=1 and flat space, D is second order. Since Δ is quadratic at one, both bounds also agree to first order with **3(2J−Jt)/4**. Thus

    δ log B = (3/4) (2 δJ − δJt).

No measurement of crossing duration enters this shape derivative once the launch speeds have been set. At matched volume δ log area=−(2/3)δ log B. Without matching volume the same expression gives the area derivative relative to the flat ball of equal volume. For a flat reference with the required smooth dependence of area on volume, this subtracts the first-order drift in volume.

The [measured source](six_radii.md#2b--what-gravity-would-predict) would require 2 δJ−δJt = 4κ Dⱼ/j³. Dⱼ is the regional entropy coefficient, distinct from the moment discrepancy D above. At the first radius this predicts 6κ, 3κ and −6κ for the inner, middle and even inner changes. Ratios give a test without a fitted strength. Conditioning on a geodesic tracer here does not derive gravity. [Matched regions, independent material stress, fixed-volume stationarity and a common ordinary calibration](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L252-L293) are still required to infer the inverse-square release and the light response.

### Finite changes using only angles

An optional third speed √(2/3) gives angular mean Js. Write h=1−N² and F(h)=(1+h)^(3/2). The three means share the same weights. Their integrands relative to J are 1,F(h),F(h/2). Assume the third family has the same coverage and monotone turning condition. Let

    L = (J+Jt)/2 − Js,       P = 2J−Jt.
    k₋ = 4√2,       k₊ = (2√2−2)/(1/2+√2−(3/2)^(3/2)).

Then L≥0 and **3(P+k₋L)/4 ≤ B ≤ 3(P+k₊L)/4**. To verify, let U=F(h)+F(−h)−2 and W=(1+F(h))/2−F(h/2). Both functions and their derivatives vanish at zero. On (−1,1), W″>0 and

    U″/W″ = (1+√((1+h)/(1−h))) / (1/2−√((1+h)/(1+h/2))/4)

is increasing. Integrating from zero makes U′/W′ an increasing weighted average of this ratio on either side of zero. Repeat for U/W with weights |W′|. Its two endpoint limits are k₋, k₊. Average the pointwise bounds. This argument uses a fixed massive tracer and has no automatic extension to dispersive waves.

## What can fool the test?

Use the [indistinguishable echo controls](../row_27/phase_range.md) in the last, conformally related case. Set R=1, x∈[0,1], dy=dx, N=1+λx²(1−x²), r=xN and dℓ=Ndx. Both the null paths and the phase-based clock reports there coincide. Here xN′≤.1 and N≤1.1 imply d log(x f)/d log x≥1−.11/.79>0 on all three speeds. Light gives M=J=4/3 for both.

| λ | Mt | Jt | B from two speeds | B from angles alone | Actual control B |
|---|---:|---:|---:|---:|---:|
| 0 | 1.885618 | 1.333333 | 1 | 1 | 1 |
| .4 | 1.744828 | 1.060415 | 1.21268–1.23200 | 1.21810–1.23019 | 1.222815 |

With 1% relative uncertainty on each of the four continuous means, the first upper bound stays below 1.095 and the second lower bound above 1.168. The formulas are affine in each of 1/M,J,Mt,Jt separately, so all corners of that box suffice. This assumes the launch speed, ray laws and placements hold. The [finite experiment](timelike_sampling.md) bounds the errors of sampling actual angles on these two control profiles. It gives no such guarantee on an arbitrary unknown interior.

**Critical failure control.** If the test body has a position-dependent effective mass proportional to 1/N, the product N times mass is constant. In the optical coordinates of these examples its Hamiltonian is √(p²+N²m²). Every slower ray then has the same time and angle on both controls too. Matching optical paths, an exact flat dispersion or a local clock by itself cannot rule this out. Test the transfer of the probe standard between regions independently.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.timelike_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timelike_volume" "$m.test_timelike_rays" "$m.test_timelike_sampling"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TimelikeVolume.lean)
~~~
