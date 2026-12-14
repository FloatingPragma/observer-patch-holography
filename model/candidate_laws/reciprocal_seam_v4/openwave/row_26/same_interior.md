# Can the same interior give no pull at twice the radius?

**Yes. Keep the entire source through its rim, including all interior clocks, pressures and density.** Add an exterior with positive density and radial tension. From 7R/4 to 2R a body released from rest then has zero initial acceleration. A radial survey and an echo distinguish this extension from vacuum without knowing the exact interior mass. These are geometric controls for [the positive implication](one_echo.md).

[Comparison](same_interior.json) · [Replay](same_interior.py) · [Checks](test_same_interior.py)

## 2a · Which measurements are fixed?

The [one-percent colour preparation](flat_strength.md) on 0–16–12 gives repeat .69382145 and pooled contrast .20926783. The two [long tags](../row_27/long_tags.md) arrive 1,048,576 counts apart. These are simulated Level 1 follow-ups on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Keep the apparatus, preparation and all outcomes fixed. No additional matter is put in the repair experiment.

## 2b · Two alternatives for objective reality

Try a common static spherical geometry for proper rulers, clocks, null signals and geodesic probes, with c=1. Use the [interior assumptions](one_echo.md#set-the-strength-independently) including the proposed energy and zero-offset area calibration. At the changed areal radius R the interior gives .0065 < u = GM(R)/R < .017. Vacuum outside is unnecessary for this step. In particular the proper-energy upper bound J < .017067 gives u ≤ J−J²/2 < .017.

For the numerical comparison use the [thin interior](rim_tide.md#a-control-that-evades-the-finite-test) with u=.00973462048, including its lapse. This example permits extreme interior stresses. Keep all records and trajectories confined to the interior unchanged. In the annulus 1≤x=r/R≤2 write m=GM(r)/R, y=dr/dℓ=√(1−2m/x), Y=√(1−2u) and normalize lapse N to one at the rim. A released probe reads j=−d²r/dτ² at rest on **its own** proper clock τ. The [radial equations](../row_27/exterior.md#what-two-directions-give) give Rj=y² d log N/dx.

* **Vacuum.** Use m=u, N=y/Y. Then Rj=u/x².
* **Matched interior.** Use m=ux and y=Y. Set a=log(7/4), t=min(log x,a), β=u/Y², g=1−t/a. Take log N=β(t−t²/(2a)). Then Rj=u g/x, including zero throughout the last quarter.

At x=1 both extensions have m=u, N=1 and d log N/dx=β, exactly the interior values. The circumference radius and lapse are continuous with their first proper-distance derivatives, also at 7/4. There is no thin shell. Finite density or stress jumps are allowed. Only the region through 2R is specified.

The matched annulus has 4πG r²ρ=u. The radial equation gives pᵣ/ρ=g−1. Radial stress conservation, dpᵣ/d log r=−(ρ+pᵣ)d log N/d log r+2(pₜ−pᵣ), gives pₜ/ρ=(dg/d log x+βg²)/2. Since a>1/2 and β<.018, both pressure magnitudes are at most ρ on each smooth piece. Thus even the dominant energy condition **in the annulus** allows the cancellation. Both m and log(NY/y) are nondecreasing.

**A weaker match.** Keep the same interior y, density, proper volume and energy but set N=1 everywhere, continuing m=ux outside. This changes the interior pressures and exact clock ratios. The [sampled timing control](rim_tide.md#a-control-that-evades-the-finite-test) still gives the stated long-tag bins and reply counts 5,5,7. Here the pull vanishes even at the rim. Only the first two cases match the complete interior.

## Two outside measurements

Survey proper radial length L in units R from R to 2R. Time a direct reciprocal echo to bR on the rim clock, remove turnaround and other delays and divide by 2R. Call the result T(b), with T=T(2). Thus L=∫₁² dx/y and T(b)=∫₁ᵇ dx/(Ny). The [one-echo test](one_echo.md) uses T(7/4)/Y. Its lower bound alone admits both pressure controls. The length comparison rejects them at the same u.

| Nominal geometry | L | T(7/4) | T | N(2)/N(1) | Rj at 2R |
|---|---:|---:|---:|---:|---:|
| Vacuum | 1.006819 | .753615 | 1.003771 | 1.004952 | .002434 |
| Matched interior | 1.009879 | .755913 | 1.007682 | 1.002782 | 0 |
| Constant lapse | 1.009879 | .757409 | 1.009879 | 1 | 0 |

For common u subtract vacuum from either control. Since d(1/y)/dm ≥ 1/x, ΔL ≥ u(1−log 2) > .00198. The vacuum echo integrand is Y/(1−2u/x). On the controls it is at least (1−βa/2)/Y. Therefore

    2 ΔT(b) ≥ (u/Y) [4(b−1−log b) − (b−1)a/Y²].

This exceeds .00209 at b=7/4 and .00416 at b=2.

Even if u varies within the interval between hypotheses, take **H=T−(2L+1)/3**. In vacuum L−1 ≤ 2u log 2/[Y(1+Y)] and L−T ≥ u(1−log 2) by rationalizing the square roots. In either pressure control L−1≥u and L−T ≤ βa/(2Y). Hence

    Hvac ≤ u [2 log 2/(3Y(1+Y)) − (1−log 2)] < −.000439,
    Hcontrol ≥ (L−1)[1/3 − (1+Y)a/(4Y²)] > .000271.

The replay uses rational bounds Y>.98, log 2<.694 and a<.56. Errors ≤.0001 each on L and T including radius and latency calibration preserve the sign. A sign distinguishes these examples only. The broader [release, clock and bending theorem](one_echo.md) requires its own tolerances. No outside stations, surveys, mass or light response have been measured on the Level 1 trial. The interior readings alone do not establish OW-26 or OW-27.

## A second test using only two stationary clocks after placement

Once two stations have independently established their locations at 7R/4 and 2R, let the inner station send two identified signals 16,384 proper ticks apart. The outer station compares the arrival interval on its own calibrated clock. Require the same path, stable latency and negligible back-reaction. The proper interval ratio is one for both tension controls. In vacuum

    Q²=(1−u)/(1−8u/7),     Q−1 > .000467 for u ≥ .0065.

Even the lowest allowed shift exceeds 7.65 ticks. With less than one tick from reception binning and at most two more ticks of combined calibration and delay error, a difference above four ticks separates vacuum from these two controls. The existing [long tags](../row_27/long_tags.md) run between 0 and 12. They establish no such outer stations. This is a prediction for placing the instrument, with no conclusion about other exteriors or a held-out bend.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.same_interior"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_same_interior" "$p.test_rim_tide"
~~~
