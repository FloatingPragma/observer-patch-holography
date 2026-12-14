# Can an ordinary pressure profile fit both readings?

**The proposed entropy and clock calibrations together require radial tension.** This conclusion needs neither a density profile nor a vacuum exterior. Even a source with density increasing very steeply towards the rim fails if its radial pressure is everywhere nonnegative. The last section gives a static example with tension, positive mass and a very small clock difference. It predicts [a delay and a bend on one ray](../row_27/rim_chord.md).

[Receipt](interior_stress.json) · [Replay](interior_stress.py) · [Tests](test_interior_stress.py) · [Finite shell algebra](../row_27/RimChord.lean)

## 2a · One source preparation and two comparisons

Use the same simulated Level 1 follow-up on 0–16–12 as the [1% launch](flat_strength.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Use fresh copies, no record of the draw and retain every readout. The source includes the apparatus wherever it contributes to the comparison.

* **Entropy.** Use the repeat at 16 and match between 0 and 12 on the [reference](finite_surplus.md#two-readings). The assumed absolute frequency error is .0001 each. Keep the 26-channel support, within-branch uniformity and exact dilution. With reference weights w, uniform weights h=(10,8,8)/26 and t=.01, the changed weights are v=(1−t)w+th. Subtraction gives

      ΔS = t Σ (w−h) log(w/h) − KL(v‖w),
      KL(v‖w) ≤ t² Σ (h−w)²/w.

  The upper bound follows from log a ≤ a−1. Enclose w by the corners of the two rate intervals and the square-root interval in the reference inversion. For each coordinate the first summand is smallest at the endpoint closest to h. Bound the absolute log below by 2(q+q³/3) with q=|w−h|/(w+h), by integration of 2/(1−q²). The convex cost in the second sum is largest at an endpoint. The rational lower bound for **ΔS exceeds .0008997 nats**. This uses the same uncertain reference twice. Treating its two appearances as independent would discard precision.
* **Timing.** [Two tags](../row_27/paired_lapse.md) arrive 2²⁹ continuing records apart on each preparation. Keep that test's equal-phase timing assumptions, unchanged ratio of proper tick units, one-bin arrival and at most eight counts of drift per preparation, including disturbance. If the reference is flat with equal lapse, 12 is the changed rim and 0 the centre, the changed rim-to-centre lapse ratio z satisfies z−1 < ε=3.353 × 10⁻⁸. These are statistical onsets. Proper arrival and the drift limit need independent validation.

## 2b · What the joint geometry must do

Require the [finite ceiling](finite_surplus.md#what-is-sufficient-to-force-curvature) on this same region, with at most .000009 nats total slack, volume, apparatus and reference error. The [information ceiling](prompt_balance.md) is established for a specified reader. Its identification with a proper area at fixed volume is open. Suppose the net lower bound is d=.00089 nats and P★ bounds η times the area of a flat ball of the changed volume. Then η(A★−A)≥d. With R the changed areal radius, x=r/R, U=dℓ/dr positive and ℓ proper radial length, the volume excess satisfies

    D = V/(4πR³/3)−1 = ∫₀¹ 3x²(U−1) dx ≥ (1−d/P★)^(−3/2)−1 ≥ 3d/(2P★).

Take a regular static spherical metric, normalized lapse N(0)=1, N≥1 and N(1)=z. Central minimality is an extra assumption. Use s,p,t for the time, radial and one tangential orthonormal Einstein components times R²/2. Their interpretation as density and pressures times 4πGR² requires the [directional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198), including errors and background. With prime in x, the [radial identity](../row_27/exterior.md#what-two-directions-give) gives

    x³(log N)′ = x²(U²−1)/2 + x⁴p U²,
    ∫₀¹ x³(log N)′ dx = log z − ∫₀¹ 3x² log N dx ≤ ε.

Since (U²−1)/2 ≥ U−1, the signed tension T = −∫₀¹ x⁴p U² dx exceeds d/(2P★)−ε. This already rules out nonnegative p if P★ ≤ 13271 nats. Even without assuming central minimality, nonnegative enclosed mass and p≥0 would imply N′≥0 by the same equation. For P★≤1 the margin exceeds .0004449. Any error converting curvature into stress must also fit inside the margin.

**An independent directional test.** Put m=x(1−1/U²)/2 and W=NU. Impose m≥0, W′≥0 and p(1)≥0, with no missing surface terms. The [contracted Bianchi identity](local_pull.md#a-length-bound-and-two-other-inputs) gives

    (Wp)′ = −mW′/x³ + 2W(t−p)/x.

Thus W(−p)₊ ≤ 2∫ₓ¹ W(t−p)₊ dr/r with r here a dimensionless integration variable. An isotropic source is excluded whenever the tension bound is positive. For 1/U≥.97, use U²/W≤1/.97 and W≤z/.97. Multiplying by x⁴U²/W and integrating in the opposite order gives

    ∫₀¹ x⁴(t−p)₊ dx ≥ (5/2) .97² T/z.

At P★≤1 this exceeds .001046. A survey with opposite boosts in each of the radial and tangential directions can test the sign and size independently. No such directional reading has been established for this launch. None of these conclusions requires equating a contact action to rest energy.

## A control with bounded pressure relative to density

Can tension satisfy the timing bound and still give an inverse-square exterior? Take the nominal [zero-offset calibration](flat_strength.md) with D≈.00225717, J=GE/R≈.00978475 and a static vacuum exterior. Set n=2²⁶+1, b=u−a and

    Q=m/x=a x⁴+b x^(n−1),   f=1−2Q=U⁻²,
    g=x(log N)′=u x^(n−1)/(1−2u),   log N=g/(n−1).

Use .005≤a≤.0055 and .0096≤u≤.0098. The interior is regular. At x=1 the slope 1/U and the proper derivative of the lapse match the vacuum solution, with continuous lapse and p=0. The density can jump there. The exterior gives Rj=u/x² at release. The interior has z−1≈1.48 × 10⁻¹⁰, or **.0795 counts or less** of accumulated drift over the long pair at the numerical solution.

There is an exact solution for these two nominal integrals. At fixed u, D is continuous and strictly increasing in a. Since Q≤U−1≤1.031Q, the rectangle's left and right a edges bracket D using ∫3x²Q dx=3a/7+3b/(n+2). Along the resulting continuous curve the [energy](echo_energy.md#eliminate-the-unknown-radius) is

    J = 1−√(1−2u) + ∫₀¹ (1−√f)²/(2√f) dx.

The integral lies between zero and .01²/(2·.99). The two u edges bracket the target. The [receipt](interior_stress.json) locates a solution. This argument fits the interior integrals for a consistency check. It does not derive the profile from v4.

To check stresses write L=xQ′. The static equations give

    x²s=Q+L,    x²p=fg−Q,
    2x²t=((n−1)f−L+fg)g−L.

Here fg≤Q/(1−2u)<2Q and L≤(n−1)u. The coefficient of g in the last equation is positive. Its product with g is at most n·.0101 x^(n−1), below 2Q+3L for x>0 since b≥.0041. Thus |p|,|t|≤s and x²(s+p+2t)=(nf−L+fg)g≥0. The density increases sharply towards the rim, outside the [decreasing-density exclusion](rim_tide.md). This control tests the volume, energy and paired interval constraints. It supplies neither a detector of stress nor a realization of the geometry on the registered rule.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.interior_stress"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_interior_stress"
~~~
