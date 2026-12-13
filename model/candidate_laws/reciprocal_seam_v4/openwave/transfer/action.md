# Can three receivers compare an action directly?

**Yes for these translating neutral modes.** Ask for the same three upper reports at launch and two addresses farther along after four sweeps. The interference between the triple and an independently prepared single and pair advances by .033384 radians. Holding the receiver addresses fixed instead gives −.131177. A comparison at a second speed checks the velocity dependence without fitting a rate.

[Terminal probabilities](action.json) · [Replay](action.py) · [Native priority and interval checks](action_test.py) · [Sign threshold on the same guide](../slice202/threshold.md) · [Unwrapping ambiguity](alias.md)

## The effective Lagrangian

Use phase per sweep relative to the uniform reference in each n-upper inventory. One path spacing is the step between neighbouring holders in the calibrated order. For the [lower collective line](../calibration/INERTIA.md) take

    Eₙ(p) = 2 atan(1/n) − 2 asin(cos p / √(n²+1)),      |p| ≤ π/2.
    Eₙ′(p) = 2 sin p / √(n²+sin²p).

Fix the signed branch and the direction of the path. The derivative is strictly increasing in the interior. For |v| < 2/√(n²+1) the unique maximum of vp−Eₙ(p) occurs at

    pₙ(v) = asin(nv / √(4−v²)).
    Lₙ(v) = v pₙ(v) − Eₙ(pₙ(v)).
    Lₙ′(v) = pₙ(v),    Lₙ″(v) = 4n / [(4−v²) √(4−(n²+1)v²)].

Here v is the chosen receiver displacement in path spacings divided by matched sweeps. A mode at the stationary momentum gives phase mLₙ(v) on a displacement mv after m sweeps when mv is an even integer. The two-site translation and sweep phases are exp(2ip) and exp(−iE). Their product gives this statement directly. It concerns a sequence of designated receivers. A single observer moving at v is an additional physical premise.

This Lagrangian describes relative propagation phase. For successive time intervals of mᵢ sweeps and displacements bᵢ the effective action is Σ mᵢ Lₙ(bᵢ/mᵢ). Its smooth interpolation at an interior junction has variation pₙ(vᵢ)−pₙ(vᵢ₊₁) with respect to the junction coordinate. Strict convexity selects equal velocities as the minimum for given total time and displacement. The finite experiment checks constant-velocity intervals. It does not prescribe a motion or composition rule for an accelerated observer.

## The gap for every common speed

For a split of n into at least two positive sizes j, define ΔL = Lₙ − Σ Lⱼ. At zero all the lower lines give zero in this convention. For 0 < v < 2/√(n²+1), put x = v/√(4−v²). Then

    ΔL′(v) = asin(nx) − Σ asin(jx) > 0.

Indeed asin is strictly convex on the positive unit interval and vanishes at zero. Thus asin(jx) < (j/n) asin(nx) for every proper part. Integration and evenness give ΔL > 0 at every nonzero common speed in this range. Equivalently the minimum of E−vp for the whole group is lower than the sum of the fragment minima. This comparison lets the fragments choose their own momenta. It imposes no equality of total momentum.

The low-speed series exposes a control. Lₙ(v) = nv²/4 + (n³+3n)v⁴/192 + O(v⁶). Keeping additive quadratic inertia alone predicts no difference. The leading differences for the triple versus a single and pair, or three singles, are respectively 3v⁴/32 and v⁴/8. Integer sweep phases by themselves can fold other modes into the same comparison. The result uses the stated unwrapping. [Separate sign measurements](../slice202/threshold.md) address independent fragments without requiring this phase choice.

## A direct same-inventory test

Use the [2,049 holders](../slice202/guide.json) of Level 202 release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. All other stocks are held outside the guide, with the exterior fixed. Use zero field and three neutral uppers among vacancies. The preparation, alignment and phase settings are supplied. Each holder counts its own continuing records including waits. Seven such counts form a sweep. Use the [inverse alignment at preparation and forward alignment at readout](../slice202/threshold.md#start-with-a-measured-route) on fresh copies. Neither cost is included in the flight time.

Use the 63 aligned holders from index 640 through 702. The home triplet at relative indices (8,29,50) is (1374903965,1374903280,1374902858). Two places farther the replies come from (1374903963,1374903259,1374902857). For a delay m = 4 or 5 set v = 2/m. Use the [ordered amplitudes](../../research/strings/README.md) with t = (1+m+√(m²−1−n²))/2 for each group size n. All arguments use the same local indices.

* T is the normalized triple on the entire window.
* S is a normalized product. For 1+2 put the first upper in positions 0–20 and the pair in 21–62. For three singles use successive bins 0–20, 21–41 and 42–62.

Measure the probability of all three specified upper replies on the normalized launch S+zT. Every launch counts. At each address triplet and stop let R(z) be that probability times the known squared norm of S+zT before normalization. Three real settings recover the cross term

    A = [R(1)−R(−1) + i(R(1)+R(−1)−2R(i))]/4.

This is the triple amplitude times the conjugate split amplitude at the requested output. Three settings are minimal for both quadratures with one unknown diagonal contribution per output. The extra setting −i must give R(1)+R(−1)−R(i). No uniform phase reference across different stock inventories is required.

A backward cone of 2m alternating layers can reach at most ten sites from each final position. The three final positions are 10,31,52. Their cones remain in their respective bins and cannot meet before a visit in the reversed calculation. The split response therefore factors at that output. The full triple response also has every predecessor in its launch window. The exact mode identities apply at these tested stops even though the launches are truncated. They need not apply throughout subsequent flight. An [independent calculation](action_test.py) propagates the joint detector backwards through the actual terminal analyser, all seven native layers per sweep and the inverse preparation analyser. It checks every final probability within 10⁻¹⁵.

## Prediction at the second speed

Take the argument of the ratio of final A to launch A. Use the shifted receivers both times for the fixed control, and home then shifted for the translating comparison. The former gives −m ΔE, the latter m ΔL. Their difference equals twice the measured momentum difference. Each listed phase lies inside the principal arc for its specified preparations.

| Speed | Split | Fixed phase | Translating phase | ΔL per sweep |
|---:|---|---:|---:|---:|
| .5 | 1+2 | −.131177 | .033384 | .008346019 |
| .5 | 1+1+1 | −.162547 | .042662 | .010665624 |
| .4 | 1+2 | −.051177 | .014733 | .002946589 |
| .4 | 1+1+1 | −.065522 | .019180 | .003836096 |

From the .5 result subtract the integral of p₃−Σ pⱼ from .4 to .5. The model gives .005399430 and .006829528 for those integrals. Without any .4 output in this prediction the two results agree with the .4 comparison within 10⁻¹². The check uses intervals for the independent inversion of the translation and sweep multipliers. This tests the effective action on prepared inputs whose velocities and shapes were specified using the same law.

The smallest |A| is above 3.6 × 10⁻⁶. With exact launch settings and per-probability error ε the real and imaginary errors of A are at most ε and 3ε respectively. The two opposite real launch weights sum to four and the imaginary weight is at most four. Thus the error in a phase difference is at most 2 asin(√10 ε / (3.6 × 10⁻⁶)) when defined. At ε = 10⁻⁹ this is below .00176 radians. This is a resolution requirement on calculated probabilities.

## Which mass could this determine?

The phase curvature at zero speed is n/2 in sweep units, or 7n/2 in continuing counts with the same path ruler. The [low family spreads internally near rest](../calibration/INERTIA.md) for n greater than one. The [difference-field action](../consensus/WAVE.md) concerns a rotated local field and has a separate mass coefficient. Adding nδ to every frequency subtracts nδ from the present Lagrangian and leaves all four split comparisons invariant. An independently priced reference permitting a comparison of different total stock numbers, a conversion from phase to work, and calibrated physical length and duration would be needed to infer an absolute rest mass by this route. These neutral experiments do not establish a charged mass hierarchy.

## Replay

From the research repository use

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
.venv/bin/python -B -W error -m "$m.action"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.action_test"
~~~
