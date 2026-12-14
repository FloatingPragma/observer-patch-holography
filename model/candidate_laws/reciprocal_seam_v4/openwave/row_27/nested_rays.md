# From nested rim records to a free release, a clock ratio and a bend

**One set of interval and direction records would separate a spatial profile from the clock gradient that predicts free fall.** The two estimates can have correlated errors. Measuring both can replace an assumption about radial pressure when predicting a light path. Three sampled radii alone still permit a different clock profile.

[Calculation](nested_rays.py) · [Predictions](nested_rays.json) · [Hidden profile](test_nested_profiles.py) · [Independent null flights](test_nested_rays.py) · [Rim comparison](../row_26/rim_action.md) · [Two-count source test](../row_26/short_echo.md)

## 2a · What to compare

Use the inner and dephased arms of the [six-holder comparison](../row_26/six_radii.md) on 288–291–290–481–483–480, Level 4 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This calculated experiment supplies three entropy slopes and the wave calibration. The records below require a separate survey. No physical radius or transverse direction is supplied by those labels.

Repeat the [dispersive comparison](../row_26/speed_area.md) on nested balls with the **same centre, preparation and static geometry**. Normalize each survey to its own rim clock. Record the fractional variation B of V/R³ and the volume-mean log lapse variation n relative to that rim. Recover B from the shape comparison or subtract three times the independently resolved fractional radius slope from the fractional volume slope. Reconcile the units and radii on the overlap. Hold out the release, two light pulses and echo between 291 and 288, if the radial survey locates them at 1.5 and 2.5 respectively. Use separate matched copies. The light comparison must use a calibrated null signal, distinct from the dispersive probes.

## 2b · Two shell readings

Set x=r/L in area radius units on the flat reference, where L is one independent radial unit. Use first variations at fixed area radii. Let G(x) be the fractional variation of radial proper length per unit radius and φ(x) the log lapse variation. Its additive constant is arbitrary. In this section divide all first variations by a common positive scale if desired. The survey gives two cumulative quantities

    A(x) = x³ B(x)/3 = ∫₀ˣ y² G(y) dy,
    C(x) = −x³ n(x) = 3∫₀ˣ y²[φ(x)−φ(y)] dy = ∫₀ˣ y³ φ′(y) dy.

Here A denotes a cumulative reading. Write m=xG and c=x²φ′. For a freely falling body initially at rest the inward acceleration slope in units of 1/L is c/x² on a common static geodesic interpretation with light speed one. This follows from the radial lapse gradient. It requires the same inertial law for the probe. Neither a material pressure assignment nor a normalization of mass has entered.

On a shell [a,d] the two x-weighted means of m and c are 2ΔA/(d²−a²) and 2ΔC/(d²−a²). For the [conditional inner-source prediction](../row_26/six_radii.md#2b--what-gravity-would-predict) use its κ as the common scale. Fixed-volume stationarity would give A(1),A(2),A(3) equal to 1.5, 7.5 and 17.5. The two successive m means are then 4. Test whether the two **independently measured** c means also equal 4. Measure C(2)−C(1) and C(3)−C(2). This requires no predicted C(1).

If a continuous function is monotone on [1,3] and both means equal 4, its value at the common edge lies between equal means. Positivity of the weights forces the function to be constant throughout. Apply this separately to m and c only where the corresponding monotonicity is justified. For c this would give the inward 1/x² law and acceleration ratio 25/9 between the two stations. For finite errors use [the interior bounds](../row_26/six_radii.md#resolution-on-the-interior-of-the-two-shells) separately on each pair of means for nondecreasing profiles. For a nonincreasing profile apply those bounds to its negative and reverse signs. If the static linear Einstein relation is independently established, c−m also measures its radial pressure term x³p. Inferring p this way and using it to prove that same relation would be circular.

## The held light records without a pressure or monotonicity assumption

Once continuous nested readings are available, the following weighted experiments avoid differentiating them. They also work if m and c differ. Launch outward at sine 1/2 from l=1.5 towards a rim at d=2.5, giving b=.75. Use one transparent, unturned branch and the [common optical metric](exterior.md). Record

* Z, the log variation of received over emitted spacing of identified pulses,
* D, the variation of swept angle plus arrival bearing minus launch bearing in radians,
* T, the variation of half the retraced round trip on the emitter clock in L units after independently removing service delays.

For K smooth and decreasing set I(K,F)=[KF]ₗᵈ + ∫ₗᵈ(−K′)F dx. Choose an intermediate radius with density −K′/(K(l)−K(d)) and retain every outcome. Thus only two endpoint readings and a mean are needed for each integral. With w=√(x²−b²),

    Z = I(1/x³,C),
    D = I(b/(x³w),A+C),
    T = I(1/(xw),A+C) − d² Z / w(d).

Indeed Z=φ(d)−φ(l). Write H=φ−φ(l). The angular integrand varies by bG/(xw) − bH(1/w)′. Its boundary term cancels the arrival-angle change bH(d)/w(d). The time integrand varies by xG/w − H(x²/w)′, leaving the displayed endpoint term. Substitute A′=x²G, C′=x³φ′ and integrate by parts. If F has uniform absolute error ε, including the uncertainty of the interior mean, the error in I is at most 2K(l)ε. The corresponding gains are .593 or less on C for Z and .343 or less on each of A,C for D. Angular calibration, placement, interpolation, b and clock drift require their own budgets.

| Synthetic arm | Z | D | T |
|---|---:|---:|---:|
| m=c=4 | 1.066667 | .937747 | 1.659473 |
| m=4, c=0 | 0 | .468874 | 2.227449 |
| m=0, c=4 | 1.066667 | .468874 | −.567977 |
| Same three cumulative readings as the first arm, changed clocks between rims | 1.017254 | .913507 | 1.694847 |

In the last arm add 16[(x−1)(2−x)]³ to C only on (1,2). This keeps c positive, since the added derivative has magnitude at most 3 and x≥1. The extra reading at 1.5 separates the two clock profiles. On [1,1.5] and [1.5,2] the new c means are 4.4 and 26/7. The [profile check](test_nested_profiles.py) constructs a regular core and verifies these predictions. The [independent flight calculation](test_nested_rays.py) integrates null trajectories on four smooth or continuously differentiable controls, including spatial and lapse changes that vary with radius. All three slopes agree to 10⁻¹⁰. No absolute gravitational strength, physical curvature or row completion is inferred from these controls.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.nested_rays"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_nested_profiles" "$m.test_nested_rays"
~~~
