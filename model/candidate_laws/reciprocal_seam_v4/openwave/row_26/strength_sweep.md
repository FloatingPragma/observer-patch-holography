# Can two source strengths decide the area zero?

**Two pulses at full strength would separate the calibrations.** Send them 18 proper ticks apart. The outer observer should record at least 20 ticks between detections at zero area offset, at most 19 if one tick is a Planck time. This conditional prediction uses a pair of exterior stations beyond the existing measurements.

Increasing the prepared share from 1% to 100% multiplies the assigned proper energy by 100. At zero offset the exterior mass must grow by less than 72 times. If one tick is a Planck time it must grow by more than 85.8 times. Both results use the same proposed reciprocal area instrument. They allow the density profile to change freely.

[Inputs and controls](strength_sweep.json) · [Calculation](strength_sweep.py) · [Tests](test_strength_sweep.py) · [Area ambiguity](product_zero.md)

## 2a · What the three observers compare

Use the [Level 1 preparation](flat_strength.md) on 0–16–12, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. On fresh copies mix a fraction t uniform over 26 supported channels into the stationary reference. Hide the draw. Keep every outcome. The tests replay the repeat at 16, the first tag contrast at 12 and two tags 128 continuing records apart with the first measurement retained. The table uses the [two-direction calibration](prompt_balance.md) fixed once at the reference.

| Uniform share | Repeat r | Pooled contrast C |
|---|---:|---:|
| 0 | .694031 | .208954 |
| .01 | .693821 | .209268 |
| 1 | .673077 | .240385 |

These are simulated follow-ups. Using the undiluted endpoints and exact mixing, set e=2π(r₀−r₁), a=C₁/C₀−1, P=2K/C₀. With .0001 error per endpoint frequency including blanks and fixed K,

    .1304 < e < .133,     .147 < a < .154,     .612 < P < .614.

The excess duration action is te radians per continuing record. As a control the [same adjacent readings](finite_surplus.md) also permit a whole-register entropy loss instead of the uniform preparation's gain. The comparison fixes the actual preparations. Neither area nor mass was measured on this path.

## 2b · A test in the shared geometry, or objective reality

Try **one** η, offset b≥0 and flat reference radius R★ on the whole series. In c=ℏ=1 units take G=1/(4η). Require the [interior hypotheses](one_echo.md#set-the-strength-independently) on each source with all support costs included. Each mixture must represent a single static spherical source. Require regular centre, increasing areal radius, nonnegative density, central lapse minimum, radial null convergence, no missed boundary layer or background, and the calibrated rest equation. Use the same proper tick τ at the rim, L=R★/τ in (1,2.5] and centre-to-rim lapse ratio z≤129/128. These last bounds require the [flat delay](echo_energy.md) and [tag timing](../row_27/tag_intervals.md) interpretations. The tag is a material comparison.

Test the identifications Eτ=te for proper energy and ηA=P/(1+at)+b at the same proper volume. Then

    k=R/R★,     k²=1−β at/(1+at),      β=P/(P+b),
    G/τ²=πL²/(P+b),       J=GE/R=πLte/[k(P+b)].

By the [radial integral](echo_energy.md#eliminate-the-unknown-radius), with y=dr/dℓ and U=1/y,

    J=1−y(R)+½∫₀¹ (U−1)²/U dx,     x=r/R.

Active mass M is the integral of y against proper energy. As N/y is nondecreasing and the lapse N has its minimum at the centre, (1−J)/z ≤ M/E ≤ 1. At 1% the [source intervals](flat_strength.json) give J<.0171 for **every** b≥0 since increasing b increases k and P+b. Hence M/E>.975 there.

* **Zero offset.** At full strength .930<k<.934, J>.714. Since GM/R=(1−y(R)²)/2<½, M/E<1/(2J). Therefore M(1)/M(.01)<72.
* **One Planck time per tick.** Fix b=πL²−P once, so G/τ²=1. At full strength k>.986, J=e/(Lk)<.135. Thus M(1)/M(.01)>100·.865·128/129>85.8.

### Two signals at full strength

Require a [matched transparent static vacuum exterior](../row_27/exterior.md). Use stationary observers at surveyed areal radii 2R★ and 4R★. Send two identified radial pulses outwards. Write μ=GM/R★. Their received over emitted proper interval ratio is Q=√[(1−μ/2)/(1−μ)] for unchanged delays.

The interior also gives y≥y(R)/z throughout, hence M/E≥y(R)/z. At zero offset this forces

    .714 y(R) · 128/129 < J y(R)/z ≤ (1−y(R)²)/2.

At y(R)=.52 the left side already exceeds the right. Thus y(R)<.52, μ=k(1−y(R)²)/2>.339264 and Q>1.121. With a Planck tick μ=(e/L)(M/E)<.133 and Q<1.038.

Use equal calibrated proper tick units. Send exactly D ticks apart and register each pulse in the bin (n−1,n] containing its arrival. If the total delay changes by δ receiver ticks, the integer spacing is the floor or ceiling of DQ+δ. No common clock origin is needed.

| D | Maximum absolute delay change in receiver ticks | Zero offset | Planck tick |
|---:|---:|---:|---:|
| 18 | .178 | ≥20 | ≤19 |
| 64 | 1.7 | ≥70 | ≤69 |

For example, 18·1.121−.178=20 while 18·1.038+.178<19. The delay bound must include all changes in propagation and detection beyond the static prediction. In the two synthetic examples below, with first arrival halfway through a bin, delay changes of −1.6 and +1.6 respectively give the same spacing of 20 at D=18.

**How accurately must the stations be placed?** Let their actual radii in R★ units be a and b within 1% of 2 and 4. Use Q²=(1−2μ/b)/(1−2μ/a). The smallest zero-offset Q uses a=2.02, b=3.96 at the lower mass bound. The largest Planck-tick Q uses a=1.98, b=4.04 at the upper bound. Even with a relative proper tick gain in [.999,1.001], the predicted 18-count separations before drift exceed 20.086 or fall below 18.718 respectively. An allowance of .08 count for delay change keeps the two integer windows distinct. A flat reference interval of 2048 counts received 2048 counts apart would bound the gain error below 1.08/2048 if the same delay bound holds and gains stay fixed.

**A control against misidentifying the stations.** The [simulated two-tag protocol](../row_27/paired_lapse.md) with sends 2048 counts apart on the reference and 18 apart on the full preparation returns spacings 2048 and 18. The second match rates at 12 are .495625 and .495932 respectively. The [test](test_strength_sweep.py) runs both. Calling the latter spacing evidence for a Planck tick would assign 0 and 12 to two exterior stations after using them for the centre and rim. The required station comparison remains open.

### Measuring the mass ratio instead

At a common surveyed radius outside both preparations the ratio of initial inward areal-radius accelerations, each on a geodesic probe's proper clock after release from rest, is the mass ratio. The unknown common strength cancels. Even ±2% relative error per acceleration keeps the intervals disjoint.

Alternatively, at 2R★ and 4R★ compare proper time intervals between two tagged radial signals. Require unchanged delays. Convert received over emitted interval Q to

    μ=GM/R★=(Q²−1)/(Q²−½).

Take the ratio of μ across the sources. At 1% both μ>.0005 since G/τ²≥1, L≤2.5 and M/E>.975. This also holds at full strength by the zero-offset bound above or M/E>.858 for a Planck tick. The derivative of the inversion has magnitude ≤4 for Q≥1. Absolute error ≤.000002 on each Q, including all calibration, gives relative error ≤.016 on each μ. The apparent ratios remain below 75 or above 83 respectively. The input range keeps even the lower measured Q above one.

These exterior stations are additional roles. No such reading has been obtained on this source. Using a measured pull to choose G would forfeit an independent strength prediction. A ratio outside one window rejects the joint hypotheses for that calibration. Other area rules or offsets remain open.

## Even a free offset cannot keep one spatial profile

Write D=k⁻³−1>0. The inferred J/D must grow by **more than 3.3%**. Indeed, with w=at and F(k)=(1+k)/(1+k+k²),

    J/D = [πLe/(Pa)] [1+(1−β)w] F(k).

Its logarithmic derivative in β is −w/[1+(1−β)w] times 1−k²(2+k)/[2(1+k)(1+k+k²)], whose last factor lies in [3/4,1]. The full-strength value thus falls fractionally faster than at 1%. Their ratio is smallest at β=1, where it exceeds F(.934)/F(.999)>1.033.

Test a common shape U=1+D f(x), with 0≤f≤f(1) and ∫₀¹3x²f dx=1. Then

    d(J/D)/dD = −f(1)²/[1+D f(1)]² + ½∫₀¹ f²/(1+D f)² dx < 0.

This follows by bounding the integrand by its rim value. The two readings exclude this fixed shape even without measuring a pull. The assumption concerns radial proper spacing relative to areal spacing. It need not follow from keeping one density profile or one pattern of neighbouring colours.

## Controls with one fixed calibration per series

At L=1.35 both calibrations admit synthetic interiors with different shapes. The ratios are **51.28 and 94.94**. For each nonzero strength interpolate U−1 between two functions dₙxⁿ, dₙ=(n+3)D/3, using the powers in the receipt. Each has the right volume. At a pure power, J−dₙ/(1+dₙ) lies between

    dₙ²/[(1+dₙ)(4n+2)]   and   min{dₙ²/(4n+2), dₙ/(2n+2)}.

The two powers bracket the required J by more than .00001, so a mixture exists by continuity. Numerical integration illustrates one root. Choose log[N/N(0)]=(U(1)²−1)xᵐ/(2m), m=2³⁶ throughout. This joins the vacuum lapse slope, gives increasing NU and preserves nonnegative density. These controls allow extreme stresses, especially on the very compact full-strength zero-offset arm.

The one-way radial flight in rim ticks is between 1.349 and 1.36 by bounding the lapse factor between 1 and z and integrating U. Clock drift through 2²⁰+3 is below .009 ticks on all profiles. On the 1% arm U(1)<1.01 also gives drift below .0001 ticks through the [paired comparison at 2²⁹](../row_27/paired_lapse.md). No single positive drift survives unbounded horizons with unchanged lag. The [sampled relay](echo_energy.md#how-sampling-changes-the-answer) reproduces the selected tag and reply bins for both series, including the [1% long interval](../row_27/long_tags.md). This checks timing compatibility only. The colour rates come from the material experiment. The examples illustrate the ambiguity on these three preparations, without a derivation of the proper geometry or a galaxy-scale source.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.strength_sweep"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_strength_sweep"
~~~
