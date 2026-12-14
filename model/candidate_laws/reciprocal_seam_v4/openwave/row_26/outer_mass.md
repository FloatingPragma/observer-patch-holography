# One independent upper bound would suffice outside the second radius

**A pair of observers can move the test farther out to avoid the ambiguity of the inner radial profile.** On the prepared five-holder guide the larger two entropy responses give a lower bound of 60 on the mean source in the [regional units](shell_signs.md). An independent upper bound of 60, even just on the unlabelled mixture, would force the entire region outside 2L to be empty of this source. This is a conditional calibration test. The measured total of five guide scores has the right ratio. Its conversion to physical energy is open.

[Readings](outer_mass.json) · [Calculation](outer_mass.py) · [Exact and numerical tests](test_outer_mass.py) · [Finite proof](OuterMass.lean) · [Earlier shell mean](shell_action.md)

## 2a · What the observers read

Use the prepared [Level 4 path](contact_clock.md) 291–290–481–483–480, seed 2026120113, same charge, exterior and order. The receipt pins the chart and release manifest. On fresh copies compare U = 11111, the correlated reference R, the [stationary launch ψ](stationary_pair.md) and their unlabelled half mixture W = (R + ψ)/2. The initial mixture is a preparation. All derivatives below are taken at R, including when comparing two other trials. No intervening observation is made before the selected visit.

* For each of the [three tag paths](first_replies.md) at each of three ages compare the blank and tag frequencies. Recover Q by the nine coefficients of that experiment, with no spatial weights.
* Separately measure the [local contact register](contact_tensor.md). Keep each setting and all answers. At radius index i take 2400i/ln 2 times the rest entropy slope towards the launch less that towards U, naming this result Dᵢ. The receipt includes the local slopes before weighting. Here U is a same-charge subtraction. The physical use of that subtraction needs calibration.

| Trial | Q by tags | D₁ | D₂ | D₃ | 2(D₃−D₂)/5 |
|---|---:|---:|---:|---:|---:|
| U | 0 | 0 | 0 | 0 | 0 |
| R | 13/3 | 6 | 60 | 190 | 52 |
| ψ | 17/3 | 10 | 88 | 258 | 68 |
| W | 5 | 8 | 74 | 224 | 60 |
| Phase erased | 13/2 | 9 | 90 | 285 | 78 |
| 12222 at A | 2 | 1.5 | 19.5 | 79.5 | 24 |

The last row is a moving control. The [native operator test](test_outer_mass.py) checks D₃−D₂ = 30Q on all colour columns. This identity uses the weights on each holder. It cannot set the conversion between Q and a gravitational source. The [two-way phase and gain](../row_27/relay_phase.md) give another check on the stationary family.

## 2b · A one-sided calibration

Assume the same static spherical interpretation of the two matched proper balls as in the [equal-shell argument](../row_27/equal_shells.md), with the common ordinary calibration κ there and no omitted vacuum or wall change. For each of R and ψ **relative to U**, suppose

    dM = x²ρ(x) dx ≥ 0,     Dᵢ = ½ ∫ (i²−x²)₊ dM.

Here x is area radius in units L at reference. Use the whole source, including any matter beyond the balls, and require the same affine response on W. Positivity concerns the stated differences. It is an extra physical hypothesis. For the continuum assume regular profiles and no unmeasured layers. A finite survey uses the stated weights on its cells.

For either trial put I=D₃−D₂ and M=∫dM. Then

    5M−2I = ∫ min(5, (x²−4)₊) dM ≥ 0.

The two lower bounds are 52 and 68. **Measure just M(W) ≤ 60 independently.** Both bounds must be saturated. The kernel is positive at every x>2, hence no mass of either comparison lies there. [Lean checks the finite implication](OuterMass.lean). The same zero transfers to all inputs if each nonnegative cell reading relative to U is a linear effect on the five-holder input, since W contains the [faithful reference](blank_gain.md). This last extension requires positivity on all inputs.

The total bound matters. Concentrate positive masses (20,32,16) at squared radii (0,1,4), or (20,32,20) at (0,1,5). Both discrete controls reproduce all three ψ moments. The second has mass 72 and changes the exterior. It fails the independent cap.

### How much energy is that?

With c=ℏ=1, G=1/(4η) and κ=ln(2)/(2400·8πηL²), a mass in these units means GE/L=κM. Thus an equivalent upper bound for the change W relative to U is

    2L E(W) ≤ ln(2)/(40π) ≈ .005516.

For example, a calibrated phase derivative under uniform proper-time variation over a reference round-trip duration 2L could test this bound if the same matter action couples to that lapse, including all work, stress and subtraction terms. This is **a proposed calibration**, requiring independent timing. The guide readings have not supplied it.

One possible identification already fails. The ongoing active exposure alone has readings π/3 and π/2 on R and ψ after subtracting U. Their ratio 3/2 disagrees with 68/52. If Q carries energy A per proper count τ, setting M=12Q requires (L/τ)A=ln(2)/(400π). Using this as a definition of A would assume the calibration. The [earlier scale test](stress_scale.md) uses a different reference and ticket normalization. It excludes its own joint assignment. Other clock calibrations remain possible.

## The held observations

For the pressure step require zero radial stress in the empty region. One sufficient hypothesis is |p|≤ρ for each comparison to U. Their difference needs no sign assumption. Then for ψ less R, the measured changes imply m=16 and p=0 on x>2 within the reconstruction. Assume the [same radial balance, clocks and propagation](shell_action.md#2b--eliminate-the-unknown-interior). A station ranging to a freely released probe would infer outward-positive acceleration slope −16κ/(L x²).

Take a=9/4, c=3 here for the two station radii in units L. These are proposed stations. The smaller radius leaves a margin from the edge of the source. The inward response at a is 16/9 of that at c. On the same source, Inner sends two identified outward signals at sine 1/2. Outer compares their spacing with the sent spacing and records the arrival angle and swept angle. Use impact parameter b=a/2. The [ray comparison](../row_27/exterior.md) gives the following slopes in units of κ,

    log spacing ratio   16(1/a−1/c) = 16/9,
    bend                (32/b)[√(1−b²/c²)−√(1−b²/a²)] ≈ 1.73509425.

The independent test integrates the swept ray and adds the arrival contribution.

### Precision

Allow absolute error ε on each D and upper uncertainty δ on M(W). Set H=2ε+5δ/2, K=max(1,(9−a²)/(a²−4)). For each trial let e be the error of I relative to its central value and S=5M/2−I its nonnegative slack. Across the two arms ΣS ≤ 5δ−Σe. At any station x in [a,c],

    |5m(x)/2−I| ≤ K S.

This holds pointwise in the integral. Inside x the loss is the slack kernel itself. Above x, the retained weight divided by the loss is at most (9−a²)/(a²−4). In the difference of the two trials, the absolute mass error is at most 4KH/5, using |e₁−e₂|+K(5δ−e₁−e₂) ≤ K(5δ+4ε). With the dominant bound the integral of |x Δp| from a to c is at most 4H/[a(a²−4)].

At ε=δ=.001 these bounds are .013342 and .007530. Use the unit-mass coefficients above for the mass error. The pressure terms cost the full integral for spacing and at most b/√(a²−b²) times it for bend. The corresponding errors are below .009012κ and .005794κ. These allowances exclude errors of the physical identification, geometry and finite-amplitude approximation. An integral bound alone gives no pointwise control of the acceleration where pressure might concentrate.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.outer_mass"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_outer_mass"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OuterMass.lean)
~~~
