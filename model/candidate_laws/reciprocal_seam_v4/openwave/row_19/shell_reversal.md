# How much of the response must lie outside the inner region?

**The measured effect of the correlation changes sign as the region grows.** If these three entropy readings come from the same nonnegative radial source for each preparation, one weighted comparison in the intervening shell must decrease by more than **7.25%** relative to its independent-sign value. This tests a spatial interpretation of the readings. No radius, additional gravitational mass or galactic effect has been measured here.

[Bounds](shell_reversal.json) · [Calculation](shell_reversal.py) · [Checks and an extended positive control](test_shell_reversal.py) · [Two regions](equal_action.md) · [Three regions and rank certificate](../row_26/compact_action.md)

## The observation

Use the [same preparations and three joint registers](../row_26/compact_action.md) on the Level 3 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The holders at 84–87 and 121–126 supply the two signed impulses. Compare the launch entropy derivatives at zero admixture. On separate copies [124](../row_26/crossing_action.md) and [73](../row_27/direct_marks.md) can recover the source moments used in that prediction. The geometry is the hypothesis being tested.

Use U for same minus opposite signs, H for the average of those two slopes. H is also the independent-sign reading, by linearity in the perturbation. Y uses only the second impulse and X only the first.

| Faces in cap | U | H | Y | X |
|---|---:|---:|---:|---:|
| 8 | .060382 | 6.335507 | 2.777715 | 3.557792 |
| 12 | .089497 | 6.891305 | 2.995948 | 3.895357 |
| 13 | −.093017 | 9.141613 | 2.998750 | 6.142863 |

These rounded slopes are in nats. Allow ε=.004110 on **each input slope**, including the .000110 numerical enclosure. This gives at most 2ε on U and ε on H. The wider budget is a tolerance and does not establish the physical accuracy of the kernel.

## Keep the kernel, release the compactness assumption

Suppose the three regions are concentric and matched at launch. For each preparation let the nonnegative effective contributions extend even beyond the survey. Require [one calibrated kernel](../row_26/shell.md) with a common positive factor absorbed in the weights,

    y(x) = Σ eⱼ max(x−uⱼ,0).

For flat balls take x=R² and y=R S where S is the measured slope. For a spherical cap of angle a strictly between 0 and π use ρ=tan(a/2), x=ρ² and y=ρ S. For an individual contribution at angle θ, put u=tan²(θ/2). The spherical weight (cos θ−cos a)/sin a becomes (x−u)/[ρ(1+u)] inside the cap. Absorb the fixed factor 1/(1+u) into e. For flat balls put ρ=R. In both cases y/x=S/ρ. Index the regions 1,2,3 in order. Every source term makes y/x nondecreasing. Thus Y alone requires

    ρ₃/ρ₂ ≤ (Y₃+ε)/(Y₂−ε) < 1.00369.

Put k=ρ₂/ρ₃. Let L and J denote the first and second secants of y against x. For U, L is positive even after errors, since U₂−U₁>4ε and ρ is increasing. The next secant J is negative. Compare it with J for H. For k₀=(Y₂−ε)/(Y₃+ε),

    −J_U/J_H ≥ [−U₃−2ε + k₀(U₂−2ε)]/[H₃+ε − k₀(H₂−ε)] > .0725.

The numerator increases and the positive denominator decreases as k increases. This is a comparison of **changes** in spatial readings. For each sign preparation the difference W=J−L weights the contribution at u by a tent function. It is zero for u outside (x₁,x₃), increases linearly from zero to one at x₂ and decreases linearly to zero at x₃. Thus W_H≥0, W_U<0 and W_H≤J_H. W_H cannot vanish because both individual shell readings are nonnegative and different. It follows that **(W_opposite−W_same)/W_H > .0725**. The sign refers to a difference, with no need for either source to have negative energy.

## How concentrated could the first impulse be?

In flat balls J_X is at most the total weight E_X. In units X₂/R₂, its lower bound is

    E_X R₂/X₂ ≥ k (X₃/X₂ − k)/(1−k²) > 78.

Use k≥k₀ above and replace the ratio by (X₃−ε)/(X₂+ε). The right-hand function increases with k for any ratio above one. The weight inside half the middle radius contributes at least three quarters of its value to X₂/R₂. Hence **less than 1.71%** of the total X weight could lie inside that half radius. This is a severe restriction on using the launch register to describe a localized source. It depends on the unverified region and normalization hypotheses.

This also excludes every flat three-dimensional profile with a nonincreasing radial mean density on these assumptions. For density f,

    X(R)/R⁴ = constant × ∫₀¹ t²(1−t²) f(Rt) dt.

A nonincreasing f makes that expression nonincreasing, so X₃/X₂ ≤ (R₃/R₂)⁴ < 1.01482. The two X readings instead require X₃/X₂ > 1.57425. Somewhere the density must rise by a factor above 1.55 between corresponding radii, or be positive where the smaller argument gave zero. This conclusion concerns the X trial, with the upper radius ratio derived independently from Y.

## Could the second impulse be localized inside the 12-face region?

**2a Observer measurements to 2b Consensus spacetime.** In the [free field](../row_26/flux_pair.md) either unit impulse adds one unit of the same conserved quadratic above blank. All four displaced faces are in the 12-face register. Suppose the two impulses also have equal total source weight in the same flat proper-ball comparison. Then **less than .977% of the Y weight lies inside or on the middle ball**, even if X extends outside the survey.

Use just the 12- and 13-face X and Y readings. For either preparation the [positive secant bound](../row_26/shell.md) places J between the weight inside the middle ball and the total weight. With k=R₂/R₃ ≥ k₀ as above,

    E_Y(R₂)/E_X(total) ≤ J_Y/J_X
       ≤ [(Y₃+ε) − k(Y₂−ε)] / [(X₃−ε) − k(X₂+ε)].

The denominator stays positive and the fraction decreases with k. At k₀ the bound is below 1/102.41 even with ε=.004110. A source confined to the middle ball on Y would therefore require X to have over 102 times the total weight of Y. The [test](test_shell_reversal.py) attains the exact bound for these four error intervals alone by distributing equal totals on shells at the centre, the middle radius and twice that radius.

This rejects identifying the contained free-field contributions with a localized source under those hypotheses. Neither the proper balls nor equal gravitational weights follow from the register or its causal order. No mass, force or value of G is inferred.

## Can a nonnegative distribution pass?

Yes. The [rational check](test_shell_reversal.py) constructs one explicit family for the nominal table, with supplied flat radii 1, 1.05 and 1.05021. Write each reading as a quadratic form on the two impulse amplitudes. Use the measured X and Y on its diagonal and U/4 off the diagonal. With these radii, y₁, L−y₁ and J−L are positive definite matrices. Put those three weights at u=0,x₁,x₂ respectively. Since x₁=1 they recover all the readings within .000002. Adding 6000 times the identity minus J at u=2 gives a positive fourth weight outside the survey, making the total exactly proportional to the free energy of the two impulses.

This construction was chosen to fit the table. It establishes that an extended interpretation remains possible. The radii and source profile of a physical system cannot be inferred from that fit. OW-19 requires the excess attraction, amount and profile to follow independently, with the ordinary coupling and a check on motion and light.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$p.shell_reversal"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_shell_reversal"
~~~
