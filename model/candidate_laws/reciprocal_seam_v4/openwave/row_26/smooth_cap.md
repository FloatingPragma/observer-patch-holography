# Can a smooth stationary input restore positive regional weighting?

**The three-face comparison rules out every positive weighting of one candidate energy density.** The slowest mode gives .22881 times the entropy response of an equal average over three modes. For the specified energy assignment each of those faces would require a ratio of at least .73598. This uses neither the angular radius nor an adjustable gain.

[Calculation](smooth_cap.py) · [Receipt](smooth_cap.json) · [Direct entropy checks](test_smooth_cap.py) · [Same regions](cap_mix.md) · [Shell test](shell.md)

## Two stationary preparations

Use the free field on the same complete Level 3 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The four groups of faces centred on 40 retain all local potential differences and centred fluxes, including the total flux. They reconstruct the same Gaussian entropy as in the [cap experiment](cap_mix.md). The additional two-face control omits 41. These are simulated field preparations with no matter release.

On separate copies of the c5 vacuum add independent centred Gaussian displacements with variance t ≥ 0 in **both** whitened quadratures of the slowest nonuniform mode. Compare with variance t/3 in both quadratures of each of the three lowest nonuniform modes. Each free step rotates each plane, so both preparations are stationary. The second increment is isotropic within this triplet. The frequencies differ, and isotropy of the resulting physical sky does not follow. In the quadratic field units the energy slopes are ν₁ = .325135 and mean ν = .333327. These are independent of entropy. Take the right derivative at zero. The calculation sums the corresponding [modular slopes](cap_mix.py) and the test independently differences actual Gaussian entropies with positive increments.

## A specific local price

Let U be the area-scaled orthonormal mode columns and L = C A⁻¹ᐟ² U, where C is signed seam incidence. For one added occupation in mode j let kⱼ = Σₑ Lₑⱼ² and νⱼ² = kⱼ(1−kⱼ/36). Put the centred kinetic energy on faces and split each corrected potential square equally between the two incident faces. In detail the potential uses the gradient of the field after multiplying each mode by √(1−kⱼ/36). Its energy plus the kinetic term is exactly the free effective quadratic. The face price per unit t is

    eᵢⱼ = (νⱼ/2) [Uᵢⱼ² + Σₑ |Cₑᵢ| Lₑⱼ² / (2 kⱼ)].

Each column sums to νⱼ. The three-mode price is the column mean. This is one spectral assignment to faces. The filter can require data outside the cap. Global conservation alone does not select the local assignment.

If the entropy slope were a common positive linear weighting of these prices inside the cap, its slowest-to-triplet ratio would be a weighted average of the corresponding face ratios. On faces 40, 41 and 47 these lie between .73598 and 1.07597. Even absolute errors of 10⁻⁶ in each slope and each price leave the minimum above .73 and the measured ratio below .23. This is a conditional tolerance, without a claim of sample precision.

## What if the radius is uncertain?

Use the [spherical kernel](shell.md) K max(cos θᵢ−cos a,0)/sin a with K = 2π√(2/mean ν²) from the earlier diagnostic scale. The last column below compares the two preparations with any common K. For a fixed face set its ratio is fractional linear in cos a with positive denominator. The extrema are at the last included and first excluded angles. Both endpoints are allowed as bounds.

| Nominal a | Faces | Triplet entropy slope | Slowest / triplet | Predicted ratio over entire radius window |
|---:|---:|---:|---:|---:|
| .175 | 3 | .00261524 | .22881 | .8403–.8536 |
| .225 | 5 | .01150955 | 1.05378 | .7625–.8184 |
| .300 | 8 | .01706956 | .78835 | .7220–.7404 |
| .350 | 12 | .02655532 | .82882 | .6966–.7006 |

For the triplet alone each window contains some radius consistent with the discrete price at the diagnostic K. No radius was selected from that comparison. A strictly uniform round-sphere density gives K mean(ν) (1−cos a)²/(4 sin a). The measured-to-predicted ratio stays above 1.223 for five faces and below 1.213 for twelve, excluding a common rescaling.

The weaker [nonnegative shell test](shell.md) fails at nominal radii. Successive secants in units of total energy are .02394, .01433 and .02864. However the same face sets at .1573, .232, .2789 and .3406 admit increasing positive secants. This example tests sensitivity to radius. It is no independent calibration.

The matched stationary comparison therefore excludes one energy assignment across these preparations even allowing the radius uncertainty. Proper geometry, stress including boundary contributions and the area response remain independent premises for gravity.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.smooth_cap"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_smooth_cap"
~~~
