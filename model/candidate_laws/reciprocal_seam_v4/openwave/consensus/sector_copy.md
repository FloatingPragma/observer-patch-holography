# A second local scalar can be silent on the same source

**Alternating adjacent angular signs gives a second independent local field in the blank limit. The smooth [shear drives](shear_source.md) displace only the first.** A different preparation alternating with the receivers moves the signal into the second field. This distinguishes changing the detector from changing the drive.

[Calculation](sector_copy.py) · [Numbers](sector_copy.json) · [Direct gradient controls](test_sector_copy.py)

## 2a · Two receiver settings on one bank

Use the [paired path returns](screen_return.md), independent copies per angular slot, two continuing writes per sweep, and the [angular field normalization](../row_28/current_field.md). For even q set N=5q sweeps per delay unit. Take νₓ=k/q from −1 to 1 and M=q² azimuths 2π(l+¼)/M about x. Each slot has weight 1/(2qM), halved at the two poles. Keep independent slots even there. On the same matched origins, taps and appointment labels compare the ordinary sum with a second sum multiplying the l-th amplitude by gₗ=(−1)ˡ. These are supplied comparison settings.

For any smooth angular F, pairing neighbours gives

    |⟨g F⟩grid| ≤ (π/M) sup |∂azimuth F|.

Each self covariance is identical since g²=1. For smooth compact spacetime tests the one-channel lag limit is uniform in direction. Apply the bound to the limiting covariance integrand. **Every mixed two-point function tends to zero**, including at timelike separations. The independent-slot moment proof applies to either choice at each insertion since the signs are bounded and N² max weight = 25/(2q) → 0. The blank therefore gives two independent Gaussian scalar fields, each local in the assigned chart. There is no fixed limiting sign function as in the [single-channel locality test](angular_locality.md).

The argument works for any fixed finite stack of bounded periodic sign or real weight patterns rⱼ(l) orthonormal under one period, with r₀=1. Use M divisible by the period and group whole periods in each angular sum. Products rᵢrⱼ average to the Kronecker delta against every smooth factor in the limit. The number of modes and period stay fixed under refinement.

## 2a · What the two receivers see under drive

In the [coherent displacement convention](../row_26/current_ball.md) every fixed smooth drive projects to zero in the extra modes by the same angular bound, also after spacetime differentiation on a compact window. This holds separately before mixing the hidden signs and choices. For a control multiply the X and Y drive templates respectively by Σ aⱼrⱼ and Σ bⱼrⱼ. Keeping the other source settings unchanged, field j then sees, up to the common fair sign and amplitude √t, one of

    (aⱼ xz + s bⱼ y)/√2,       (bⱼ yz − s aⱼ x)/√2

with equal weight. For the plus-minus arm difference the covariance in that field is aⱼbⱼ times the original. Thus its vacuum-subtracted canonical shear slope is aⱼbⱼ(−y/2,x/2) in xz,yz. The improvement difference vanishes by the zero coincident covariance. Summing with common units gives curl a·b. This takes the field limit on smooth tests first, then the stress of the resolved waves.

| X pattern | Y pattern | Limiting curls by field | Total |
|---|---|---|---:|
| 1 | 1 | 1, 0 | 1 |
| g | g | 0, 1 | 1 |
| 1 | g | 0, 0 | 0 |
| 1+g | 1−g | 1, −1 | 0 |

The last control preserves the entire first field in the limit. It doubles the mean squared drive multiplier on each bank. With a₀=b₀=1 the sharp bound

    |a·b − 1| ≤ √[(‖a‖²−1)(‖b‖²−1)]

follows by Cauchy–Schwarz on the other entries. Thus separately checking the launch budgets can rule out this cancellation. These budgets are ratios of angular mean squares of the prescribed drives to the same smooth templates, with the hidden choice held fixed. A sign flip alone leaves those budgets intact, as the third row shows. They are not measured gravitational or electrical energies.

## One local bit per pair checks the budget

On fresh repetitions of the **same coherent preparation**, read whether the parked mark on E left its reference, before the sign probes. Count every ready trial. Neither the sign nor the choice is revealed. In slot l of one bank let hₗ be the unknown pattern and bₗⱼ² the squared norm of the unit template j=Q,L acting on the blank, including the directional envelope. The [blank returns](field_sequence.md) fix b² by the template's quadratic form in W. The kick includes σhₗ√(t wₗ/2) with slot weight wₗ. Since it rotates the blank into a pair with both references empty, the exact loss probability is

    pₗ = ½ Σⱼ sin²(hₗ bₗⱼ √(t wₗ/2)).

Divide Σpₗ in each bank by Σₗⱼ wₗ bₗⱼ²/4. The two answers tend to C_X=t‖a‖² and C_Y=t‖b‖² by period averaging. Indeed 0≤z²−sin²z≤z⁴/3 gives summed error O(max wₗ) at fixed t for bounded patterns and smooth templates with a nonzero limiting denominator. At finite mesh the quadratic coefficient is exact at t=0. This assumes the same multiplier for both templates and calibrated unit profiles. The separate 17-stop demonstration normalizes each kick to π/4 and by itself always gives loss ½.

Compare to the original field's signed curl K=t a₀b₀ on matched copies, retaining the amplitude t in both readings. Cauchy–Schwarz on (|a₀|,‖a⊥‖) and its counterpart gives

    |K_all − K| ≤ √(C_X C_Y) − |K|.

Saturation of |K|=√(C_X C_Y) fixes the total. Even √(C_X C_Y)<2|K| excludes cancellation. This needs no command value for t. Use upper budget and lower absolute curl bounds in the strict test.

**Finite gain control.** The [parking replay](sector_copy.json) uses the two [17-stop profiles](shear_source.py) without kick normalization, two equal slots w=1/16 and t=1. It propagates both marks with the [guide turns](guide_control.md) and exponentiates on the returned span. The blank independently gives unit denominator 1.7431002×10⁻⁵. Multipliers 1,1 and 1,−1 both give loss 8.71545×10⁻⁶ per slot. Multipliers 2,0 give 3.48612×10⁻⁵ and zero. Their normalized sum is 1.999954, apparently .999977 after blank subtraction alone with a simulated detector .02+.5p. A known parked start and a full swap out give .02 and .52. Subtract the first and divide by their difference per slot before summing.

With a stable affine detector of contrast at least .5 and error ε in each of the three rates, each corrected loss has error at most 2ε/(.5−2ε). At ε=10⁻⁸ this gives less than .00460 in the two-slot budget with exact unit calibration. These are computed probabilities and an assumed resolution. All tested kick angles are below .01 in magnitude, bounding fractional loss from the sine by .01²/3. At arbitrary finite angle a full rotation can hide power. The aggregate inference uses refinement or a separate small-angle bound, matched units and control of preparation errors. The parking bit alone cannot establish the sign or identify the physical stress.

## Finite check and scope

Choose the X envelope exp(−1/u) for u=νₓ²−νᵧ²−1/8 positive, zero elsewhere. Interchange x,y on Y. Use the same continuum denominators for all grids. On the polynomial plateau use the measured Im W₁=−1/2 and reversed lag to difference the two primitives −w²/2 and w³/6 in the delay w. Multiplying by N gives −w and w²/2+1/(6N²). Three central appointments determine the linear and quadratic coefficients exactly in this stencil. Erasing phase gives zero. Contract with the envelope moments νᵢ² and νᵢ²ν_z² as in the source formulas. Reflection in x kills the crossed x,y derivatives even at finite q. For the four resulting coefficients X,XZ,Y,YZ the curl is (X·YZ+XZ·Y)/2. The tests also compute both stresses directly from the directional gradients.

The largest absolute companion coefficient on smooth drives goes from .31203 at q=4 to .00010747 or less at q=8 and below 2.1×10⁻⁹ at q=16. The first curl at q=32 is .998459. These are simulated lag and angular quadrature comparisons. They do not establish an autonomous second species, a common physical localization, or which stress gravitates. Unresolved modes growing in number with the mesh and unsmeared microscopic stress require separate controls.
