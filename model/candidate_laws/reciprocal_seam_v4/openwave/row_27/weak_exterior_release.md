# Two averages of released probes from the same exterior records

The [two signed balances](weak_exterior.md) used to predict a clock ratio and a lower bound on bending also predict two averages of local attraction. A positive average can coexist with an outward acceleration at a specified station. The bounds below concern the reconstructed spherical geometry conditional on those balances. No v4 source or spatial survey is identified with this geometry here.

[Calculation](weak_exterior_release.py) · [Receipt](weak_exterior_release.json) · [Independent checks](test_weak_exterior_release.py)

## The additional held comparison

Use [Inner and Outer](exterior.md#the-records) and static stations on the same surveyed annulus. Release a test body from rest relative to each station on separate copies. Assume geodesic motion in the same static metric used for the null comparison. Compare the initial inward acceleration j = −d²r/dτ² in area radius r on the released probe's proper clock. Equivalently the static observer can measure inward acceleration g by local ranging and use j = √f g, as in [the release test](exterior.md#released-probe-and-the-missing-source).

Write x = r/R and keep the earlier lapse A, spatial survey f and D = log(A/A₁) − ½ log(f/f₁). At release the radial geodesic equation gives

    Rj = f A′/A = f′/2 + fD′,
    ∫₁² Rj/f dx = ∫ g dℓ = log z.

Here dℓ = R dx/√f is proper distance, and z is the outer arrival interval divided by the inner emission interval. This identity is an independent consistency test if the observers take both readings. For a prediction, use the directional balances and spatial survey and hold both readings out.

For κ = 1 or the [angular tail H](weak_exterior.md#prediction), set

    Nκ = ∫ κ/(x² f) dx,     pκ(x) = κ/(Nκ x² f),
    M[κ] = ∫ κD′ dx.

Here M[1] = m₀ and M[H] = m₁ in the earlier notation. All integrals run from 1 to 2. Use pκ as a sampling density in area radius x or as a weight on a survey of releases. The exact prediction is

    mean under pκ of 2R x²j
       = ([κ log f]₁² − ∫ κ′ log f dx + 2M[κ])/Nκ.

Thus no derivative of the measured f is required. A finite implementation needs a sampling or interpolation error bound for the release averages. It also needs control of the start velocity, the resolution of initial acceleration and the shared radius and clock calibration.

For the spatial profile f = 1−h/x the result simplifies to **h + 2M[κ]/Nκ**. This step assumes the spatial profile only. The lapse need not be the vacuum lapse. For 0 ≤ h < 1 the constant choice gives N₁ ≥ 1/2. Consequently any independently established lower bound on h gives a lower bound on the mean after subtracting 4|m₀|. At h = .01 and |m₀| ≤ .00001 the mean lies in [.00996, .01004]. This result constrains a weighted inverse-square comparison. It does not establish that every local reading follows an inverse square.

## A sign reversal at a station despite both averages

Use the same f with h = .01, the same launch sine s = 1/2 and W from the angular comparison. Modify the reference lapse A ∝ √f by a factor exp D. In a narrow interval about x₀ = 1.5, put

    δ = .001,    a = .0001,    t = ½ + (x−x₀)/(2δ),
    D = a L(t)/W(x),    L(t) = t³(1−t)³(1−2t)   for 0 ≤ t ≤ 1.

Elsewhere set D = 0. The first two derivatives match at the edges. The endpoint change vanishes and ∫ WD = 0 by antisymmetry. **Both signed moments and both weighted release means therefore stay fixed exactly.** The endpoint clock ratio is unchanged. The bend increases strictly by convexity, by less than 2.1 × 10⁻¹⁴ radian. Indeed 1/W increases and stays below 8. The two lobes of L have peak magnitude (3/14)³/√7 < 1/250, so

    |D| ≤ 8a/250,    ∫ |D′| ≤ (8·4+8)a/250 = .000016.

This meets the earlier optional variation budget. The bound on the bend uses ∂ᴅ²F < 2 over width 2δ and the cancellation of the linear term.

At the centre D′ = −a/(64δ W(x₀)). The direct release changes Rj from +.00222222 to −.00359803. Shrinking δ further increases the local effect without increasing the variation bound. The example allows radial stress of either sign and has zero rest contraction. It lies outside exact vacuum and any stronger hypothesis forcing that stress to vanish. Excluding such a profile at one station needs more than the stated averages.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.weak_exterior_release`. The rounded rates, integrals, angles and interval endpoints use units of 10⁻¹⁰. The control dimensions and the rational variation bound are unscaled.
