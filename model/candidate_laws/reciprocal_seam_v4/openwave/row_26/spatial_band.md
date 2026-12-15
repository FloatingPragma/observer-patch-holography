# A spatial check from bearings alone

**One outward track gives a weighted change of proper volume with only the two rim radii identified.** The same track can therefore test a consequence of entropy balance independently of an inverse-square release. One band leaves the change of ordinary volume undetermined.

[Calculation](spatial_band.py) · [Conditional predictions](spatial_band.json) · [Independent checks](test_spatial_band.py)

## 2b · What Inner and Outer would compare

Take the [angular survey](angular_release.md) on a stationary spherical band u to v. Keep common radial axes, calibrated directions in one plane, identifiable crossings and independent areal radii at both ends. Inner emits, Outer identifies the landing, and intermediate observers record the azimuth Φ and local angle θ to the outward radial direction. Sample azimuth, including misses and coverage corrections. Fresh copies may replace disturbing detectors. Require increasing r and Φ along a nonturning track, with 0<θ<π/2.

Write the spatial line element as dr²/F + r²dΩ², F>0. Local radial distance is dr/√F and local transverse distance is r dΦ. Consequently

    J = ∫ cot θ dΦ = ∫ᵤᵛ dr/(r√F).

No interior radius labels, common clock, geodesic equation or lapse profile enter this equality. In a static chart it is also the optical radial increment divided by optical radius, integrated over the band. Both optical lengths carry the same lapse factor. A time-dependent F would sample the times of passage instead of giving one spatial slice.

Take a drive derivative at fixed rims about F=q²=1−r² in reference horizon units. With m=−rδF/2 and enclosed proper volume V,

    δJ = ∫ᵤᵛ m dr/(r² q³) = ∫ᵤᵛ d(δV)/(4π r³).

This check is independent of a weighted release mean. Changing only n=δ log N changes the initial inward response D=r²q² n′+2r²m/q² and leaves J fixed. Conversely choose m positive with n′=−2m/q⁴. Then D vanishes everywhere and δJ is positive. Neither result assumes a gravitational field equation.

## Stationarity and the missing anchor

For the [compact-source comparison](optical_balance.md#2b--from-a-spatial-profile-to-a-release), let W=rδSᵣ/(2q) with the same fixed-volume convention, and fix η independently. If η d(δV)=dW and dW=πE d(1/q) from the [earlier source readings](incoming.md), then m=M=E/(4η). The independent prediction is

    η δJ = (E/4) [r/q − q/r]ᵤᵛ.

| Band | Gain multiplying M in δJ | η δJ wide | η δJ narrow |
|---|---:|---:|---:|
| 1/5 to 1/4 | 1.080071 | 3.83484 | 7.66967 |
| 2/5 to 1/2 | .700152 | 2.48592 | 4.97183 |

Conversely agreement on **every subinterval with surveyed endpoints** gives m=M by continuity and the strictly positive weight. Even finite J known on all subintervals gives F from ∂ᵥJ=1/(v√F). One known value of ηδV−W is still needed to fix the integration constant for **absolute** stationarity. A finite list suffices on its covered intervals if the residual m−M has one known sign on each and the equalities are exact. Otherwise each comparison tests a weighted mean only.

**Why this particular weight.** Multiply the spacetime metric by exp(2tψ) for any smooth ψ vanishing at the two rims, restoring areal coordinates. Its contribution to m is −r²q²ψ′−r³ψ. A linear integral with smooth weight w is unchanged for every such ψ precisely when (r²q²w)′=r³w. Hence w is proportional to 1/(r²q³). The integrand contributed to δJ is −(ψ/q)′. Ordinary shell volume meanwhile changes by 12π∫ r²ψ dr/q. A positive bump between any two adjacent surveyed rims therefore preserves all those angular comparisons while changing shell volume. This also preserves the light paths and endpoint rates.

## What finite angular samples can decide

For increasing cot θ on an azimuth span P, left and right endpoint sums on n equal intervals bracket J. Their exact difference is P(cot θᵥ−cot θᵤ)/n. Require monotonicity independently. For an outward null ray it follows when optical radius increases, since sin θ is constant divided by optical radius. Error ε per cotangent adds Pε per sum at exact azimuths.

The [two bands](release_count.md) fit the stated blank flight window. In the synthetic exterior N²=F=q²−2t/r the optical radius increases since r>3t. At launch sine 1/2, 512 bins and t=±.001, the secants are bracketed inside [1.014,1.147] and [.614,.786]. The third derivative of the radial integrand is 15/(r⁴ F^(7/2)), so with F>.74 the extra central-difference error is under .0005. A different profile needs its own bound. Both launch sines 1/2 and 1/3 reproduce the predicted gain within 10⁻⁸ by numerical integration at smaller steps. These are instrument controls. The angular track, its coverage on a stationary domain, and its identification with the entropy preparation remain to be established on v4.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.spatial_band` and the linked tests from the repository root.
