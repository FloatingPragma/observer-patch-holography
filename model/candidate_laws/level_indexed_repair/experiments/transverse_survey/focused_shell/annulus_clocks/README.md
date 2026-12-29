# Can one shell survey predict two observers’ clock readings?

Two observers can test the static round exterior without choosing a metre, a second or a mass for the source. They measure the circumferences at their two stations and the proper radial separation between them. Those spatial readings predict **how much faster the outer resting clock has to run**. A second test releases probes at the two stations and predicts the ratio of their times to fall through the same fraction of the starting radius. This is a conditional implication of the [rest and radial balances](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3468). The native timing control below tests an existing candidate for the radial survey.

## One spatial survey and a held clock comparison

Take a stationary round, stress-free exterior of a round source with positive total mass, with negligible cosmological term (zero in the exact formulas). Both stations remain outside the source and above the static horizon. Let the inner areal radius be r₁ and the outer radius be r₂. Each is the circumference of a surveyed great circle divided by 2π. The two radii and the proper radial separation ℓ₁₂ must use a common calibrated length standard on the static slices. An independent exchange of frequency standards must determine the outer-to-inner proper-clock rate q relative to the same static description. An observer can use a pair of matched clocks and stationary repeated signals if the relative frequency calibration and propagation have been established. Each observer dates events on its own clock.

Write k = r₂/r₁, β = ℓ₁₂/(r₂−r₁), and x = 2μ/r₁, with μ the mass length and 0 < x < 1. The rest balance gives (dr/dℓ)² = 1−2μ/r throughout the shell. Integration gives a finite spatial measurement,

```text
β = ∫₀¹ [1 − x/(1+(k−1)t)]^(−1/2) dt .
```

At fixed k > 1 the integrand increases strictly with x. A compatible spatial survey therefore determines x uniquely. At fixed positive x it decreases with k for t > 0. Both facts allow measurement intervals for k and β to be propagated without fitting any clock reading. The **radial** balance then predicts

```text
q² = (1−x/k)/(1−x).
```

This increases with x and with k. Positive x gives q > 1. Keeping exactly the same surveyed spatial geometry and setting the lapse constant gives q = 1 and violates the radial balance. A source of zero mass in the flat exterior gives β = q = 1. On a weak source the forecast can be small. At k = 2 the first-order shift is q−1 = (β−1)/(2 ln 2) + O((β−1)²). Testing that shift requires propagating uncertainties in both ruler and frequency comparisons.

| Controlled instrument reading | Forecast before looking at the clock |
| --- | --- |
| k between 1.99 and 2.01, β between 1.141 and 1.143 | The spatial survey alone gives 0.330 < x < 0.338. It predicts q between 1.11580 and 1.12097. |
| A resting clock ratio between 0.999 and 1.001 with exactly those same spatial readings | Incompatible with the two-balance prediction, consistent with the constant-lapse control. |
| A positive control with k = 2 and x = 1/3 | Its spatial reading lies in the stated interval. Its held clock ratio is √(5/4). |

These numerical readings are explicit geometric controls. The [verifier](check.py) bounds the integral between left and right sums of a monotone function on 1,024 cells, with integer square-root bounds rounded outwards. It evaluates the two compactness endpoints at the adverse ends of the k interval. The [finite algebra in Lean](Annulus.lean) checks the sign, the inverse clock relation and the fall-time ratio.

## A finite test with two released clocks

Release identical calibrated freely falling probes from rest at r₁ and r₂ in the same static reconstruction. Each probe records the proper time from release to the first independently ranged crossing of z times its starting areal radius, with the same 0 < z < 1. The entire drop must stay in the stress-free static exterior, including the inner endpoint zr₁. For release from rest at r₀, radial geodesic energy conservation gives (dr/dτ)² = 2μ(1/r−1/r₀) with c = 1. Substituting u=r/r₀ gives

```text
τ = r₀^(3/2) / √(2μ) × ∫_z^1 √[u/(1−u)] du .
```

The common factors cancel. The held outer-to-inner **proper fall-time ratio** is k^(3/2), or √8 at k = 2. The k interval in the table predicts 2.80724 to 2.84967, rounded outwards. This comparison requires matching the released probes and their clocks, tracking the same probe to each crossing, independently registering the fractional radii and controlling propulsion and relay residence. In the constant-lapse control a geodesic released exactly from rest stays at its original radius, so neither inward crossing occurs. A shape test cannot determine G. Weighing the source independently and fixing the entropy-to-area coefficient remain necessary for OW-26.

## What the native observers already resolve

On the held bounded Level 202 opening 1501, placement 7, observer 43 issued tickets 653 and 657 at its credits 1954 and 1966. Observer 66 received them at 1949 and 1961 on its own clock. A candidate for a radial ruler used paths 43–66, 66–95 and their concatenation. Allowing a full local credit of uncertainty on each send and receive stamp in the pre-survey calibration train, constant per-door calibration delays give a lower bound of 11/13 on 66’s credit in 43 units. The independently merged train at 66 gives the same lower bound on 95’s credit. Applying these rates to the reported survey credits, exact composition of the three funded wait-corrected echo spans would require the *sum* of those two rates to equal one. The absolute residual in the measured linear combination is at least 18/13 credits at 43. The verifier replays the [bilateral pulse books and radial controls](../../source_triangle/train_calibration/README.md) to check these values.

That held control excludes using the three corrected spans as an exact additive radial ruler with these stationary clock assumptions. It leaves the proper circumference, proper separation and resting-clock comparison in the proposed annulus test open. A physical source-to-pull result needs these readings on one preparation plus the source-energy and entropy-balance premises. OW-19 additionally needs the same measured source to predict galactic motion and lensing.

Run `python3 -ISB check.py` here for the geometric controls and native journal comparison. Run `lake env lean <path-to-Annulus.lean>` from the repository Lean environment.
