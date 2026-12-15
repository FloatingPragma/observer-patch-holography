# Three scores on the same deadline trials

**Two local entropy signs and three comparisons suffice to force an inverse-square change throughout a stationary shell.** One of the scores can be read twice, inside and outside Middle. This version needs no clock transfer to the sampling homes. Neither version assumes a gravitational equation in the empty shell.

[Release score](mark_geometry.md#one-optical-test-even-when-the-cone-changes) · [Proper volume score](mark_volume.md) · [Independent checks](test_mark_profile.py) · [Finite split proof](MarkProfile.lean) · [Source](six_marks.md) · [Held ray](../row_27/cone_ray.md)

## 2a · One further score, no further interventions

Keep the same [Middle experiment](mark_geometry.md#one-optical-test-even-when-the-cone-changes), anchors u=1/4, w=3/8, v=1/2 and unit de Sitter reference. C estimates E from the two-pair agreements and blank chance in the supplied scalar calibration. D's [velocity correlations](compact_current.md) independently predict E. Set T=E/(4η) with η fixed **before** flight. No reply in this survey sets the strength.

Use the same draw of blank radar address r, with density ρ and total weight Z₀ including the endpoint atoms. Keep the deadline bit Y with ℓ=λΔ. Give zero to either rim atom and to addresses outside the current window, retaining all attempts. Otherwise report

    Z₀ [1+Y/(c₀ℓ²)] / (2r q ρ),       h=q²=1−r²,       c₀=h/(4r²).

Take the short-deadline limit of the mean before its right derivative in pulse strength. Call the derivative P. Let Pᵢ and Pₒ use only draws below and above w respectively, **still dividing by all trials**.

Assume smooth stationary spherical geometry −N² dt²+dR²/F+R²dΩ² during the [empty window](../row_27/pulse_window.md), physical radial ranging and short reciprocal echoes. Write x for signed radar range from Middle, dx=dR/(N√F), with N(w)=q(w). At each address the limiting mean of Y/(c₀ℓ²) is g=(Nr/(qR))². Since dx=dr/h, the [spatial integral](spatial_band.md) is

    ∫ (N/R) dx = ∫ √g dr/(rq) = ∫ᵤᵛ dR/(R√F).

All address integrals use the moving limits. The score replaces √g by (1+g)/2. The gap (√g−1)²/2 and its derivative vanish at the blank, including at both endpoints. Thus, for m=−r δF/2 at fixed areal radius and p=1/(r²q³),

    P = ∫ p m dr,       Pᵢ = ∫ᵤʷ p m dr,       Pₒ = ∫ʷᵛ p m dr.

The split requires Middle to remain at its identified areal radius. No estimate of a square root of a rare frequency enters. In particular a single response at one named address cannot replace the address lottery.

## 2b · From averages to the profile

Denote by B the [volume score slope](mark_volume.md) and by G the [release score slope](mark_geometry.md#one-optical-test-even-when-the-cone-changes). Use geodesic rest release of the same geometry, D=−r² times the acceleration change and d=1/[r²(1−2r²)³ᐟ²]. Then

    B = δV/(4π) = ∫ r³p m dr,           G = ∫ d D dr.

Divide each slope by its own weight integral to get the means P̄, B̄, Ḡ, P̄ᵢ and P̄ₒ. The following alternatives each use three inequalities.

* **With relative clock calibration** test P̄ ≥ T, B̄ ≤ T, Ḡ ≤ T.
* **With the calibrated middle split** test P̄ᵢ ≥ T, P̄ₒ ≤ T, Ḡ ≤ T. B becomes an independent prediction. A common clock gain during the two local intervals cancels in Y. Middle's time unit and radar correspondence still matter.

The two other premises are the [rest and boosted local bounds](three_rims.md#2b--the-implication) throughout this same band. On the empty collar the limiting right slopes of entropy plus η times area at fixed proper volume, divided by 4π times ball radius to the fourth power over 15, must obey

    b₀=−2η m′/r² ≤ 0,
    bᵤ=−2η [(1+a²)m′/r² + a²(D−m)/r³] ≤ 0

for one radial frame U=√(1+a²)e₀+a eᵣ with a≠0. These require the [small-ball estimates](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L135-L148), vanishing leading matter term with consistent subtraction and controlled physical areas. An attained right-sided ceiling on those regions would give the signs. The signed launch and the [thermal tangent](pulse_curve.md) do not establish such a ceiling.

**Proof.** The rest sign makes m nondecreasing. Then P̄ ≤ B̄, strictly unless m is constant, by integrating (r³−y³)(m(r)−m(y))p(r)p(y) over the square. Alternatively P̄ᵢ ≤ m(w) ≤ P̄ₒ, with equality throughout only at constant m. Thus m=T. The moving sign gives D≥T. The strictly positive weight in G forces D=T everywhere. With uncertain means, the split inequalities relaxed by ε still bound |m(w)−T| by ε, without pointwise control of D.

[Lean](MarkProfile.lean) checks the split implication on a finite covered set with positive weights, cross-band ordering and a difference operator that annihilates constants. The continuum argument above needs coverage and regularity on the whole band. [The restriction on a sharp inter-rim return](deadline_floor.md) uses a different order of limits from these same-rim tests.

This proves the [difference of the enclosing balances](shell_readout.md), with B=T Δ(1/q). Absolute stationarity still requires a reference balance. The geodesic equation gives n=δ log N=T[C(w)−C(r)], C=1/(rh), since n(w)=0 and D=r²h n′+2r²m/h. So the full first variation matches F=h−2tT/r, N=q(w)√(F/F(w)). The [full gate profile](gate_ratio.md) follows from these averages under the stated hypotheses. The other gate settings, and the [held flight](../row_27/cone_ray.md) from Middle at launch sine 1/3 to the array at Outer, are now predictions.

| Limiting pulse | ηP | ηB | ηG | η times bend change | η times excess return change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wide | 8.73463 | .432829 | 11.38707 | 1.41180 | .133113 |
| Narrow | 17.46926 | .865657 | 22.77413 | 2.82361 | .266226 |

The bend adds landing azimuth to incidence minus launch angle. Middle subtracts the radial round trip and corrects both turnarounds. These are conditional slopes in horizon units. The checks also use each **finite** sign estimate to reproduce its own two gate and held-ray forecasts. None of those forecasts is an observed gravitational signal.

## Controls

The tests integrate actual finite angular deadlines in a de Sitter family of curvature κ=1+t. With N=A√(1−κR²), the optical hyperbolic chord gives hit probability (1−κR²)sinh²(A√κ ℓ/2)/(κR²). All four scores converge to the values for m=r³/2 and D=−r³. Freezing the window fails each test.

Both signs matter for this inference even if all the averages match exactly. Write brackets for the d-weighted mean. With m=T take D=T+r−⟨r⟩. This violates the boosted sign. Conversely take any nonzero cubic or lower polynomial f annihilated by the two split spatial integrals and the volume integral. Three linear constraints in four dimensions suffice. Choose its sign so c=⟨f−2rf′⟩≤0. Set m=T+f and D=m−2rf′−c. This passes the boost at a=1 and every mean, but m cannot be monotone. Both are realizable metric tangents by integrating the displayed equation for n. These controls are synthetic. The calibrated contacts, independent area coefficient and local signs on the v4 source remain open.
