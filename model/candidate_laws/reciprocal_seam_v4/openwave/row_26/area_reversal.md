# Which boundary response would stationarity require?

**A boundary read only from the signed arrival signals fails even a one-sided entropy bound at fixed proper volume.** Under the stronger stationarity premise, adding face 128 must reverse the sign of the area contrast between two launches. The prediction is conditional. Neither proper area nor proper volume has been measured on these caps.

**2a to 2b.** The local entropy reading supplies a premise for a geometric prediction. [A second test](two_ceilings.md) allows an entire family of candidate equilibrium preparations at equal mean energy.

[Integer bounds](area_reversal.json) · [Replay](area_reversal.py) · [Tests](test_area_reversal.py) · [Gravity premises G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L292)

## A ceiling on the actual launches

Use the [three cap registers](compact_action.md) on observer 0's Level 3 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are prepared field comparisons. With probability t, the holders on 84–87 and 121–126 each deliver a unit flux dipole. The signs agree (+) or oppose (−), with a hidden fair overall sign. Otherwise use the c5 blank. The entropy derivative s is measured at launch by the calibrated joint register, including total flux. Compare separate copies for different readouts. The archive supplies the wiring.

For each cap separately suppose the path is admitted at **its own fixed proper volume**, with no omitted entropy term, and S(t)+ηA(t) is bounded above by its value at zero. This assumes saturation at the blank and an independently calibrated η>0. Subtract the value at zero, divide by t>0 and take the right limit. Writing a=ηA′ gives **a ≤ −s**. The bounds below include .000110 per input slope from the vacuum calculation.

| Faces | Upper bound on a₊ | Upper bound on a₋ | Required a₊−a₋ under stationarity |
|---:|---:|---:|---:|
| 8 | −6.365588 | −6.305206 | −.068602 to −.052162 |
| 12 | −6.935943 | −6.846446 | −.097717 to −.081277 |
| 13 | −9.094994 | −9.188011 | +.084797 to +.101237 |

The last column **adds** |s+a| ≤ .004 nats per unit variation on each arm. Subtract the slopes and allow twice (.004+.000110), as in [two_stock_area_interval](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L255-L278). A shared derivative at 13 faces costs at least .0463985 on one arm. The .004 is a test budget, not an established error of a geometry. The one-sided inequalities alone allow both a values to equal −10. They cannot force the reversal.

## How to test the stronger premise

Negative admixture probabilities are unavailable. A [saturated ceiling gives equality](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L54) on differentiable **two-sided** fixed-volume paths. The field comparison can supply the entropy side of such paths independently of a geometric interpretation.

For each sign separately use the [Gaussian transformation](cap_mix.md#why-one-physical-transformation-covers-both-signs) on the full vacuum. Let M read the 13-face cap in normalized coordinates, Ω the canonical matrix, d the cap displacement. Choose p,b satisfying MΩp=d, MΩb=0 and Mb=d. The strict cap uncertainty bound in the [modular integral check](compact_action.md#check-the-nearly-pure-oscillators) gives full row rank of the stacked M and MΩ by taking the real representation of the positive uncertainty matrix. This guarantees the solutions. For H=pbᵀ+bpᵀ the derivative of exp(tΩH) at zero gives

    M Ω H = d bᵀ,      M (ΩH + (ΩH)ᵀ) Mᵀ / 2 = d dᵀ.

Thus the covariance derivative, and hence the entropy derivative, matches the dipole mixture on every nested register. The test realizes both signs of t at ±10⁻⁸ using the exact covariance parametrization and independently differences the entropies. This supplied transformation can change the exterior. The table's stationarity test applies to these new paths if **they** preserve proper volume and satisfy the ceiling. Transferring the area prediction back to the original launches needs a separate identification of their area derivatives.

## A control that fails

On the [four-clock trains](../row_27/direct_marks.md) the signed mean responses and first bins stay fixed. The balanced signs cancel the common input in the linear field evolution. This remains true for the Gaussian controls. Observer 73's excess raw flux square at count 23 differs by more than .17 between the original launches, so the source is detectable on the same apparatus. Any area rule using only those signed means and bins with fixed calibration has a=0. This contradicts the first two columns under the stated hypotheses. It leaves independent rulers, volume changes and omitted terms open. The [conserved current](crossing_action.md) and these entropy comparisons do not on their own establish gravity or its absence.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.area_reversal"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_area_reversal"
~~~
