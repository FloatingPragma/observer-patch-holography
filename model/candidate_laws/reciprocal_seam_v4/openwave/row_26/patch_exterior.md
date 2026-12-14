# Can the outside holder predict the entropy balance?

**One outside holder can predict the required weight from two local histories on this preparation.** On the [stationary three-colour reference](patch_charge.md) the weight cancels the entropy derivative of the inside pair. A preparation with identical pair readings fails. A literal count of possible exterior labels cannot give the required ratio.

[Calculation](patch_exterior.py) · [Predictions](patch_exterior.json) · [Independent exact traces](test_patch_exterior.py) · [Earlier completion experiment](../consensus/area_action.md#a-separate-test-with-an-outside-holder)

## Keep the pair reading hidden

Use the same Level 1 preparation, support, continuing clock and order as [the charge comparison](patch_charge.md#what-is-measured). The receipt carries the release, wiring and manifest hashes. These simulated follow-ups require a supplied preparation and a local colour detector. At launch and at count four have holder 0 compare its own colour to test the region 16–12. Keep every result. Repeat at count six on a fresh copy. Holder 12 tests the region 0–16 the same way. No measurement at the other two sites enters either estimate. The launch measurement disturbs the test copy. During the interval the observer interacts with the region by ordinary release. This is an exterior **history**, with no assumption of isolation.

Let Rⱼ be the repeat frequency across j visits. Use weights S,L,H uniform inside the three sweep branches of ranks 10,8,8. Allow alternating weight d as a control. Write m = 1−S, p = aL+bH+d with a,b = (1∓1/√7)/2. Then for either outside holder

    4 R₂ = 3 − p,
    80 R₄ = 49 + 30p − 39m − 30d,
    320 R₆ = 181 + 340p − 231m − 240d.

For the projector T onto one colour at that holder and the j-visit propagator U, take the expectation of 3 T U† T U T. The factor three sums the equivalent colours. The [test](test_patch_exterior.py) takes the exact traces on the symmetric, alternating and mixed spaces and a fourth trace weighted by the conserved Q on the mixed space. Its two distinct values there fix the L and H coefficients separately. Common electric phases cancel.

On the admitted support d = 0 the determinant of the R₄,R₆ equations in p,m is 633/2560. They give H = (p−am)/(b−a), L = m−H. Hold R₂ out. Its prediction minus the actual reading is 81d/844 for the four-branch family. A 1% leak gives .0009597 excess. This control requires the same branch and readout assumptions.

## Test a prediction from the exterior

Write w₀ = S/10, w₁ = L/8, w₂ = H/8. A common modular charge per local odd outcome requires the two independently reconstructed values

    ln(w₀/w₁)/(2a),    ln(w₀/w₂)/(2b)

to agree by the [whole-register test](patch_charge.md#a-precise-consistency-test). They use no fitted gain. If they agree their common value is t = ln(w₀/√(w₁w₂)), since a+b = 1. Thus the exterior predicts a relative weight W = √(w₁w₂)/w₀ for odd channels and one for even channels. Its square is the likelihood ratio for one specified low and one high channel versus two specified symmetric channels on independent copies. The formula is an inference from the measured history, conditional on the source model.

Freeze these weights at the reference. For any normalized nine-channel pair distribution u with odd total P, define u* by normalizing those six unit and three W weights. In nats,

    H(u) + P ln W = ln(6+3W) − D(u ∥ u*).

Test saturation on separate copies with no launch readout. Equal probabilities within each sign follow from the preparation symmetry. The held prediction is P = 1/(1+2 exp t). At equality the differential vanishes for **every** normalized variation of that register. Remeasuring and changing W on each perturbed copy would give a different derivative.

| Preparation | Outside R₄ | Outside R₆ | Two inferred gains | Predicted P | Inside P |
|---|---:|---:|---:|---:|---:|
| Selected | .459845 | .453130 | .550073, .550073 | .223876 | .223876 |
| Same pairs | .478270 | .480414 | 1.095953, .493042 | .202022 | .223876 |

Both predict R₂ = .694031. The second already fails the common gain test. Even applying the same geometric mean formula, its residual slope is −.130485 per unit odd probability. Errors of .00001 per exterior rate cost at most .00006, .00024 and .00018 in S,L,H respectively by the linear inverse. Throughout both error boxes S,L,H exceed .51,.22,.19. Hence the error in t is below .0012, using the derivative of log on those intervals. An additional .00001 error in the inside odd probability moves its slope by less than .00006. These are resolution targets.

## Which area premise remains?

All three sharp exterior colours have positive weight beside every pair channel. The only missing ray is entangled across this cut, so no such product is excluded. The raw count gives zero log contrast. The old projection onto its complement gives ln(9/8), short by .43229. More generally **no finite counts can match exactly**. At the positive stationary root s of [the consistency equation](patch_charge.md#a-precise-consistency-test), suppose B = exp s were algebraic. Then Y = B^(1/√7) would solve

    (16a − 8b/B) Y² − 10Y + (16b − 8a/B) = 0.

This would make Y algebraic, contradicting the [Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E). Thus even a ratio of algebraic weights alone cannot give B. Finite accuracy matters. The count ratio 26/15 misses in log by only .0000262. The selected branch mixture itself supplies nonalgebraic probabilities. The law has not selected this mixture by settlement.

The result gives a stationary information bound for a specified register. The [regional hypothesis](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016) and [Lean implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) require the weighted term to measure calibrated proper area on the same fixed-volume family. No area or volume survey enters here. There is no inference of extra gravitational stress, pulse bending or rest mass from these rates alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.patch_exterior"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_patch_exterior"
~~~
