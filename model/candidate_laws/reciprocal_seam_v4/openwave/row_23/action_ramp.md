# Can a common ramp assign the first charged line?

**Yes, conditional on using the continuous sweep generator. Its minimum has the highest average active price among all 66 sweep modes.** A single electric pulse raises the assigned phase by .27457 radians per sweep and lowers the recorded sum of active prices by .04740. This prevents using one as the calibration of the other.

[Calculation](action_ramp.py) · [Results](action_ramp.json) · [Interval verification and pulse checks](test_action_ramp.py) · [Earlier isolated-fragment ramp](../row_15/fragment_flow.md)

## 2a · A comparison at the registered setting

Use the same [two charged lowers](action_gaps.md) on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on the complete calibrated guide. Each holder records two continuing counts per A then B sweep including waits. The sharp placements, compensated exterior, pulses and preparations of individual stationary rays are supplied.

A sweep mode i has multiplier exp(−iωᵢ). Index the levels from zero by increasing ωᵢ in [0,2π). Consider two prices in radians per sweep.

* **Integrated phase.** In the calculation scale both generators by d, continuously from zero to one. Use the Hermitian logarithm K(d) starting at zero for which exp(−iK)=exp(−idH_B)exp(−idH_A). This fixes the branch as proved below. Along a simple branch the phase derivative is the sum of the two active expectations. Integrating follows the changing mode. No fractional visit is measured.
* **Active price.** At the actual release, measure the electric squares and active odd signs at the two visits on fresh copies. Sum their calibrated means. At a stationary ray this is the endpoint derivative of its phase. After a pulse average over the [same finite random wait](charged_edge.md#first-lines-and-a-held-response) before scoring. Every term is measured on the full trial population.

The integrated phase adds one turn on indices 0, 1, 2 only. Its minimum is level 3. The active price selects level 1. At 3031–3030 ask if E₅ is nonzero. In separate trials apply the [nine-unit circulation](charged_edge.md#2a--the-two-readings) through this link during A and close it before B. Either sign gives the same comparisons.

| Supplied mode | Pr(E₅ ≠ 0) | Integrated phase | Active price | Phase change | Price change |
|---|---:|---:|---:|---:|---:|
| 3 | .214504 | .730736 | 6.694332 | +.274566 | −.047397 |
| 1 | .001508 | 6.728884 | .549251 | −.001574 | +.000732 |

The phase changes use the calibrated spectral assignment. For the sign on mode 3 just the nonzero frequency p suffices. Reflection makes the two signs of E₅ equiprobable. The pulse exp(±iX/2), X=E₅/3, therefore transfers a fraction

    ℓ = 1 − [1 + (cos(.5)−1)p]²

out of the incoming mode. Even with absolute p error .001 around the table, ℓ>.05. Every other mode has phase at least .333 higher and active price at least .232 lower. Thus the mean phase rises by more than .0166 and the randomized active price falls by more than .0115. The finite wait leaves less than 10⁻²² error in the price, by the [off-diagonal bound](action_gaps.md#which-threshold-interpretation-fails) and Cauchy–Schwarz. Absolute error below .005 in each of the two measured price sums suffices for this sign under exact launch and pulse calibration. Omitting the pulse leaves both unchanged.

## Where the first lines move

From level 3 the next two levels are 4 with even parity and 5 with odd parity. Level 3 is even. The [two loop profiles](charged_edge.md) therefore predict first positive phase gaps **.33399980 even** and **.33713697 odd**. Both matrix elements are nonzero. In the undriven uniform sharp return C, the isolated weights are respectively 7.28×10⁻¹² and 5.87×10⁻⁹. The finite windows centred at the rounded gaps reproduce these magnitudes within two parts per million. Every competing gap is farther than .0004, making leakage less than 10⁻¹⁹. Resolving the weaker line would require absolute error below 3.6×10⁻¹². No achieved sensitivity is assumed. The much smaller first lines of the entire mixture are transitions between excited levels under this assignment.

## 1 · Why the phase branch is fixed under the extra premise

The positive generator of motion in d is unitarily conjugate to H_A+H_B, by differentiating the product. Each term has norm below 4.1 since at most two disjoint odd answers are possible and all eleven cut squares are at most nine. Every lifted phase has slope between 0 and 8.2, also at crossings by compression to the eigenspace. The spread grows by at most 8.2 times the absolute parameter change in either direction.

At 35 centres the [checker](action_ramp.py) chooses representatives with sum d tr(H_A+H_B) and width strictly below 2π. A centre of remaining width margin m covers a radius m/8.2 by the slope bound. Adjacent intervals overlap. On overlap the traces stay equal by the determinant, since the possible discrepancy is an integer number of turns. Two lifts of width below one turn and the same trace must coincide. Both are scalar on each degenerate eigenspace, and moving distinct phases by opposite turns would violate the width condition. This constructs a continuous logarithm from zero. Any other continuous logarithm from zero agrees locally wherever it agrees at a point, since nearby spectra stay on a common open cut. Hence it agrees throughout.

**Numerical certificate.** The mesh concentrates near d=.9538919544 where the width margin is only 1.476×10⁻⁷. For each nonzero centre complex interval arithmetic verifies the proposed basis V and phase diagonal Z. The entries of V†V−I and FV−VZ are below 10⁻¹² in magnitude, giving operator norms below 6.6×10⁻¹¹. Replacing V by its unitary polar factor costs below 7×10⁻¹¹, so the short unitary rotation from the proposed sweep to the exact one moves angles by less than 10⁻⁹. The trace sum error before this rotation is below 10⁻⁹. The determinant then certifies equality on this cut. Deducting 2×10⁻⁹ from each sampled margin leaves more than 1.4×10⁻⁷ and preserves the overlap tests.

At d=1 all trial multipliers are separated by more than .00086. The individual column residual below √66×10⁻¹² then bounds each ray error up to phase by 2×10⁻⁸. The checked active-price ordering margins exceed .233 at the top and .646 at the bottom. The observed loop matrix elements exceed .00002 in magnitude before this allowance.

**Limit.** One continuously scaled family determines this assignment without fitting the line readings. The supplied ramp and the preparation of its minimum do not establish a physical energy standard. No switch reservoir or thermal ordering of the modes was measured. The whole experiment keeps two lowers, so it cannot identify a charged production threshold or a running electromagnetic strength.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.action_ramp"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_ramp"
~~~
