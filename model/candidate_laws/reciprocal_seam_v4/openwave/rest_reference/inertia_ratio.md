# A recoil ratio that survives a common change of ruler

**The two compact signals move farther apart in their current ratio than their zero-kick inertias allow for a common free mass law.** This happens on each field separately. It survives unequal masses, independent constant phase offsets and a nonlinear common momentum assignment. It does not identify either signal with a physical lepton.

[Rates and intervals](inertia_ratio.json) · [Decoder and spatial replay](inertia_ratio.py) · [Tests](test_inertia_ratio.py) · [Earlier equal-mass test](../row_02/charged_pair/README.md#predictions-that-can-fail)

## 2a · Same holders and inventory

Use the [charged opening](../row_02/charged_pair/emission.md) on 200 holders, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies wiring and priorities. The following are simulated comparisons with supplied preparations and calibrated coherent controls.

Keep one lower and one upper, the same exterior, electric writes and five continuing counts including waits per sweep. Use each field separately. At cell phase π+k the [two isolated lines](../row_02/charged_pair/exchange.md#which-two-lines-occur-between-detector-settings) on the repeated interior have opposite curvatures at zero kick. Denote them by − and + in order of increasing frequency. Both carry the **same** charge. The opening at 4926–4927 populates both. To resolve their currents use the separate five-cell [mode preparations](../row_02/charged_pair/README.md#two-terminal-measurements), with alignment outside the released interval.

* On fresh copies at counts 0 and 5 measure the probability of the lower at or to the right of 4925. Its change times five is the signed current J. All launches count. The factor removes the central cell weight.
* In the same [records](../row_02/charged_pair/weigh.json), compare the upper at 4927 versus 214 when the lower is at 4926 by the two coherent signs at each stop. Take minus the phase change of their complex contrast. Subtract the two line readings to cancel the reference, giving the split G.
* At each tested kick the new replay checks the charge rates and independently compares cells 4926–4927 and 4925–4922 after one sweep. Translate both labels by two positions, retaining the electric writes. The [difference and quadrature ports](../row_02/charged_pair/dispersion.py) have all-attempt probabilities (1+cos k)/5 and (1+sin k)/5. Both central cells have complete predecessors. With the error below each reconstructed pitch interval contains the programmed value and has width below 1.1 × 10⁻⁸ radians. The common launch phase is supplied. Approximate agreement alone would require a regularity bound to transfer between slightly different pitches.

## 2b · What can be weighed

For angular frequency Ω write I=1/Ω″(0). The signed inverse curvatures are in sweeps per squared cell. A common smooth change of momentum with nonzero slope at rest multiplies the two inverse curvatures by the same squared derivative because Ω′(0)=0. A common clock or energy conversion also cancels. The [certified curvature intervals](../row_02/charged_pair/exchange.md#weighing-at-zero-velocity) give the ratio r₀=I₊/|I₋|. Independently the [isolated lower reading](../row_02/charged_pair/dispersion.json), with the upper still present but distant, gives I₊/I_distant between .52870 and .52872 at f=−1 and .54812 and .54813 at f=0. Moving the upper close and selecting that line changes the inertia even at fixed inventory.

Use r = |J₋/J₊| at each moving appointment. The common current scale cancels.

| Field | r₀ | r at ±.004 | r at ±.008 |
|---|---:|---:|---:|
| −1 | 1.0008170–1.0008223 | 1.0008295–1.0008313 | 1.0008613–1.0008623 |
| 0 | 1.0238295–1.0238354 | 1.0238874–1.0238930 | 1.0240626–1.0240654 |

Test Ω±(k)=B± ± M± F(h(k)/M±²), with independent constant zeros B±, positive M±, shared squared momentum h ≥ 0 including speed units, h(0)=h′(0)=0, h″(0)>0. Require F′ positive and nonincreasing on the sampled range from rest. This includes both square roots and quadratic kinetics. On these translation lines the current equals Ω′. Differentiation forces

    r₀ = M₊/M₋ > 1,
    r(k) = r₀ F′(h/M₋²) / F′(h/M₊²) ≤ r₀.

Both fields violate the bound. Constant aliases of either stationary frequency cancel. A convex kinetic function gives a control that can bend the other way. Different effective momentum, branch-dependent velocity gains or momentum-dependent offsets are outside this comparison.

**Two moving appointments suffice for the square root.** This second test needs no zero-kick extrapolation. With F(z)=√(1+z) write E±=√(M±²+h). Then r=E₊/E₋ and G=B₊−B₋+E₊+E₋. Once r>1, a larger G forces a smaller r. From .004 to .008 the split instead rises from about .02319 to .02400 radians at −1 and from .06752 to .06779 at 0, while **r rises**. Both reverse launches give the same result. The local split is unambiguous since each line changes by at most .004 radians between these appointments by the unit derivative norm.

## Resolution and limits

Allow 10⁻⁹ per port as in the [clock reader](../row_02/charged_pair/meter.py). The [spectral check](../row_02/charged_pair/test_spectrum.py) at each tested node bounds the trial residual by 10⁻¹⁰, with chord distance to the other spectrum above .022. After phase alignment the trial vector is within 10⁻⁸ of its exact line. The current is a difference of two occupancy projections transported to the input, of norm at most one. Add 2 × 10⁻⁸ to the current allowance. For the phase, one sweep differs from the exact line multiplier acting on the trial by at most twice the residual. Each initial complex contrast exceeds .014, so add 10⁻⁷ radians conservatively to each split. These are ideal numerical sensitivity requirements. The line and derivative implications assume the specified repeating interior. No metrological time standard, physical rest zero or escaping free species follows from the finite terminal comparisons.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -W error -m "$p.rest_reference.inertia_ratio"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.rest_reference.test_inertia_ratio" "$p.row_02.charged_pair.test_spectrum"
~~~
