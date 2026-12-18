# Is there a rest gap in the recorded waves?

**2a · Receiver 0 and the final receiver.** On eight Reserve histories the lowest nine angular rate components admit a useful conditional prediction by a round scalar model. The 80-home histories choose **zero extra gap** on the tested grid. The 320-home histories do not separate zero from several small positive gaps. This is an experiment on one proposed scalar. No localized particle or additional species is identified.

[Reader](spectrum.py) · [All trials](spectrum.json) · [Forecast tests](test_spectrum.py) · [Preparation and order of questions](PLAN.md)

## Inputs

Each receiver reconstructs the same active rates, load transfers and clock decisions from the packets through settlement. Use all 295 active writes. No impulse, paired run or hidden trajectory enters. The coarser and finer ensembles have four trials each. Each trial starts a fresh predictor. The corner areas, spatial modes, opening calibration, strength and noise model are supplied. We do not assume these angles were measured ranges. The clocks of different homes need no common zero.

Let B contain the first nine orthonormal eigenvectors of the unmodulated pinned screen operator, in increasing order. Predict the next vector of rates projected onto the first 1, 4 or 9 columns. These complete groups end at ℓ = 0, 1, 2. They overlap. Compare at each step with the exact [Reserve rate predictor](read.py) using its conditional mean and covariance projected onto the same group. Integrate out the position readings. The rates available before the next report give the share pattern and its area-weighted mean d. The measured transfers supply the projected impulse. Conditioning on the repair path preserves the meter and recoil noise laws because the comparison difference which decides a split cancels the common field.

## Wave forecast

In each scalar direction take the response of a conformally coupled free field on a round two-sphere with an optional extra gap μ. Relative to the fixed reference speed √(3/2), let

    ω² = (3/2)(ℓ+1/2)²/R² + μ²,     Δ = h d.

The uniform frequency at zero extra gap is positive on a finite sphere. The model uses the mean share inferred from the earlier records as its clock conversion. At both position strokes add −ω tan(ωΔ/2) times the position to the momentum. Between them add the momentum times sin(ωΔ)/ω to the position. The resulting coherent step has diagonal entries cos(ωΔ) and the exact sine off-diagonals of one oscillator. This split also specifies when the recorded kick and the intermediate rate read occur. Keep the original detector noise and recoil per write. These are declared instrument conventions. Each rate is scored before it updates the filter. A separate finite-wave comparison keeps the screen frequencies and its original three-stroke motion with the mean share. The frozen control retains impulses and noise with no coherent motion.

The observations test a conditional 2+1 description for this readout only. Previous high angular readings can influence the next clock conversion. This is a sequence of conditional densities with predictable covariates. It is not an autonomous marginal law for the low harmonics, a claim about every quantum measurement, or an independent reconstruction of the two bulk channels. Frequencies are in inverse units of the optical evolution parameter. Assigning seconds per journal version would supply a calibration, and cannot by itself turn μ into a rest mass.

## Realized scores

Each cell gives the exact finite law's log predictive density minus the competing density, in nats. Positive values favour Reserve. The last three comparisons use all nine directions. The table uses complete histories. Individual signs can reverse. Second-half values in the file continue the filters without resetting or tuning.

| Homes | Round, 1 | Round, 4 | Round, 9 | Finite mean, 9 | Round with fixed time, 9 | Frozen, 9 |
|---|---:|---:|---:|---:|---:|---:|
| 80 | 0.028 | −0.011 | 0.149 | 0.344 | 23.983 | 427.145 |
| 320 | 0.039 | 0.087 | 0.773 | 0.176 | 36.886 | 1,238.576 |

The corresponding held nine-direction round comparisons were −0.064 and 0.382 nats. Similar likelihoods on the realized histories do not bound probability distance for all events. The time-dependent finite mean remains competitive.

## A size transfer

On the four-direction comparison only, maximize the full 80-home score over μ from 0 to 1 in steps of 0.025. The selected zero predicts no change on the second size. A retrospective search at 320 homes prefers 0.025 over zero by only 0.0415 nats. Values 0.10 and 0.125 lose 2.778 and 6.306 nats against zero there.

For scale, a likelihood ratio of twenty against a **specified** grid value has a finite conditional bound under the idealized candidate model. The product of the zero-gap predictive densities divided by the specified candidate densities has conditional mean one under that candidate, since each numerator integrates to one given the previous records and exogenous load path. Markov's inequality gives probability at most 1/20 of reaching that ratio at the final comparison. Inverting this check on the 320-home trials retains 0 through 0.10 on the grid. This diagnostic was added after inspecting scores. It relies on the full predictive conditional and independent preparations. It provides neither an interval between grid points nor a model-free exclusion. It does not apply to a different dispersion, an interacting bound state, a second field or a detector with different calibration.
