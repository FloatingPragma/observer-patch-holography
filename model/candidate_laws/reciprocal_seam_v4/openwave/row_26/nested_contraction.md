# From two measured entropy gains to a contraction test

**Both nested registers gain entropy at 1% mixing.** At the stated resolution the three-holder gain exceeds .000776 nats and the five-holder gain exceeds .004590 nats. These are finite changes of specified outcome registers. The [finite radius argument](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean) then needs a physical identification of the regions and bounds on the area and radial calibrations. The [checked extension](NestedContraction.lean) gives a quantitative lower bound on volume lost at fixed proper radius once those inputs are available.

**[A shorter route to the exterior](outer_ceiling.md)** uses just the outer register with a one-sided entropy ceiling, plus the required source and propagation premises. It also tests an independent candidate for measuring the outer area.

[Simulation](nested_contraction.py) · [Registered readings](nested_contraction.json) · [Independent checks](test_nested_contraction.py) · [Paper, area and volume](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1058-L1128)

## 2a · The two observer comparisons

Use the [live Level 4 bridges](shared_relays.md) on 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are supplied simulated preparations on the archived contacts. Mix the [stationary reference](overlap_reference.md) with the comparison giving uniform triples in fraction t. Discard the choice of draw. Use separate copies for each instrument and count every outcome.

* **Inside**, 290, 481 and 483 measure the [three branch probabilities](live_source.md). For these mixtures the resolved outcomes are uniform within branches of ranks 10, 8 and 8.
* **Outside**, 481 compares its own colour at release and at [nine delays](single_history.md). The supplied stationary and colour symmetry calibration recovers the probabilities on ten lines of the five-holder experiment. Count eight checks the calibration separately. Use the [line ranks](history_entropy.md) to resolve all 192 outcomes. The code obtains those ranks from the reference probabilities and its modular costs, checks the known multiplicities and verifies each entropy against an independent direct calculation.

These are entropies of the specified complete registers reconstructed under the stated symmetries. For branch weights p and ranks d the reading is H = −Σ p log(p/d). The raw colour match frequencies are the input to an inference. Their binary entropies would give different numbers.

| Change in t | Three holders, nats | Five holders, nats |
|---|---:|---:|
| 0 to .01 | +.00091701 | +.00525801 |
| 0 to .50 | +.03392137 | +.09436959 |
| 0 to 1 | +.04494381 | +.03035326 |
| .50 to 1 | +.01102243 | −.06401633 |

The last row is a control against assigning the same monotone area response to every nested boundary. The full entropy has its maximum near t = .50275. Its derivative changes sign there and its second derivative is −Σ (dp/dt)²/p < 0. The inner entropy continues up to its uniform maximum. This also shows why extrapolating the [first derivative](history_entropy.md) to large changes fails.

Allow absolute error ε = .00001 per measured frequency with the calibration fixed. For p = yW with input vector y, remove the exact normalization row of W in the error calculation. Put bⱼ = ε Σᵢ |Wᵢⱼ|. An error allowance is

    ε ‖W (1 + log(p/d))‖₁ + Σⱼ bⱼ² / (2(pⱼ−bⱼ)).

All denominators are positive. The second term bounds the Hessian remainder. Use the identity for directly measured branches. The two endpoint errors add. The weak change gives [.00077699,.00105703] and [.00459071,.00592531] respectively. The conditional entropy increment for adding both ends is therefore in [.00353368,.00514832]. The endpoint pair alone need not have that entropy change. The numerical inversion uses floating point with a rounding allowance. Tests also check all 512 extreme perturbations of the delayed frequencies at each preparation. This is a resolution requirement, with no finite trial count inferred.

## 2b · Which implication could these readings close?

Use two **cumulative** registers as candidates for nested ball entropies at the same event in a shared rest frame. The [area interval theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L258-L278) applies if the observers establish matched proper volumes and independent balance residuals. It needs a common positive η. Let aᵢ and bᵢ be the reference and sourced areas at the two boundaries. Let Eᵢ bound the combined residuals including finite-amplitude corrections. At 1% the following would hold for the two lower endpoints Lᵢ above.

    η(aᵢ − bᵢ) ≥ Lᵢ − Eᵢ.

In particular, unchanged area would require at least one preparation's absolute residual to reach .000388495 nats inside or .002295355 nats outside, respectively. The [saturated ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) implies first-order stationarity on the specified path. Finite error bounds still have to come from the law or the comparison.

For adjacent increments wᵢ of matched proper volume, bound the combined discrepancy between the proper radius change and Σ wᵢ(1/bᵢ−1/aᵢ) below by −εᵣ. This includes the error of using boundary samples in place of shell averages. A separate term for the interior is needed if the survey starts away from the centre. One signed bound suffices. Determine it from a separate calibration or geometry theorem, without fitting the radius change under test. Form

    Δ = −εᵣ + Σ wᵢ (Lᵢ − Eᵢ)/(η aᵢ bᵢ).

If Δ > 0 the matched sourced radius r₁ exceeds the reference radius r₀ by at least Δ. If the sourced volume grows by at least A_min per unit proper radius across that gap, with A_min > 0, the [Lean proof](NestedContraction.lean) gives

    V₀(r₀) − V₁(r₀) ≥ A_min Δ > 0.

The proof repeats the finite shell algebra and adds the inversion. Geometric matching, a calibrated area response, the radial error and the area floor remain hypotheses. A record can discharge them by an independently verified implication. The [other placement test](lens_energy.md) already excludes counting shared contacts as volume for its specified three-ball interpretation. The inner and outer registers here have yet to be identified with physical balls. Even a positive fixed-radius contraction would still need the [link to ordinary stress, exterior attraction and light](../GRAVITY.md). No row changes standing.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.nested_contraction"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_nested_contraction"
~~~
