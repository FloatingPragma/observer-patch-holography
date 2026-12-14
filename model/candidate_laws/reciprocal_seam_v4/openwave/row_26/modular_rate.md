# Does the whole modular reading run the observers' clock?

**The [ordered local modular steps](pair_clock.md) reproduce the records.** Replacing all those steps by one exponential of the whole five-holder reference fails on the tested phase interval. At counts zero and two the sign correlation is .482058. Making the five-holder modular operator generate one sweep with phase spread at most one turn requires a correlation above .75067. Even two turns require more than .55499.

[Interval calculation](modular_rate.py) · [Receipt](modular_rate.json) · [Full colour replay](test_modular_rate.py) · [Source action](../../research/observer_clock/ACTION.md)

## 2a · Compare two experiments on the same reference

Use the [Level 4 contacts](shared_relays.md) 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on the [supplied stationary reference](overlap_reference.md). The five observers count their continuing records from aligned release. Keep all four exchanges live.

* On separate copies 291 and 480 use the [signed transmissions](boundary_signals.md) to recover the ten line probabilities pᵢ. At fixed calibration the largest inverse column sum over the nine varying readings is below 50. Each signed contrast uses two hit rates. Allowing 10⁻⁷ per hit rate and rounding gives .000011 absolute error per line. Use Kᵢ = −log(pᵢ/dᵢ) for the reference modular price per resolved outcome of multiplicity dᵢ.
* On fresh copies 481 and 483 record their [exchange sign](cost_history.md) before A and again after AB, one sweep. Each measurement preserves the entire even or odd subspace. Retain both signs and all mismatches. The product mean is C = 1 − 2(p − o₄ + e₄) = .48205755, where p is the first odd rate and o₄,e₄ are the two joint rates for a second odd. Absolute error 10⁻⁶ per rate costs at most .000006 in C before rounding.

## Why changing units is insufficient on this range

Suppose exp(−itK) advances this sign experiment by two records. Allow a common phase, either sign of t and a separate phase origin in each permutation sector. In the [ten binary words](branch_bounds.md) write S for the swap at 481–483 in the calibrated sweep basis. Summing the four joint outcomes with their product signs gives the symmetrized correlation. In detail the signed first projections send the reference ρ to (Sρ+ρS)/2. The swap preserves each sector, so the multiplet factors cancel and the prediction is

    C(t) = Σᵢⱼ pᵢ |Sᵢⱼ|² cos(t(Kᵢ−Kⱼ)).

Each row of squared elements sums to one. Bound the loss 1−C using the larger ratio r of the two per-outcome probabilities, including their error endpoints. Since 2 sinh(x/2) ≥ x for x ≥ 0, the squared phase difference is at most z = t²(r−1)²/r. The loss in the cosine is bounded above by

    min(2, z/2 − z²/24 + z³/720).

The polynomial is increasing for nonnegative z. The bound follows by integrating 1−cos x ≥ 0 six times from zero. The certified line vectors give squared swap entries up to 2 × 10⁻¹⁰ by varying one projector at a time. The receipt sums upper losses by rational arithmetic. The per-outcome ratio of lines 6 and 4 exceeds 45, hence the full range of K exceeds 3.8. One turn of total phase spread of tK requires |t| < 1.66, two require |t| < 3.31. These widths refer to tK before any sector offsets. Throughout **|t| ≤ 3.9** the predicted correlation exceeds .49026. The test includes the one-turn action budget given by adding four local exchange widths of π/2, if that budget is imposed on tK.

**Controls.** Using the actual sweep phases reproduces the correlation. Large extra windings matter. At the nominal calibration a conversion between 11.867 and 11.869 matches the first correlation by continuity. At four counts this interval predicts less than .238 against .38414 from the sweep. The centre gives less than .23 and the slope is bounded by twice the price range, below eight. This checks that one branch only.

## 2b · Scope for the gravity argument

The test excludes a short direct conversion of this whole modular flow into the observed material sweep. The [regional stress premise](nested_stress.md) concerns a first variation at matched proper volume. It does not require that the full finite modular flow equal the observers' ordinary time evolution. Regional weights, a different stress observable, additional work terms and unrestricted windings remain separate questions. There is no conversion to proper seconds here.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.modular_rate"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_modular_rate"
~~~
