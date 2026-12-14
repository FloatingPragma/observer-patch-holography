# How much can an observer on the boundary infer about the whole region?

**Waiting longer cannot undo a replacement of the sender's colour. A signed phase pulse preserves the missing information.** On the specified five-holder family, every experiment beginning with an unrecorded replacement at either end sees at most eight of ten stationary coordinates, including normalization. Nine signed end-to-end comparisons recover all ten. The same calibration predicts two outcomes withheld from the inversion.

[Replay](boundary_signals.py) · [Calibrations and readings](boundary_signals.json) · [Controls](test_boundary_signals.py) · [Independent port and cost check](../row_27/signed_cost.md)

## 2a · Keep the contacts, change only the launch

Use Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the four [registered bridges](shared_relays.md) 291–290–481–483–480 active with the same exterior. A acts on links 1,3 and B on 2,4. These are prepared simulations with fresh copies at each stop. Each observer counts continuing records from the aligned release. Keep all outcomes.

[The stationary family](history_entropy.md) has common colour rotation symmetry, two-colour-plane support and stationarity after BA. The colours on a sweep line i have a uniform distribution over its dᵢ resolved outcomes. Write p for the ten probabilities on lines. The [independent line check](branch_bounds.md) uses ten binary words.

**Replacement.** Observer 291 inserts a test colour or blank before A and 480 compares the received colour to the chosen ray. Use the [contrast convention](outer_ceiling.md). This operation discards the original colour, leaving the same four-holder marginal for every trial with a given input. The reversed launch is allowed too, and so is starting before B. For any further sequence of operations after such a replacement, all probabilities depend only on the retained marginal and the new launch setting. This includes feedback that uses no prior correlated records.

**Pulse.** Instead apply the [signed π/6 exposure](../row_27/port_pulse.md) at 291 before A. Use the same ray P at 480. On fresh copies record the difference Sₙ between the positive and negative hit probabilities. The launch difference is i[P,ρ], since 2 sin(π/6) = 1. The replay uses the common colour symmetry to choose P along the first basis axis. The [direct check](../row_27/signed_cost.md) uses the complex port. Coherent access to one address, alignment and a transported analyser are supplied apparatus. A common rotation of all five produces no signal.

## What two observers reconstruct

Use S at counts 4, 6, 10, 12, 14, 16, 20, 22 and 24. The response matrix R has a row for each stationary line and a column for each selected rate, prefixed by a column of ones. The observed row y is pR. The choice of stops improves conditioning after inspecting the line calibrations. With p₀ the reference probabilities put Kᵢ = −log(p₀ᵢ/dᵢ). Solve R c = K once. The [stored coefficients](boundary_signals.json) give the modular difference (y−y₀)c. With 10⁻⁶ absolute error per raw hit frequency the difference costs less than .000222 nats of error, since the sum of absolute nonconstant coefficients is below 55.43. This assumes the calibrated response matrix.

Solve the same linear system for the signed reading at the omitted count 18 and for 481's [return after four counts](single_history.md). In the second trial 481 measures its own colour before release and after four records, with no endpoint pulse. Both checks use separate preparations. They are held out of the inversion and use the same calibrated gates.

| Preparation | Predicted and checked S₁₈ | 481 return | Modular change, nats | Finite entropy change, nats |
|---|---:|---:|---:|---:|
| Reference | .01241047 | .44974938 | 0 | 0 |
| 1% change | .01208818 | .44966474 | .00551315 | .00525801 |
| Maximum entropy at matched replacement records | .01624022 | .44838803 | .00713988 | .00321295 |
| [Cost control](nested_stress.md), minus | .01228683 | .44981500 | −.00026109 | −.00026890 |
| Cost control, plus | .01253410 | .44968375 | .00026109 | .00025342 |

The held S₁₈ difference between the reference and matched replacement control is .003829757. Their undisturbed mean exchange costs agree. Even after each pulse the [mean active prices](../row_27/signed_cost.md) agree between preparations. The difference in S₁₈ gives no clock delay by itself. The same modular comparison can be reconstructed from [two local parity measurements](cost_history.md).

## Rank and the missing entropy

Use the eleven [integer trace probes](single_history.md) from the mean plane projector and Hermitian parts of its first five sweep powers. For each probe concatenate the real and imaginary parts of all four reduced matrices obtained by tracing out either end at either phase. Their integer Gram matrix has rank eight. Conversely the seven replacement contrasts at the even visits 4 through 16, with normalization, have rank eight on these probes. Thus an arbitrarily long series of such launches leaves exactly two independent directions undecided.

For a rank lower bound work modulo 65521, clearing the powers of 4 from each visit and the factor of 2 from the replacement contrast. An 8 by 8 minor of the replacement matrix is 56589. The pulse matrix gives a 10 by 10 minor 57766. Even counts 4 through 20 also work with minor 58297. The first five powers of the integral scaled sweep applied to the scaled projector stay below 2²³ per component. The two swaps per visit add at most a factor 16 before modular reduction. Gram contractions use unbounded integers.

Let A be the ten-row matrix of the seven replacement contrasts with normalization. Maximize H(q) = −Σ qᵢ log(qᵢ/dᵢ) at qA = p₀A. Strict concavity gives a unique optimizer. The numerical solve finds q with every entry above .006. A dual check uses the stored column v. For every allowed q,

    H(q) ≤ log Σᵢ dᵢ exp(−(Av)ᵢ) + p₀ A v.

Subtracting the left side gives the relative entropy to the normalized exponential distribution. The upper bound and candidate entropy agree within 10⁻¹¹ nats numerically. Both phase and both endpoint reductions also agree to 10⁻¹¹ in matrix norm. The fitted gain .00321295 nats is numerical. The rank and existence of a family with identical retained data are exact. Previous measurements on the input and coherent phase exposures escape the replacement restriction.

## 2b · The constraint on the reference ceiling

Suppose the reference and this higher-entropy comparison represent the same proper volume. If boundary area depends only on records following an endpoint replacement, the two areas must agree. The [one-sided ceiling inequality](outer_ceiling.md) would require a combined reserve and excess of at least .00321295 nats to displayed precision at exact calibration. With a strict ceiling for all these inputs the reference alone carries that reserve. This exceeds the .00060234 allowance for the earlier proposed mass floor. Smaller positive area losses remain possible on the weak trial. The proper-volume identification is an assumption in this argument.

The signed instrument gives an independent observer protocol for measuring the **required** boundary response. The identity

    H(p) − H(p₀) = (y−y₀)c − D(p || p₀)

proves the corresponding information bound exactly on the family. The coefficient c was computed from the reference entropy and the known gates. Defining the area change as −(y−y₀)c/η would impose the balance by construction. To infer gravity, compare it to an independent [geometric survey](chord_survey.md) or a source-derived area law. This experiment establishes neither a light bearing nor a gravitational coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.boundary_signals"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_boundary_signals"
~~~
