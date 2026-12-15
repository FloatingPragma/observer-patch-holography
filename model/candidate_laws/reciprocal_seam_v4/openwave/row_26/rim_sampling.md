# Can the three holders read the action at one set of events?

**Yes for steady mixtures.** At B10, C9, D6, six scalar means determine the seven normalized frequency weights. Four of the nine causal cuts give full information. Combining all nine still cannot give a positive score with exact zero on quiet if each trial is read separately on one cut.

[Numbers and inverse](rim_sampling.json) · [Calculation](rim_sampling.py) · [Checks](test_rim_sampling.py) · [Clocks](rim_clock.md) · [Two synchronous stops](regional_action.md) · [A coherent alternative](short_meter.md)

## 2a · A measurement with two fixed rim settings

Use the [seven holders](seven_flow.md) from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` with one mark and fixed exterior at G. On fresh matched copies B and D always read X, the ± sign of the equal real superpositions of colours 1 and 2. At C choose in advance between reading occupation of 2, X and Y. In this section X,Y label **instruments**. The matrix of Y has entries −i and i above and below the diagonal. No earlier terminal measurements are made on the same trial. Use the [three appointments](rim_clock.md) B10, C9, D6 on each holder's continuing clock. The settings and preparations are supplied.

Collect the following means, including every outcome. Products are taken within trials.

    1, n_C, ⟨X_B X_C⟩, −⟨X_B Y_C⟩, ⟨X_B X_D⟩, ⟨X_C X_D⟩, ⟨Y_C X_D⟩.

For a one-mark input these five products read twice the real and imaginary BC coherence, twice the real BD coherence, and twice the real and imaginary CD coherence in that order. The [test](test_rim_sampling.py) reconstructs them with product observables, keeping the all-1 outcome from a mark outside. The measurement matrix on the [steady basis](branch_meter.md) has determinant **−5/16384**. Multiplying by the printed inverse gives all seven mode probabilities. Six scalar means in addition to normalization are minimal for a linear inversion of all six independent weights. With absolute error ε per mean the inferred phase has error below 14.14ε, assuming exact clock alignment, symmetry, steady preparation and calibration.

For the full local register, include all three occupations and both signed components of every pair. The ranks including normalization are

| C9 | D6 | D7 | D8 |
|---|---:|---:|---:|
| B9 | 6 | 6 | 6 |
| B10 | 7 | 7 | 6 |
| B11 | 7 | 7 | 6 |

At C10 transpose the table. A missing dimension in the normalized steady family leaves genuinely different preparations indistinguishable. The rank-seven entries are possible because the rim clocks refer to independent events. Requiring the same integer label on all three clocks would miss them.

## Why a nonnegative score still fails

Allow any positive effect confined to B,C,D on any one of the eighteen cuts, with total mean zero on quiet. Allow any fixed blend of those scores with nonnegative weights. The reduced quiet input has support on the no-mark outcome and on the equal superposition of the three interior marks. Positivity and zero expectation force each contributing effect to annihilate both directions. In particular every remaining effect is supported on differences of interior amplitudes.

Take H with coordinates (6,2,4,3,6,6,6) on the steady basis above. Subtract tr(H) times the quiet projector to get a trace-zero direction. Small changes of both signs are allowed about any faithful steady reference. Write U for the map to the three interior mark amplitudes on a cut. Let D have rows (1,−1,0) and (0,−1,1). The quiet subtraction drops out of

    J = 64 D U H U† Dᵀ.

On every cut J is Hermitian with Gaussian integer entries. Its first leading minor is at least 104 and its determinant at least 9720. Thus the slope of every allowed nonzero score on the accessible difference space is positive. The [interval check](test_rim_sampling.py) bounds the change of the relative sweep frequency strictly between **−.283 and −.282**. This excludes even a positive rescaling of the total action by this family of one-cut scores. The signed inverse passes. A [retained temporal amplitude](branch_meter.md) changes the measurement class.

The argument distinguishes the operational availability of the action from its interpretation as stress. It applies to the specified stationary mixtures and terminal algebra. It places no bound on gravity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.rim_sampling"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_rim_sampling"
~~~
