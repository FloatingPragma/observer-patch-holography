# How little positive action can account for the return records?

**The complete word returns with probability 16/81.** That frequency forces at least 59/384 radians of accumulated action on the unlabelled mixture W for any closed sequence of positive phase costs on this guide, with the common reference subtracted. If this is twice the proper tick times the energy in the [outer mass test](outer_mass.md), its proposed upper bound requires L/τ < .036.

[Return frequencies](return_cost.json) · [Calculation](return_cost.py) · [Native and sign checks](test_return_cost.py) · [Finite scalar proof](ReturnCost.lean) · [Two-stop improvement](mask_cost.md) · [Four round trips](../row_27/crossed_echo.md)

## 2a · Compare five colour records

Use the [same simulated guide](contact_clock.md) on 291–290–481–483–480. The receipt pins the Level 4 chart and release manifest. Give each holder one of three colours independently and uniformly. Retain the five launch labels outside the guide. Run the registered contacts, waits included. On fresh copies compare each final colour with that holder's launch colour. Record all 32 patterns of matches in path order, 1 for a match. Do no intermediate interrogation.

| Stop | 291 repeats | All five repeat |
|---|---:|---:|
| Launch | 1 | 1 |
| After A | 2/3 | 4/9 |
| After BA | 2/3 | 16/81 |
| Apply A and its inverse as a control | 1 | 1 |

Every edge is served once in BA. To recover the word, the multiset on either side of every cut must be preserved. The only crossing of that cut must therefore preserve the two colours. Induct through the visits. Each unlike pair at launch contributes a return probability of 1/2 and each equal pair contributes one. The counts of words with k unlike neighbours for k=0,…,4 are 3,24,72,96,48. Averaging gives (2/3)⁴. These are exact probabilities from the calibrated process.

## From a return to a minimum action

Use B = I/243 for the unlabelled random preparation, R for the correlated reference, W = (R+ψ)/2 for the [same blind mixture](outer_mass.md) and U = 11111 for the subtraction. The [integer check](blank_gain.md) gives R ≥ (354/640)B. Thus W contains at least a fraction f = 177/640 of the blank. No holder has to select those trials.

Assume a closed sequence of unitary steps Vⱼ on the same 243 words, common to every launch. In units ℏ=1 write Vⱼ=exp(−iKⱼ) after subtracting a common scalar at each step. Require Kⱼ positive semidefinite, with zero cost on the continuing U arm. The registered odd contact generators meet these conditions after removing the common electric term. An active environment or a subtraction that changes with the preparation needs a separate argument.

Let Fⱼ be the product through step j, F₀=I and F the final product. Define w as the sum of the mean costs of Kⱼ on W just **before** each step. The blank stays uniform. Positivity gives w ≥ f Σ tr Kⱼ / 243. For a step, use its eigenbasis and write z for a diagonal entry of the preceding product in that basis. For each eigenvalue x,

    Re[(1−exp(−ix)) z] ≤ |1−exp(−ix)| |z| ≤ x.

Summing telescopes the trace of Fⱼ₋₁−Fⱼ. Let u = Re tr F / 243. Cauchy on the diagonal gives u² ≤ mean |Fᵢᵢ|² = p, the observed complete return probability. Consequently

    w ≥ f (1−u) ≥ f (1−√p) = 59/384.

[Lean](ReturnCost.lean) checks the phase inequality, finite sum and conversion given the trace expansion, return inequality and mixture bound. The basis expansion and Cauchy step are given above. There is no assumption of a single generator, principal logarithm or fixed ordering of interpolated contacts.

* If only 291 reports, p ≤ 2/3 already implies w ≥ .05075. An upper error of .001 on the complete return leaves the .036 ceiling intact.
* Keep the initial groups by k and apply Cauchy within each group. Then u ≤ ((1+√2)/3)⁴, w ≥ .160575 and the ceiling tightens to .034351. This needs the conditional rates. The bound 59/384 uses only the pooled rate.
* The active odd rates on W in visit order 1,3,2,4 are 1/3,1/2,1/2,1/3. Direct positive contact action costs 5π/6. Adding 2π to every odd phase preserves each stop and increases its cost. Subtracting 2π preserves those stops too and gives a negative cost. Thus the observed return alone cannot license the sign assumption. The inverse control removes the lower bound even with positive generators.

## 2b · Compare with the proposed upper bound

Take c=ℏ=1. Assume the same physical source on W relative to U, with w = 2τ E, and the same reference L and proper tick τ across the action, spatial and signal calibrations. This is an extra assumption about the effective energy including any work and boundary terms. The sufficient [outer bound](outer_mass.md) requires

    (L/τ) w ≤ ln(2)/(40π),    hence L/τ ≤ .035900030.

With the [bounded delay interpretation](../row_27/crossed_echo.md) at one tick, L/τ ≥ .75. Even the conservative action floor then exceeds the proposed cap by a factor above 20.89. Retaining the cap would require a residual delay range of at least 3.856 ticks in that model. [Coherent storage](../row_27/port_range.md) can hide this delay. [Independent ticket repetitions](ticket_copies.md) test another proposed conversion.

This excludes a **joint assignment**. The cap suffices to dispose of the unknown exterior. Violating it can also indicate energy outside 2L, a different entropy normalization or a difference between accumulated phase cost and the gravitating energy. It does not bound the gravitational effect from above or establish zero gravity. The [two zero readings](end_dark.md) on a different pair of preparations do not require this cap.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.return_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_cost"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ReturnCost.lean
~~~
