# How long a contact history tests the entropy ceiling

**Two elapsed records give exactly the information available after replacing an end, even if the replacement observers wait arbitrarily long. At three records the contact measurements can recover all ten stationary weights.** The difference matters for the [entropy allowance](reserve.md) of .00060234 nats.

**Physical consequence to test.** For the last indistinguishable pair the [interior mass comparison](contrast_mass.md) derives the contrast required under a separately calibrated entropy ceiling, proper-volume match and static rest equation. A regular control gives the same total mass despite different boundary areas.

[Calculation](lag_reserve.py) · [Rivals and coefficients](lag_reserve.json) · [Independent checks](test_lag_reserve.py)

## 2a · What the five observers compare

Use the [Level 4 bridges](shared_relays.md) 291–290–481–483–480 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior fixed. These are simulated follow-ups with the [supplied reference](overlap_reference.md) and [stationary mixtures](history_entropy.md) invariant under common colour rotations and supported on common two-colour planes. The [larger family](full_branches.md) is outside this calculation.

Number the links from 1. A visits links 1,3 and B visits 2,4. On fresh copies record both active parities before A. The odd rates x,y on 1,3 and the joint odd rate z specify their histogram. Each odd contributes π/2 radians of exchange cost. The electric terms are common. Reflection exchanges the two layers. Reflection after A commutes with BA, so it preserves each simple [binary line](branch_bounds.md). The histogram before B adds only the reflected readings.

On separate copies use the [two-reading protocol](cost_history.md). A setting (i,n,j) measures parity on i before A, preserves coherence within the reported subspace, continues the release for n records starting with A, then measures parity on active link j. Keep the joint frequencies o,e of a second odd with first odd or first even, counting every trial. This includes the disturbance of the first measurement.

| Records kept equal to the reference | Rank including normalization | Maximum entropy increase, nats |
|---|---:|---:|
| Both active mean rates alone | 3 | .06138451 |
| Full instantaneous histogram | 4 | .02341581 |
| Histogram and all settings through n = 1 | 7 | .01065510 |
| Through n = 2 | 8 | .00321295 |
| Through n = 3 | 10 | 0 |

The first comparison comes from [the reserve calculation](reserve.md). For each subsequent row let R contain the listed readings on each line, p the ten reference weights and d the line multiplicities. Maximize H(q) = −Σ qᵢ log(qᵢ/dᵢ) subject to qR = pR. The numerical rivals have positive weights and match frequencies within 10⁻⁹. At the positive optimizer log(q/d) belongs to the column span of R, so subtracting any other feasible entropy from the maximum gives its relative entropy to q. The checks compare this condition and the direct entropy gains. The maxima are numerical. The ranks are exact.

**Why lag two equals endpoint replacement.** Use the eleven binary probes of [the cost history](cost_history.md), the identity and Hermitian combinations of powers 1 to 5 of 4BA. They span the ten line coordinates after averaging over common rotations. The record table times 512 is integral. For each of the three independent left null vectors through lag two, clear denominators and form the associated combination of probes. Tracing out either end before A or after A gives zero in all four cases. The check uses integer coefficients below 2²⁶ in magnitude, probe entries at most 2¹¹, a sum over eleven probes, at most sixteen terms per visit numerator and two per traced entry. These integer and dyadic operations are exact in binary64. Rotation averaging commutes with discarding an end.

Thus a difference invisible through lag two is invisible after any initial unrecorded endpoint replacement, with either starting phase and no prior correlated records. Conversely [seven actual replacement contrasts](boundary_signals.md) and normalization already have rank eight. The two spans therefore coincide on this family. A phase pulse retaining the initial colour escapes the argument.

## Three additional settings suffice

Given the histogram, use (1,2,3), (3,2,3), (3,3,2). On this menu of twelve settings through lag three, each adds at most two coordinates. Three are necessary for full recovery and these three attain rank ten. Among all twelve single settings and all 66 pairs the smallest numerical gains left undetected were .00591044 and .00321295 nats respectively. This design allows either first link and uses an independent histogram.

Divide the receipt's `modular_score` by 10¹⁰. Apply it to (1,x,y,z,o₁,e₁,o₂,e₂,o₃,e₃) in the order above. On the ten calibrated lines the result agrees with Kᵢ = −log(pᵢ/dᵢ) to 10⁻⁸. The sum of absolute nonconstant coefficients is below 57.12. If both preparations give the same reported frequencies to absolute error 10⁻⁶ each, the hidden increase obeys

    H(q) − H(p) ≤ (q−p)·K ≤ 2 × 10⁻⁶ × 57.12 + 2 × 10⁻⁸ < .000115 nats.

This assumes the calibrated response matrix. The independent test reconstructs all readings with the full three-colour apparatus on the same support.

## 2b · What an area inference still needs

If the rivals have the same proper volume and an area law depends only on the matched records, the entropy gain is a lower bound on the combined unused capacity and allowed excess of the reference ceiling. The first four rows exceed the [one-boundary mass](outer_ceiling.md) allowance. The three additional settings can constrain this hidden gain. The actual unused capacity, the identification of bulk entropy and the independent area and volume calibration remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.lag_reserve"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_lag_reserve"
~~~
