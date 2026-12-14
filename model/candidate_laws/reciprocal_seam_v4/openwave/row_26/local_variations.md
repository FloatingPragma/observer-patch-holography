# Do two local readings already split the stress calibration?

**Yes.** The middle and whole modular responses are both positive for these two preparations. Their ratios lie in disjoint intervals, 7.24–7.28 and 6.70–6.73. The observer intervention uses only the middle triple. No independent selection of ten spectral populations is required.

[Protocol](local_variations.py) · [Rates](local_variations.json) · [Independent check](test_local_variations.py) · [Regional criterion](nested_stress.md)

## 2a · Prepare with the same signs that measure active cost

Start from the supplied [shared reference](overlap_reference.md) on the [Level 4 bridges](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All four links stay live. A visits links 1 and 3, B visits 2 and 4. These are simulated follow-ups.

1. Just before A, 481 and 483 record the exchange sign on link 3. Leave each sign subspace coherent. The odd rate is .22387605.
2. Let A act. In the second preparation only, 290 and 481 now read the sign on link 2 before B. Its unconditional odd rate is .25207575.
3. Let B act. Average over every outcome without feedback. On each copy continue for a sum of 16 independent uniform waits of 0 to 31 whole AB sweeps. Apply the same schedule on reference copies without the two interventions. Count both layers on the holders' continuing records.

The measuring apparatus retains both outcomes. The subsequent comparison ignores both labels and the random delay. For swap S the resulting sign operation is ρ ↦ (ρ + SρS)/2. It preserves the upcoming active generator, including the disjoint sign and the common electric price. This makes the immediate mean change of that generator zero. It can change later costs when the active contacts switch. For instance the first sign measurement shifts the next link 2 odd rate from .22387605 to .25207575. No work budget for the memory, timing apparatus or switches is inferred.

## What 481 can compare

Use fresh copies prepared this way for the [two repeats at 290 and 483](live_source.md) and the [nine delayed returns at 481](history_entropy.md). Use the existing fixed coefficients without recalibration. Subtract the reference on each. For each intervention take the direction from the reference toward that preparation. The modular differences are entropy derivatives per unit mixture fraction at zero. At a smaller fraction the derivatives times the step scale together.

| Signs read | Change of mean active price per count in radians | Middle M in nats | Whole W in nats |
|---|---:|---:|---:|
| 3 | .05188957 | .01646157 | .11948983 |
| 3 then 2 | .07657987 | .02648786 | .17785464 |

Each supplied local sign measurement commutes with common colour rotation and preserves the common plane support. The time average suppresses the remaining coherences. The [ten multipliers](branch_bounds.md) have pairwise distances above .2, including the certified residuals. For two distinct multipliers with ratio z the single-wait factor has magnitude |1−z³²|/(32|1−z|) ≤ 10/32. If pᵢ are the line populations, the trace norm of block i,j is at most √(pᵢpⱼ) by positivity. Their sum off the diagonal is at most 9. Thus the finite mixture changes any event probability from its perfectly dephased value by at most

    (9/2)(10/32)¹⁶ < 4 × 10⁻⁸.

This needs only 992 further records at most. It controls the comparison to a stationary ensemble. Individual runs keep their own times and need not approach stationarity. The code averages the five binary digits of each wait directly. The test separately projects the ten-word preparation onto its stationary lines and restores the full colour multiplicities.

With absolute error 10⁻⁶ per raw frequency, the reference and intervention together cost less than .00001 on M and .000071 on W, including the waiting error and output rounding. These give the intervals above with the preparation and detector calibration fixed. As a control, omit the waits. Using the stationary return coefficients immediately after B would give .099436 and .152965 instead of the two W values. The actual whole reference modular operator commutes with the sweep, so waiting preserves its expectation. The discrepancy exposes the use of a decoder outside its calibration.

## 2b · Domain of the implication

If both prepared variations source the same local rest stress in two fixed proper regions at 481, the exact leading [regional comparison](scale_conflict.md) requires one common W/M equal to the fourth power of their volume-equivalent radius ratio. It fails already on these two interventions. Merely changing the probability of performing the first test gives only one direction and would miss this failure.

The apparatus, preparation, allowed delays and association of local costs to stress are separate hypotheses. Local preparation does not localize the later perturbation through hundreds of visits. The experiment supplies no measured proper volumes, conserved action stress or gravitational response. A finite-ball correction or a different identification of the material and recorded apparatus requires its own comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.local_variations"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_variations"
~~~
