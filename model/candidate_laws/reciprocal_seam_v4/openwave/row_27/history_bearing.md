# Which two letters recover the hidden difference?

**481 reads before A and 290 reads after A, on the same copy.** Their match rate distinguishes preparations that agree on every pair at four separate stops. Swapping the roles reverses the change. A light-travel interpretation of that result would fail. The two readings belong to different active links and neither sends a signal to the other during this visit.

[Tests](test_history_bearing.py) · [Input, reference and controls](../row_26/past_price.md) · [Two-end ruler](joint_bend.md)

## 2a · A comparison across one visit

Use the same scheduled Level 4 release 288–291–290–481–483–480, numbered 0…5, seed 2026120113, `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Prepare the stated perturbation tW/(33 × 729) at count 2 by the earlier launch. Count continuing records including waits. These are calculated follow-ups. On a fresh copy choose a common random basis from the [four settings](../row_26/one_visit.md). Take one local letter on each side of the visit and compare the two records later. Count every trial.

| Count before visit | First holder | Later holder | Match slope per t |
|---|---:|---:|---:|
| 1, A | 481 | 290 | +1/99 |
| 1, A | 290 | 481 | −1/99 |
| 2, B | 291 | 290 | −1/99 |
| 2, B | 483 | 481 | +1/99 |

For either centre j let e be its active edge, f the other incident edge. Read the far end of f first. The later measurement on j pulled back across the visit acts only on e. It commutes with the early one. The common-basis match effect is (I−P_f)/2 with P the odd projector. Only j's turn T_e acts on the later leg, so the staggered match rate m satisfies

    m = (1−⟨T_e† P_f T_e⟩)/2,       q_j = p_e + 2 − 4m.

This holds for arbitrary inputs. On the stated arms p_e is unchanged. The direct check projects the first letter, propagates the full six holders and sums over all three equal outcomes. The perturbation is invariant under common rotations, so its slope is the same in every common basis. Take both letters before or both after instead and every slope is zero. This is the shortest elapsed separation for **two ordinary local letters** on these stops. A triple detector or an intervention is a different test. For t=±1/400 the match gap is 1/19800, resolved by absolute error below 1/39600 per arm.

## 2a and 2b · A genuine transmitted tag

Instead at count 1 or 2 replace just one endpoint's colour by a fresh uniform choice among the twelve basis rays. Test the same ray at the opposite end. Keep the receiver and the other four holders intact. Use a fresh copy for each stop. Before the first causal path arrives the receiver is independent of the random choice and its mean pass is 1/3. The earliest arrival is count 7 in both cases, six visits from A or five from B. The first A acts only in the interior, so it commutes with replacement of the sender.

The slope of the first pass is **−1/1584 from 288, +1/1584 from 480**. The test contracts out the sender, inserts the ray and propagates the remaining correlations. This slope again follows exactly from one ray by common rotation symmetry. For the reference the twelve rays have the invariant second moment, allowing the common rotation to be dropped. Each bare mode has fixed colour counts, so all nine equal-modulus rays give one pass rate by diagonal rephasing. Averaging with the three coordinate rays gives about .3095971022. Reflection symmetry of the reference gives the reverse reading. The gap between arms is 1/316800, sixteen times smaller than for the staggered letters. An absolute error below 1/633600 per arm suffices.

These preparations change the first pass **without changing its onset**. This comparison supplies neither a change in distance nor a proper clock rate. It leaves the area response and the choice of physical ruler open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_history_bearing"
~~~
