# A two-way timing test on the Level 202 release catalogue

**A sender detects a reply six continuing records after its own intervention.** Delaying the far comparison by one sweep moves the reply to eight records. This holds on all twelve settings of the [164,592 eligible three-home releases](../rest_reference/energy_index.md#two-different-measurements-on-a-three-home-release). Every field pair has separated ranges of the unprobed duration cost, yet both give the same first return time. The echo measures propagation of a measurement choice. It cannot weigh these entries by elapsed counts alone.

[Simulation](catalogue_echo.py) · [Per-setting records](catalogue_echo.json) · [Independent replay](test_catalogue_echo.py) · [Different three-colour probe](return_time.md)

## Use only the original labels

The [Level 202 primary](../slice202/long_13952.md), radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`, supplies the contacts, order and initial reports. For example observer 0 received the initial reports of A = 1442341204, H = 1442341236 and B = 1442341207 at its counts 6785, 6784 and 6786. **The following echoes are simulated on fresh copies.** The primary contains no such return.

Use the [isolated launch](../slice202/follow.md) with a lower, an upper and a vacancy. The fixed exterior, isolation, two gate settings, aligned release, and optional nondestructive binary record are supplied. Each holder counts continuing records including waits from that release. The [native contact](../../SPEC.md#the-local-comparison) acts first between A and the first scheduled endpoint E, then between A and the other endpoint F. Repeat. In the example E is B and F is H. Label the question by what E initially holds. Both endpoints can ask whether they hold that label locally using occupation and charge. Here the question is “Is my place empty?” In other groups the test can instead ask for the upper or the lower.

1. Just after count 1, E either records the binary answer or leaves it unmeasured. A record keeps all alternatives inside each answer coherent. No outcome is discarded or transmitted by a separate apparatus.
2. Just after count 4, F independently records or skips the same question. On separate copies delay this appointment to count 6 with ordinary continued evolution. No stocks are added. Copy and skip use matched clock budgets.
3. At each terminal stop compare the answer frequencies on fresh copies. At F compare E's two settings. At E compare F's two settings for each choice at E. Keep all trials, including misses. Observers can compare the chosen settings and counts afterwards.

## What the clocks resolve

Write Pᵢⱼ for E's terminal yes rate when E's and F's record switches are i,j respectively. Use D = (P₁₁−P₁₀) − (P₀₁−P₀₀). This separates the part of the reply contrast that depends on E's earlier intervention. The two choices need not be distinguished in any one shot.

| F appointment | First change at F | First reply at E | Elapsed at E from count 1 | D across twelve settings |
|---|---:|---:|---:|---:|
| 4 | 4 | 7 | 6 | −.157 to −.124 |
| 6 | 4 | 9 | 8 | +.231 to +.265 |

At count 4 the change at F lies between −.373 and −.357. Even when the sender always writes its record, P₁₁−P₁₀ exceeds .032 at the first reply in both experiments. For the example at gate zero, F's frequency at count 4 changes from .800672 to .437462. At 7, E's four frequencies in order 00,01,10,11 are .128749, .295287, .207866 and .250300.

**Earlier zeros are exact.** The binary copy only deletes interference between alternatives with different answers. The next visit excludes the copying endpoint, hence its generator commutes with that endpoint's label projector, including the diagonal electric term. The far frequency is unchanged. The following visit excludes the far endpoint and preserves its frequency. Only the third visit can carry a difference to the far reader. The argument applies in both directions. The tests independently recover every reported rate by random phase signs on the yes branches and direct two-word rotations including electric waits. With absolute frequency errors ≤ .001, D has error ≤ .004. The first nonzero replies and the delayed reversal remain resolved. The bounds assume calibrated trials.

## A control against weighing by this interval

On the example, gate zero gives D = −.124104 at count 7. Gate −1 gives −.143420 at the **same** count. The [independent duration experiment](../consensus/lapse.md) gives sharp excess above each setting's own lowest stationary response of [1.585235, 1.585715] and [1.605147, 1.605615] radians per sweep, respectively, rounded outwards. All six groups have a gap exceeding .019 between the two cost intervals. Those prices refer to the original preparations without these additional measurements. The instruments themselves can exchange work.

This protocol times the causal influence of making a record, including disturbance of the release. A passive optical ray, a conserved mass and an exterior geometry are separate identifications. Converting the duration to proper units by a shared convention would still give equal durations. The experiment supplies no independent radius, fixed proper volume, or optical calibration for a [gravitational reading](../row_26/prompt_balance.md#one-held-test-with-a-ruler-or-clock). The strength change could arise from the local exchange alone. No mass or lifetime is inferred for a natural excitation or for other catalogue populations.

## Replay

Find the release group and panel keys in the [index](../rest_reference/energy_index.md#look-up-a-reading). Each panel contains a named example from that group. Under each appointment, the two remote rows are frequencies for counts 1 through the appointment. The four home rows cover the next three counts. The script checks manifest, geometry inputs, panel assignments and the earlier price calibration by digest.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.catalogue_echo"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_catalogue_echo"
~~~
