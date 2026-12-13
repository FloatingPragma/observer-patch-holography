# Can a charge phase reveal recoil without first moving the charge?

**The charge comparison returns exactly, even while the field radiates.** One deliberate exchange between readings changes the answer. The result excludes a recoil signal in this local charge reading over any number of ordinary comparisons. It leaves the mass of an effective excitation open.

[Pointer and return rates](readings.json) · [Replay](measure.py) · [Tests](test_measure.py) · [Finite implications](Echo.lean)

## One pointer at the original contact

Use footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [archived order](../light_balance/support/medium/README.md) has A (1553752664) meet H (1553752688) at rank 4. The recorded seam change was zero. The lower single stayed at A. On fresh copies a change of +3 thirds at A instead puts it at H. Each outcome has probability ½. All rates below are calculated on replicas.

Use the [neutral three-bit pointer](https://github.com/muellerberndt/large-defect-collider/blob/26bdff68237cc62ee318e1c71f032544ef8af545/docs/data/evidence/checks/strict_pair_protocol_check.py#L122-L182) of [E17](../../../CLOCKS.md). At A it adds the local signed charge in thirds modulo eight. The two facing port directions 0 and 3 are antipodal. A single signed π/6 material pulse there changes the weak charge with positive probability. Applying both equal turns in one frame gives a scalar. The neutral pointer preserves charge throughout.

Prepare the pointer in (u+v)/√2 with u uniform and v having entries (−i)ʲ/√8 for j = 0,…,7. The shift fixes u and multiplies v by i for charge −3 or by one for zero. Apply the shift, wait n matched records with ordinary repairs and free field advances, then apply its inverse at A. On separate copies measure the two plus probabilities X and Y along (u+v)/√2 and (u+iv)/√2. The pointer preparation, coherent storage and these Fourier measurements are supplied. No controlled evolution or assigned momentum enters the measurement.

| Preparation | X | Y |
|---|---:|---:|
| Lower initially at A or H, ordinary wait | 1 | ½ |
| Lower initially at A, exchange before inverse | ½ | 1 |
| Lower initially at H, exchange before inverse | ½ | 0 |

In the control book the full A–H exchange just before the inverse pointer operation and undo the exchange just after. Park propagation during that sequence. Every stock and electric write is restored. The middle operation probes the opposite charge. The two signs distinguish the direction. The control tests sensitivity and supplies no free motion.

**Independent check on coherent openings.** On fresh copies do not select the opening or write a path record. Use v alone and the [c1 return detector](../light_balance/support/fringe/README.md) on the pair, collar and link. Keep both coin values. The ordinary phase pair cancels. The exchange control inserts i and −i on the two orders, reversing their relative sign. At one, two and three free records the ordinary blank rates are 0.994181, 0.981336 and 0.970727. The controls are 0.005819, 0.018664 and 0.029273. The field and clocks use the same static aperture and [c2–c6](../../../SPEC.md#declared-construction) as the original reversal test. All outcomes enter the denominator.

## What survives a bulk limit?

Let F give the v phase and let U propagate every unread label during the wait. The measured complex number is

    G = (2X−1) + i(2Y−1) = ⟨Uψ | F† U F ψ⟩.

The [ordinary columns](../../../electric.py) at either weak single return the same label and write no current against each of seven possible neighbours, in both orientations. A face advance preserves every outward sum. Thus every supported history keeps the same local charge, even with arbitrary incident radiation or other ordinary repairs. Multiplying each transition by the same charge phase before or after it gives identical amplitudes ([echo_entry](Echo.lean)). Hence G = 1. This also holds if both positions remain coherent.

This identity extends to any phase on these protected readings. In a region with exactly one lower among fixed single holders it includes assigning exp(ik·x) at each possible holder x. No survey, phase gradient or translation symmetry was measured here. The actual pointer tests one phase difference. The extension is algebraic. Since the identity holds for every finite aperture, phase assignment and wait, a limit of those same echoes remains one even for waits growing as the inverse squared wave number.

**When would this weigh a charge?** Suppose a separate calibration establishes a sharp stationary input, a physical momentum transfer p, and a positive-weight recoil line of the same charge in this echo. In a stationary spectral decomposition G is a normalized nonnegative sum of phases exp(−inhK) for energy gains K. Then 1−Re G sums the nonnegative losses 1−cos(nhK). At one record a visible line with |hK| < 2π must have K = 0. For nonzero speed c, the [rest-shell relation](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) K(2R+K) = c²p² then requires p = 0 for any proposed rest energy R ([elastic and no_impulse](Echo.lean)). A planted stationary two-line control with half its weight at phase π/3 gives X = 7/8 and Y = ½−√3/8.

The sharp archive does not establish those spectral premises. With finite precision ε in X, a line of weight Z only requires Z(1−cos(hK)) ≤ 2ε for consistency with a unit return. A mode with vanishing weight can escape detection. A collective charge or moving observer reconstruction that changes the measured projector needs its own phase comparison. No rest energy or species identification follows here.

## Replay

Run from RER with the adjacent Collider and [mounted archive](../../../RUNS.md#local-data-and-collider). The tests need only the deposited receipts.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.charge_echo
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -p no:cacheprovider -q --pyargs "$m.test_measure"
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/charge_echo/Echo.lean)
~~~
