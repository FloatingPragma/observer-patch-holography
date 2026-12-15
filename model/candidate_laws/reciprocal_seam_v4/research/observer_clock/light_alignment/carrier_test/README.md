# Can a receiver tell if the label moved with the charge?

**On both prepared contacts the charge and two-state response
reach the requested receiver on over 99% of root hits.** A
stored response fails that test. A separate neutral messenger
passes it. Asking for the response beside the charge one
count sooner distinguishes the independent messenger from a
transfer controlled by the charge.

This conclusion concerns a [two-component alternative](../joint_price/TURNS.md).
The experiment supplies the extra response. A pair of
apparatus memories that exchange contents on each charge
transfer gives exactly the same readings. Neither the two
components nor the three sign axes establish spatial spin.

[Terminal design](PLAN.md) · [Early stop](CUT_PLAN.md) ·
[Motion and cost](FLIGHT.md) · [Bounds](BOUNDS.md) ·
[Replay](reading.py) · [Tests](test_carrier.py) ·
[Scalar implications](Carrier.lean)

The [weak phase test](REST.md) addresses the same
question on the stationary line before a position
mark. Its mean intervention costs less than .00378
at either contact. Opposite pulses resolve a positive
work bound from arrival rates alone after calibration.

## What do the observers measure?

Use the [paid pair](../joint_price/README.md) on the Level 4
wiring of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The registered archive supplies the contacts. The results
are calculations on a separate continuous field construction.
The [registered v4 exchange](../../../../SPEC.md) supplies
a neutral control. The original rule and its results are
unchanged.

1207 releases its lower toward 1204 with the dual held
at 1197. Repeat separately with 1197 releasing the dual
toward 1189 and 1207 holding the lower. The second contact
tests the same design with opposite charge. Use the same
electric units, threshold scan and matched continuing
counts on the two clocks of each contact. The experimental
appointments and phase references are supplied.

1. Activate the selected contact from the held pair.
   The one-step debit succeeds with probability above .989.
   Log refusals separately. On receipt of the lowest line
   read the root occupancy. Leave every miss in the sample
   with zero signal.
2. On a hit, prepare a Bell pair of an isolated reference
   at the root and the responding label. The endpoint
   rotations act in the occupied subspace. At count one
   either stop or continue, independently of the records.
   A stop asks both endpoints for the occupancy and the
   local label beside it.
3. On continuing trials the root independently chooses
   zero or π of phase on its occupation with equal
   probabilities. Both endpoints read occupancy at count
   two. Ask for the label at the tip for zero phase and
   the root for π. Store analyzer signs separately from
   the reference sign. Compare after the readings.
4. Use independent copies for calibration and for the
   exchange signs that price the interventions. No
   occupancy measurement at the first count enters the
   continuing trials.

The phase changes which receiver can answer. A phase
applied to the label alone would define another experiment.
As in the [routed pulse test](../../../../openwave/row_23/price_router.md),
access to the phase choice matters. The bounds specify
which controls may depend on it. The comparison assumes
trusted local instruments and isolated records. It makes
no inference about spacelike separation.

## What reaches each receiver?

All frequencies below include the initial misses per
successful activation. The two terminal columns refer to
different phase choices. The first tip column uses the
separate early stop.

| Root to tip | Root hit | First tip | Tip at zero | Root at π |
| --- | ---: | ---: | ---: | ---: |
| 1207 to 1204 | .502166 | .250530 | .497644 | .497671 |
| 1197 to 1189 | .502738 | .250816 | .498212 | .498241 |

The [truncation allowance](FLIGHT.md) including displayed
rounding is .000034 per entry. Recording the position at
the intermediate count and then forgetting it gives equal
tip rates for the two phase choices. At half exchange
with the same stops, even perfect label delivery falls
below the first test's threshold at both contacts.

## Which explanations survive?

| Mechanism | Terminal test | Early stop with phase contrast |
| --- | --- | --- |
| Both answers available in separate memories before the choice | Excluded | Separate test |
| Independent neutral route with the same phase instruction | Tied | Excluded |
| Two-state transport on the charged exchange | Pass | Pass |
| Two memories exchanged by the charged operation | Tied | Tied |

The [proof and finite counts](BOUNDS.md) quantify the
coupling needed to recover these records. A successful
model must explain their joint availability. The
calculation does not decide which physical memory
implements an equivalent channel. It gives no
identification of the label axes with bearings reconstructed
from the [screen observations](../depth/README.md).
Exchange of two identical charges and an independently
calibrated free rest reading are separate requirements.

## Reproduce

From the repository root in a POSIX shell

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.carrier_test
python -B -W error -m "$m.reading"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
