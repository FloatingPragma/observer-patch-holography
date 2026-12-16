# What does one mobile charge cost across the screen?

**With every available link open, the lowest price above
the cheapest held position lies between .0026004 and
.050732 radians per matched count after balancing the static
field.** The two possible opposite sources agree on this
increment within 5.3 × 10⁻⁸ when the active law and transport
are fixed. Without compensation both prices exceed .1136.
A parked source can therefore dominate the reading.

The lower bound covers all quantum inputs on 5111 holders
and all oscillator occupations. It survives the earlier
[rotation](../lift/README.md) and [exchange](../interchange/README.md)
extensions when their actions are unitary internal transports.
It concerns the cost of enabling motion for a single charge.
Its reference already contains the held charge and its
opposite. A constant rest term per charge would cancel.

[Design](PLAN.md) · [Register and controls](READOUT.md) ·
[Field proof](FIELD.md) · [Two-contact predictions](RESPONSE.md) ·
[Tests](test_mobile.py) · [Scalar checks](Mobile.lean)

## Which observers compare readings?

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [registered chart](../pair_source/loops.py) supplies
5113 holders and 6789 reciprocal links. These are new
calculations on the [continuous charged extension](../joint_price/README.md).
The archive supplies the wiring. The apparatus supplies the
common work unit, matched appointments and collective switch.
Each observer counts all continuing comparisons from the
agreed release on its own clock, including waits.

Reserve leaves 12 and 18, the first two by address. Hold one
opposite charge at one of these leaves and keep the other
leaf empty. Give a charge of −3 in thirds access to all
6787 remaining links. The opposite sign gives the same
bounds by reversing every electric write. No extra mobile
pairs enter. Each observer reports its registered neighbours
and the [held work readings](purchases.py). The receivers
can reconstruct the same [energy bounds](bounds.py) from
these reports. The full-field estimates require the specified
projection and oscillator law. They do not require a travel
distance or a global time coordinate.

## What would the switch record?

Observers at 1 and 1057 provide the cheapest held references
for 12 and 18 respectively. The balanced experiment uses the
held reference at 288. The credit is additional to the
reference. Keep every failure.

| Launch | Credit .002 | Credit 8/108 |
| --- | --- | --- |
| All links, active field, unbalanced | Refusal | Refusal |
| All links, active field, balanced | Refusal | Success probability above .326 |
| Balanced scalar control, only the minimum field follows | Success probability above .00089 | At least as high |

These are predictions for the [specified launch](READOUT.md).
The seven occupied amplitudes use only links where the
electric change is a pure potential difference. The mobile
operator still includes all paths out of that set. Closing
those exits would admit zero cost. The two positive
predictions use spectral weight inequalities. No full-chart
detector frequencies were sampled.

## Can one contact predict the cost when the partner moves?

At the two earlier contacts enable only the one measured
link and start with the charge held at the root. The first
moves the lower, the second the dual. Predict the activation
increment from the [previous calibration](RESPONSE.md) and
the new held purchases. Check it with two independent
instruments on the same simulated generator.

| Root → tip | Opposite | Predicted increment | Register and clock range | After balancing |
| --- | ---: | ---: | ---: | ---: |
| 1207 → 1204 | 12 | .00145900–.00145925 | .001459127–.001459129 | .004909888–.004909890 |
| 1207 → 1204 | 18 | .00166033–.00166054 | .001660431–.001660433 | .004909888–.004909890 |
| 1197 → 1189 | 12 | .00485885–.00485888 | .004858861–.004858862 | .004817866–.004817868 |
| 1197 → 1189 | 18 | .00580438–.00580442 | .005804395–.005804397 | .004817866–.004817868 |

The last two columns enclose the calculated debit and
synthetic clock intervals, rounded outwards. The same
contact recovers its earlier balanced value. The two
contacts retain distinct values. They differ in their
local field response and charge orientation, so these
data cannot isolate a charge-sign effect. Identifying
a common free rest energy, attaching the labels to spatial
spin and establishing a physical electron remain open.

## Reproduce

From the repository root in a POSIX shell

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.mobile
python -B -m "$m.bounds"
python -B -m "$m.contact"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
