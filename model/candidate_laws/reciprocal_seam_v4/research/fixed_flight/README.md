# Can the receivers weigh the charge without changing the guide?

**The two brightest bearing readings and a neutral transit
measurement predict .11606 to .11852 phase units per count.**
The work readings lie inside .11720 to .11740. The calculation
uses no target mass. It tests a charged addition to a supplied
circuit with equal angular and bridge rates. Halving just the
angular rate gives the same bearing ratio and work near .05865.

This separate construction uses the [compensated charged guide](../active_recoil/SUPPLY.md).
The registered v4 law, scores and OpenWave pin are unchanged.

## What did L and R compare?

**1 · Substrate.** Repeat the two contacts A and B on a circuit
with sixteen A positions and one B between neighbours. Use the
[ordered vacancy routes](../port_crossings/TREE.md) as simultaneous
terms. Each A has twelve bearings with two seats each. The 24
seats at each B start occupied. Release the accepted sum from
the [aligned exchange comparison](../port_crossings/README.md)
on one side of the source. Keep all other charges, including
the remote partner. The [filled reference](REFERENCE.md) tests
another preparation with the same terms.

**2a · Observer measurements.** L and R use independent copies
on opposite sides. Each compares a moving colour tag, two
neighbouring wave phases, and the signal on A against B after
two local counts. They use no rest readings in this inverse.
The [reader](reader.py) gets these results on the source
with drop 18.

| Reading | L | R |
| --- | ---: | ---: |
| Speed coefficient in A spacings per count | .78464 to .78628 | .78464 to .78627 |
| Signed price divided by speed coefficient | .14647 to .15163 | .14662 to .15178 |
| Signed price in phase units per count | .11493 to .11923 | .11504 to .11934 |
| Independent donor work | .11722 to .11739 | .11721 to .11738 |
| First crossing of 1/16 at the fourth link | 3 | 3 |

**2b · Shared records.** Match source, side, flags, chosen
contact, local release and terminal count. The clocks count
specified exposures after release on matched copies. The
circuit markers give an order of receivers, with two links
per A spacing. Neither the order nor a scheduling step gives a
laboratory length or elapsed second. The colour speed comes
from a [measured range distribution](READING.md).
The reference on the other route uses the same exposure
convention. The source, coherent controls, measurement
settings and matched rates are supplied.

## Which tests could have failed?

* **Fixed setting.** The [plan](PLAN.md) and [forecast](FORECAST.md)
  specify 126 reserved components across seven wave settings and
  512 local excesses across eight stops. All agree. Replacing the
  chord by the phase angle at equal slope misses by more than
  .88 beyond the allowance. Misaligning the detector by π/12
  misses by more than .17. The simultaneous discrete guide
  resolves these alternatives at the tested wavelengths.
* **Price from direction.** At drops 0 and 162, the [bearing
  prediction](BEARINGS.md) agrees with all twelve independent
  comparisons of motion, stationary phase and work. Halving the
  angular rate on the receiver defeats every unmodified prediction.
* **Hidden work.** A payment on both A and B leaves all motion
  records identical while increasing the stationary price by
  1/12. The [parked comparison](PARKING.md) recovers the missing
  amount. [Input reversal](REVERSAL.md) also works with unknown
  detector gains. A changing phase needs a matched reference.
* **Identity at arrival.** The [fourth-link detector](ARRIVAL.md)
  resolves opposite charges, order-sensitive turns and a two-copy
  exchange signal. The paired routes cover 60 rotations twice.
  Including the direct routes yields four phases per rotation.
  Identifying which rotations a physical observer implements
  matters to the spin claim.

The lowest addition on this finite charged circuit is
.1172985808 phase units above the specified parked reference.
This number comes from the generator. The intervals above
come from simulated measurements. The price depends on the
chosen relation between contact and bridge rates. A common
shift proportional to conserved charge also shifts the parked
reference. An absolute electron mass, an apparatus-independent
clock and transfer of other v4 predictions to this construction
are unproved.

## Reproduce the comparison

Run from the repository root in the model environment.

```sh
python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.fixed_flight
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.fixed_flight
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/fixed_flight/Reading.lean
```

[Generator](circuit.py) · [Count replay](replay.py) ·
[Scalar identities](Reading.lean) · [Flight tests](test_flight.py) ·
[Independent circuit checks](test_circuit.py)
