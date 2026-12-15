# What does one more charge cost on an active guide?

**L and R infer an addition price between
.157667215 and .157667221 phase units per matched count from
motion alone.** The extra charge has passed the [exchange
comparison](../port_crossings/README.md). It enters while the
bridges are active. On this construction the line is also
the difference between the lowest energies at 24 and 25 stocks.
The price is relative to the declared parking and field
convention. It gives no laboratory electron mass.

## What do L and R compare?

* **1 · Substrate.** Use the [ordered vacancy paths](../port_crossings/TREE.md)
  as simultaneous terms on the 72-seat guide. Start with the
  middle bank full. Turn on both bridges over 1024 exposures.
  Keep them on during a symmetric two-count donation from the
  isolated contact. The [preparation](ADMISSION.md) includes
  the work on the background and the terms on the extra stock.
* **2a · Observer measurements.** L and R each receive the
  aligned difference output from two independent emissions on
  their own side. Use source drops 0, 18 and 162. For each
  setting reverse the far bank phase. On matched copies the
  middle observer measures a random seat with and without
  the donation. Repeat at half bridge strength. The
  [reader](reader.py) takes only these counts and the chosen
  exposure counts. It infers both the price and the bridge gain.
* **2b · Shared records.** Compare those results with the
  donor delay, the neutral gain calibration, both work meters
  and an exterior colour probe on the two outer banks. Match
  source flags, side, setting, intervention and local count
  since the impulse. The domain is these six conditional
  preparations on the same phased receiver family. There is
  no common time origin for the apparatus.

| Independent comparison | Interval enclosing the six readings |
| --- | ---: |
| Motion, positive intercept root | .157667215 to .157667221 |
| Donor delay | .15766687 to .15766745 |
| Donor work | .157597 to .157738 |
| Active receiver work | .14607 to .16879 |
| Motion, bridge gain | .7853981629 to .7853981639 |

All six motion intervals overlap the neutral gain estimate
.7853981633 to .7853981635. Each charge interval includes −3
colour units per excess at L or +3 at R. The work uncertainty
of the active receiver is much larger than the motion
uncertainty. Combining a meter and a clock assumes matched
exposures and a stable phase reference for the full observation
window. One phase unit costs six v4 work units.

## What can falsify the interpretation?

At three fifths strength, turn the far bank by one third of
a cycle. All 36 [held-out readings](FORECAST.md) agree. The
largest departure from a predicted interval midpoint is below
.00041 in the excess occupation. The count allowance is
.001913. At a quarter and an eighth the frequencies also
agree with the [two-record prediction](MOTION.md). At an
eighth the single-spaced reading fails on every preparation.
Doubled spacing resolves the angle after an explicit alias
test. The [replay](replay.py) retains both records.

Move the middle electric setting to a different port while
preserving the price and the admission. The impulse
prediction misses by more than .26 at one stop on each side.
Reversing one feed into the receiver leaves about 13% of
the added weight at the donor. An admission and a successful
work check alone would miss the first change.

Two [independent controls](LIMITS.md) separate three readings.
On a ring the same four turns in a different order raise the
lowest addition price to .621451 while the motion intercept
stays near .157667. A separate colour on the supply side can
change the total cost without changing any guide motion.

A [matched supply](SUPPLY.md) changes the price measured by
motion itself. Using two opposite electric costs L and R
predict .117298576 to .117298585 when a moving supply cancels
the cost. Both receivers find .117298577 to .117298585.
On a fixed donor input the net work even changes sign between
three and four supplies. An intrinsic mass cannot be inferred
from the original price alone.

## Scope of the price

The model chooses the charge alphabet, the contact phases
and the matched opposite middle block. Motion measures a
frequency difference. A permanent offset proportional to
charge cancels in that difference, in the neutral source
and in a transfer between contacts with the same offset.
The [control](test_bank.py) shifts the addition price while
preserving the motion. The whole-route Hamiltonian, coherent
controller, supply and comparison clocks are supplied.
Neither a physical momentum scale nor a universal speed or
the wider predictions of the registered candidate follow
from the bridge multiplier. No candidate grade, OpenWave
package or pin changes.

## Reproduce the comparison

From the repository root with the model environment, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.active_recoil
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.active_recoil
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/active_recoil/Reading.lean
```

[JSON generator](__main__.py) · [Receiver checks](test_bank.py) ·
[Forecast checks](test_reader.py) · [Scalar identities](Reading.lean)
