# What does one delivered charge cost?

**L and R each measure about .7854 phase units per local count.**
The work of a full delivery agrees with a separate interference
clock and three comparisons of moving signals. These are simulation
readings above a particular store in a proposed two-lane guide.
The value depends on the apparatus. It cannot identify an electron.

[Question before sampling](PLAN.md) · [Frozen tests](FORECAST.md) ·
[Law, preparation and work](LAW.md) · [Detector and uncertainty](READINGS.md) ·
[Scalar lemmas](Reading.lean)

## Which readings agree?

L adds a lower from a store to a filled guide. R removes a lower
into an empty store on a separate copy. In a third preparation the
store stays empty and the guide transfers one lower between banks.
Each observer counts continuing records after their own matched
release. Each compares the same port bookings on fresh trials.
Intervals enclose the replay after outward rounding.

| Transfer | Guide work | Store work | Net per eligible input | One-count clock |
| --- | ---: | ---: | ---: | ---: |
| Addition | 3.1398 to 3.1432 | −2.3563 to −2.3560 | .78355 to .78709 | .785384 to .785416 |
| Vacancy | −1.5724 to −1.5690 | 2.3560 to 2.3563 | .78365 to .78718 | .785383 to .785415 |
| Both | 1.5691 to 1.5725 | −.00008 to .00008 | 1.56907 to 1.57253 | 1.570780 to 1.570811 |

The unit is one radian per matched exposure. Each observer
calibrates independently with a neutral tag and a colour field
increment. The scale never uses a measured particle mass. In
the registered phase convention one such unit costs six work units.

* **Motion.** At waves 2, 4 and 6 all six inferred rest intervals
  lie inside .78535 to .78545. The two work readings and the neutral
  gains predict all 60 reserved fringe differences. Suppressing
  the turn on the second bank during exposure breaks all 60.
* **Arrival.** A disturbed delivery gives 512 successful position
  predictions from comparisons at count five. Keeping only the
  occupation means misses 490. The receivers resolve charge changes
  of −3.015 to −2.985 and +2.985 to +3.016 in thirds at count 26.
  All 128 signed local field comparisons agree with the predicted
  excesses. The twenty face readings on each guide separate the
  lower from a colour with the same gap.
* **Cost of the instrument.** One extra terminal field link per
  guide seat changes the two clock prices to .868717 to .868749
  and .702047 to .702079. The pair stays at 1.570780 to 1.570811.
  For an addition the sum of absolute work over 33 switches is
  about 199.78. The net price assumes reversible accounting.
  The source construction and heat losses in reset lack a
  separate measurement.

## Where does the identification fail?

[Exchange](exchange.py) gives a relative sign on two recovered
copies. The occupation rule supplies it. The two modes at the
lowest price admit anticommuting guide operations, one of which
moves the observer's cell. All cell-preserving linear symmetries
of this guide commute. [The argument](READINGS.md#can-the-two-modes-carry-spin)
rules out a local spin interpretation within that class. A
calibrated spatial rotation of the physical apparatus could act
on the cells too. The one-dimensional guide has no such test.

These results motivate a comparison with actual rotations of
noncollinear arrival records and an independent price for
preparing the guide. Repeating the same position tests cannot
resolve either question. No physical unit conversion, particle
assignment, OpenWave mark or change to the registered law follows.

## Replay

From the repository root run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.two_lane
python -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/two_lane
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/two_lane/Reading.lean
```

Append `--raw` to the first command for all marginal counts and
the withheld comparisons. The generator uses independent
synthetic binomial samples at each detector. The mathematical
work checks, full mode vectors and reversal errors are diagnostics.
The [price reader](reader.py) takes only the recorded counts,
instrument sizes and settings.
