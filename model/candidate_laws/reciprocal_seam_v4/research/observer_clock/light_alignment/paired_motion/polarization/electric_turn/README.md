# Can a charge detector see the sign of a full turn?

**Yes, on the two resting modes of the polarized array.**
Both readers use the position of a charge, its free motion
and scalar switches. They can turn the charge without ever
addressing a tag separately. After a turn the price against
storage still lies between .0277763 and .0277794 radians per
matched count. The response is anisotropic on the reconstructed
chart. Treating its axes as equivalent fails a reserved test.

[Plan](PLAN.md) · [Spatial prediction](SPATIAL.md) ·
[Turn and work](READOUT.md) · [Replay](experiment.py) ·
[Tests](test_electric_turn.py) · [Scalar proofs](ElectricTurn.lean)

A [neutral calibration](ROTATION.md) sets the directions
and transfer strengths before the charged release. It
predicts six new rotation comparisons at each home and
bounds the error for every direction of this apparatus.

An [independent pulse reading](CUBIC.md) uses neither
the storage clock nor a stationary input price. Its
first and third moments give the symmetric gap between
.0277772 and .0277784 radians per matched count under
the stated phase and counting conditions.

## 2a · What reaches the charge counters?

Use the [filled release](../README.md) at Level 202 radius 3000,
run `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses optical comparisons. Home
1597151106 uses signed arrivals. Each reconstructs the
11778 bookings and 56458 moves. The archive supplies those
comparisons. The controls and charge counts below are simulated
follow-ups on the changed construction. Both homes use
matching local release and stop records.

Send one additional lower from the store into the two
constant B modes in an equal mixture. A phase ramp on
position, one free count and the inverse ramp give a
small current into the A modes. Interfere opposite ramps
and combine three measured currents. Return all spectator
occupations by reversing the experiment after exchanging
the output with a spare pair. Two such exchanges give
a turn on the resting charge. The [earlier apparatus](../TURNS.md)
addressed individual directional transfer terms.

| Difference from idle, or between orders | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| One half turn X | .5000009 | .4999980 |
| Two X turns, failures to see the sign | 6 | 0 |
| Two Y turns, failures to see the sign | 0 | 5 |
| XY against YX, failures to see the sign | 12 | 10 |
| Four X turns, difference counts | 33 | 0 |
| Price after X | .0277764 to .0277794 | .0277763 to .0277793 |

Each count row uses 2³⁸ trials at each home. The first
row gives a fraction. The last uses a separate six-count
comparison with the store. A [bound from the counts](READOUT.md)
puts the two half turns within .00027 and .00129 in
operator norm of perpendicular spinor half turns in one
basis. This inference assumes repeatable unitaries on
the returned doublet. A commuting control passes both
individual sign tests and fails the order comparison.

Filter two additions at the same bearing and mix their
paths. Neither home saw two accepted charges leave by
the same output. Opposite filters gave about .125 of
all trials at a common output. Keeping a distinguishing
source label also gives .125 for equal filters. Both
homes count refusals. The occupied exchange rule of the
array enters this prediction.

## 2b · Do the two spatial descriptions agree?

The readers agree on three independent responses. On both
charts the response cosine between Y and Z is about −.046
even when the phase gradient is halved. The three-axis
calibration predicts the three overlaps of the reserved
direction within .00074 after controlling the finite
gradient error. The Euclidean prediction misses each by
more than .025. The calibration refers to these charge
comparisons. It supplies no replacement for surveyed lengths.

## What does this establish about the electron?

The same paid excitation has a charge-only spinor test,
a two-charge interference test and a motion reading.
The law still supplies a directional two-slot transfer,
a filled preparation and the occupied sign. A two-level
internal system with the same response remains tied.
The experiment does not show that physical rotations
of all apparatus realize these commands, attach the
grading to spacetime, establish a universal clock scale
or determine a cost common to every stored and mobile
lower. The v4 [pair exclusion](../../../../../../openwave/rest_reference/branch_ratio.md)
continues to apply to its own two branches. The pulse
uses neither pitch as a momentum calibration.

## Replay

From the repository root with the [test dependencies](../../../../../../../../requirements-tests.txt)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.electric_turn
python -B -W error -m "$m.experiment"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```

The two counters use seed 2026120202, the home address and
stream 3. The full replay evaluates single-particle transfers
and bounds lifting them to the filled array. A separate
[dense replay](bank.py) follows all occupied columns on
three bookings. No full-size many-body array is stored.
