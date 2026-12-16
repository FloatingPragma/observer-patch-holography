# What does a second look at the same charge measure?

**Both homes get about .02778 radians per matched field count.**
The second look isolates a return probability of the added
mode even when other occupied modes change the first reading.
This works for any initial spectators on the specified paid
path if the source starts occupied and the detector resolves
first misses. It uses a reversible release and a projective
charge detector. The shorter transport also produces the
occupied exchange sign with unsigned contacts and voltages.

[Original experiment plan](PLAN.md) · [Path and work](PATH.md) ·
[Two readings](SHUTTER.md) · [Replay](experiment.py) ·
[Independent checks](test_paid_path.py) · [Scalar proofs](PaidPath.lean)

## 1 · What changed?

The [polarized array](../README.md) supplied a signed
operation on two occupied seats. Here each neighbouring
contact uses the [paid exchange](../../../../../work/PROOF.md)
of a lower and a vacancy. Two identical lowers stay put.
A sequence of four visits and a voltage implements the
required rotations in every inventory. This changes
[registered v4](../../../../../../SPEC.md). It requires a
funded ordered path, coherent controls, the earlier directional
transfer, frozen terminal loops and a paired spatial chart.

## 2a · What do the detectors record?

Use the [two reconstructions](../README.md) at Level 202,
radius 3000, run `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses optical readings. Home
1597151106 uses signed arrivals. Each recovers 11778 paired
reports and 56458 moves. The charge trials are simulated
follow-ups on those registrations. The replay records the
extract and contact digests.

Add one lower to a constant B mode on the filled reference.
Send it through two releases with a counted wait between
them. Read whether the mode is empty. In a separate experiment
keep this record, reverse the experiment on the same copy
and read the charge again. Compare the two choices of second
release. Use the fractions of first misses or the fractions
of those misses followed by presence. Both give the magnitude
of half the electric splitting, in radians per matched count.

| Reading at report 0 | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| First misses | .0277750 to .0277802 | .0277752 to .0277803 |
| Presence after a miss | .0277698 to .0277861 | .0277691 to .0277854 |

The first experiment was fixed before simulation. The
second follows the [continuing detector comparison](../../../../../../openwave/consensus/field_histories.md)
and was added after the initial run. It uses fresh counts.
It makes no continuum claim.

## 2b · Does the prediction transfer?

Fit at waits one and eight. Move to report 1631 on the
other tag. Calibrate only at zero wait there. Both homes
then predict the following fractions after eleven counts.
The ranges enclose both forecasts, rounded outwards.

| Event | Prediction | Observer 0 | Home 1597151106 |
| --- | ---: | ---: | ---: |
| Miss, forward | .462497 to .462523 | .462509 | .462511 |
| Miss, reversed | .046009 to .046028 | .046019 | .046019 |
| Presence after miss, forward | .892797 to .892914 | .892854 | .892854 |
| Presence after miss, reversed | .088783 to .088890 | .088839 | .088835 |

A .006 radian slip takes the reversed miss rate above
.04778. Replacing the disturbed copy with an untouched
outgoing copy before reversal gives presence with
certainty. Both changes fail. The [uncertainties](SHUTTER.md)
refer to the simulated count experiments. The two
reconstructions share one registration and law.

## What remains tied?

The same mode carries −3 in charge thirds, passes the
[exchange comparison](PATH.md) and has a measurable
electric splitting. The [electric minimum](../LOOP.md)
identifies its magnitude with the addition cost on the
uniform frozen preparation relative to the chosen store.
Changing allowed windings can change the lowest addition.
A common energy per conserved lower is invisible. The
path supplies an ordering and a two-slot directional
response. An internal doublet can still give these records.
Physical rotations of the complete apparatus, the relation
of the field counts to a laboratory clock and the identity
of the electron remain open. No OpenWave grade changes.

## Replay

From the repository root with the [test dependencies](../../../../../../../../requirements-tests.txt)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.paid_path
python -B -W error -m "$m.experiment"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```

The large replay evaluates the proved reduction. Small
experiments run the occupied paths explicitly. Each home
uses seed 2026120202, its address and stream 7 for the
exchange, 8 for first misses and 9 for the two readings.
