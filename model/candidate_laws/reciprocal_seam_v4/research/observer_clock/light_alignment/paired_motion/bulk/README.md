# Can motion and three local pairs predict one electric price?

**Two homes recover about .00926 radians per matched count
on a periodic extension of the paired readings.** They can
infer the price from moving fringes alone. In a separate
experiment they can predict it from the electric bills
of three nearby opposite pairs. A change to the electric
routes gives .01319 and passes the motion test too.
The paired survey contains neither set of bills.

[Design](PLAN.md) · [Geometry and field](FIELD.md) ·
[Work and clocks](CLOCK.md) · [Angular response](TURN.md) ·
[Replay](experiment.py) · [Tests](test_bulk.py) ·
[Scalar identities](Bulk.lean)

## Which readings come from the screen?

Use the [two decoders, commitments and release conventions](../README.md)
of the Level 202 radius 3000 survey, run
`20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses the optical reconstruction.
Home 1597151106 uses signed routes. They align their bearings
and use the distance between reports 0 and 1631 as one length.
Each counts from its own release. Matching continuing counts
and the work calibration are apparatus choices. The two
decoders use the same registration.

They recover 56458 available moves. Completing all moves
allowed by displacement alone would give 85681. Of 11778
bookings, 933 have all 16 exits and none has complete
coverage to two steps. The [bounded release](../current/README.md)
depends on the boundary and fails a common recoil test.
Repeating a full neighbourhood at every booking defines a
different comparison. Its two planar addresses and its
field are supplied even where the survey lacks such records.
All field, motion and angular readings below are calculations
on this extension. No Collider detector output is implied.

## Which comparisons agree?

Use period 4096 along each primitive direction. An electric
route costs the calibrated two-contact price for a whole
transfer. Supply three parallel routes on a single change
and one on either kind of double change. Use independent
synthetic copies in the two homes. Intervals round out.

| Reading | Observer 0 | Home 1597151106 |
| --- | --- | --- |
| Single routes with both double counts fixed to one | [2.9919, 3.0073] | [2.9930, 3.0085] |
| Admissible integer triples with all counts free | (3,1,1) | (3,1,1) |
| Calculated price from those routes | .00926178 | .00926178 |
| Price from the moving comparison | [.0092472, .0092734] | [.0092487, .0092750] |
| Two-count standing meter | [.0092439, .0092772] | [.0092440, .0092773] |
| Predicted mixed increment in millionths | [66.71, 66.91] | [66.70, 66.90] |
| Measured mixed increment in millionths | [66.77, 66.85] | [66.75, 66.83] |

The same tests at 2048 give .00926005 from the inferred
routes. At both periods the changed field with one route
throughout gives only (1,1,1) in the dipole comparison.
The three-price discrimination is an additional analysis
of the comparison law. The [reserved tests](PLAN.md)
concern the moving estimate. The two electrical inferences
share the same square cost, reader gain and field reduction.
The motion inverse uses the specified clock. Their agreement
tests the internal construction.

The scalar phase commands elicit noncommuting responses
on the same moving tag. Its prepared port memories reverse
an exchange contrast. The apparatus supplies the label,
the phase coupling, the memory rule and the transport.
These tests cannot identify the carrier as an electron.
A shared calibration of clock and work against an independent
physical standard is absent. The positive angle construction,
periodic continuation and continuous electric adjustment
have no implementation proof on [native v4](../../../../../SPEC.md).
The isolated tree calibrations use that law unchanged.
No other v4 prediction transfers to this extension by that fact.

The [six-holder guide](../../../../../openwave/row_27/normal_focus.md)
on entry 1235 supplies a separate control. Its early charged
arrivals agree across distinct neutral preparations. Its
later readings also move on a control with the same source
profile. The [visitor comparison](../../../../../openwave/row_27/visitor_flight.md)
depends on which intermediate answers are recorded.
Here the two planar marks are available together, compatible
with the declared paired motions. The guide results supply
no such continuation or common optical calibration.

## Replay

From the repository root in the model environment

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion
python -B -m "$m.bulk.experiment"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.bulk"
```
