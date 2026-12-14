# Does the electric work of one lower travel with it?

**Two observers resolve .007592 phase units when they activate
one return on a charged link.** A changes the exposure and reads a
phase. B measures the electric field and two exchange signs on fresh
copies. The upper, with the same spatial response, costs zero at
this resolution. The result belongs to a proposed change to
[Reciprocal Seam v4](../../SPEC.md).

| Simulated comparison at zero initial field | Lower | Vacancy in a filled pair |
| --- | ---: | ---: |
| Work relative to the parked stock | .007514 to .007767 | .007486 to .007737 |
| Phase against a matched reference | .00759125 to .00759188 | .00759108 to .00759171 |
| From neutral, colour and turn calibrations | .007531 to .007652 | .007531 to .007652 |

One phase unit means one radian per matched receiver count,
equivalent to six v4 work units. The intervals are rounded.
The [instruments](CONTACT.md) share a 99% simultaneous count
bound. They refer to accepted preparations, including an
explicit account of rejected branches. No laboratory value
or particle mass ratio enters the calculation.

**The reading fails as a measure of inertia.** On an ordinary
route the energy difference between the active and parked guide
depends on the route. An exchange that carries both ends of the
return preserves the difference exactly. It also makes every
trunk position record independent of the internal price. The
[guide test](GUIDE.md) proves both statements on their specified
domains. A charged internal clock remains a viable explanation.

## What do the observers compare?

* **1 · Substrate.** A home and a tip share one electric link.
  The [changed contact](tip.py) mixes two directions of a
  five-step chart turn. Both material positions retain their
  own electric readings. The same turn and electric law give a
  spatial doublet at the bottom of the charged spectrum.
* **2a · Observer measurements.** A and B book the same release
  and record opposite outward changes of three in charge thirds.
  C receives a lower after a variable wait. D prepares two filled
  holders next to two empty ones. D keeps all six terminal words,
  including the transfer of both lowers. [The prediction](TRANSFER.md)
  uses A and B's single-link data and passes all 18 terminal checks.
* **2b · Shared records.** A through D compare preparation labels,
  local counts between the named operations, the two copies of
  each cut and the terminal reports. The domain is these booked
  links and the finite guides. A count is a calibrated visit on
  the receiver's instrument. No common origin of time or inferred
  distance between holders is used.

The charge, turn and exchange tests use the same material input.
The fork requires a separate routing operation. Activating the
contact is an intervention on the apparatus. Neither an isolated
electron identification nor preservation of all other v4 readers
follows. These experiments carry no OpenWave grade.

## Reproduce the comparison

Run from the repository root with the v4 test dependencies.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.charged_tip
python -m pytest --pyargs model.candidate_laws.reciprocal_seam_v4.research.charged_tip
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/charged_tip/Reading.lean
```

The [replay](__main__.py) emits probabilities, seeds, counts,
work accounts and controls. The samples are simulated draws from
finite outcome laws. The [Lean identities](Reading.lean) cover
the scalar steps, with the matrix arguments and observer
interpretation given separately.
