# Can each receiver measure the energy paid at the source?

**2a · Yes for the symmetric rest energy on a prepared guide.**
The measured phase, motion and neutral supply agree on both
sides of a reversible transfer. The agreement depends on the
ruler. Using a travelling colour signal in place of a local
contact excludes the original common speed. Matching the speed
to that signal passes the same tests and leaves the
[absolute scale exclusion](../SCALE.md) intact.

[Source test](PLAN.md) · [Work on every branch](WORK.md) ·
[Recoil calculation](RECOIL.md) · [Travel test](MOTION.md) ·
[Free propagation and controls](TRAVEL.md)

In the [two-sheet comparison](sheets/README.md) each
receiver recovers a hidden separation from colour
returns. Two moving work readings predict the debit at
rest. A [delay reconstruction](sheets/echo.py) predicts
eight reserved readings across the separation. A planar
model with enough internal modes gives the same records.

In the [localized release](packet/README.md) each
bank pays through a separate neutral store. Work at
two pitches predicts the third debit and the signed
arrivals in a distant box. Sharpening the work meter
reduces the contrast between the two receiving boxes.

In a [collision with a colour mark](scatter/README.md)
the receivers infer the speed and rest price together.
Two releases predict how often the mark reverses on
a third. Stopping during contact exposes the work
returned to the switch.

A [two-dimensional guide](PLANE.md) gives identical
answers to the axial and diagonal questions. Six
[additional settings](GEOMETRY.md) let both receivers
infer how many directions the response needs. They
distinguish the two guides while finding the same
symmetric price.

On the [six-home sign records](ECHO.md), two pairs
independently recover three response directions.
The proposed seven-clock test would exclude optical
planes of any constant curvature if the corresponding
round trips are established.

On the [registered colour survey](STATIONS.md)
four stations admit a curved surface. Five exclude
all simply connected complete surfaces of constant
curvature for those distances. Two receiver groups
decode the same [interior signal](INTERIOR.md) while
retaining readings that the three coordinates omit.
At H the [electric return](FORK.md) depends on the
aperture chosen at the other station. Two choices
share a field face with H. Their first returns
cannot calibrate a distance between point probes.

On a [separate spherical comparison](RIM.md) a rim
observer can recover the injected mass from bearings
and known increments of work. Two angular surveys
bound the [proper volume](VOLUME.md) for a fixed
free tracer. In a flat control a varying rest energy
reproduces all the same exit angles and times.

With [uniform launch sines](CLOCK.md), rim durations
recover the tracer's price even at zero bending
contrast. A carried clock distinguishes the two
volumes if its rate is independent of the tracer's
rest term. On the [ten-holder release](CURRENT.md)
two frequency increments exclude the required
relation between speed and energy. The discrete
response predicts the held half splitting.

## Who measures what?

S connects two neutral supplies A and B to two charged
banks L and R at a common booking. Success adds one lower
to L and withdraws one from R. Each receiver measures the
change against its own blank on fresh copies. They compare
the preparation, source flag, continuing counts from release,
cut setting and terminal bits. The clocks include waits and
are matched by construction. T = 2ⁿ counts belongs to that
comparison. The number n counts internal pairs. It has no
assigned relation to the sphere level.

* A and B each measure the price of their neutral supply
  against an idle port. The source spectrum matches the
  charged guide by design.
* L and R each measure a phase by interfering a single
  delivery with its moving copy. An independent experiment
  uses the change of occupation under motion without the
  interferometer. Neither reader divides a pair energy by two.
* The oriented electric test resolves −3 at L and +3 at R
  in thirds of the charge unit. The law supplies the charge
  table. A common fee per lower cancels in the source,
  phase and motion experiments. Its value remains undetermined.

The [reader](read.py) uses the detector counts, the settings
and bounds on the clock branch. The table shows L's phase
interval in radians per continuing count with a filled supply
and a uniform push. R has the same positive line within the
count bounds.

| Internal pairs | Lower bound | Upper bound |
| ---: | ---: | ---: |
| 8 | .0011505587 | .0011506143 |
| 16 | 4.49397 × 10⁻⁶ | 4.49420 × 10⁻⁶ |
| 32 | 6.85726 × 10⁻¹¹ | 6.85760 × 10⁻¹¹ |
| 64 | 1.59658 × 10⁻²⁰ | 1.59666 × 10⁻²⁰ |
| 128 | 8.65508 × 10⁻⁴⁰ | 8.65551 × 10⁻⁴⁰ |
| 202 | 4.58196 × 10⁻⁶² | 4.58219 × 10⁻⁶² |

Both source designs give agreement at all 24 comparisons
using the local contact. All 72 held diagonal readings
pass. A slower charged guide fails all 24 price comparisons
and all 72 predictions. When the travelling signal supplies
the ruler, the original speed fails all four price comparisons
and all twelve predictions in the separate free experiment.
The colour speed passes all four and all twelve.

## Which premises were supplied?

This comparison extends the [paired guide](../TRANSFER.md)
with filled bands, signed occupation exchange, powered
neutral ports and coherent mode selection. The graded rule,
spectral preparation, three axes, spin matrices, clock
matching and matched electric returns are choices. The
[registered v4 law](../../../SPEC.md) supplies a control
for neutral propagation. Its [three-home comparison](../../../openwave/row_02/recorded_transfer/monitored.md)
gives an order on detector responses. Identifying those
directions with the guide's physical translations would
require independent range and event comparisons.

These are synthetic count experiments. There is no archived
flight or laboratory calibration here. Even a Planck time
per count would put the lightest rest line above 760 keV
or below 440 keV at every integer depth. The comparison
therefore supplies neither an electron identification nor
its physical rest energy. It changes no registered law or
assessment.

## Replay

The first command includes both source designs and all
controls. The second includes the independent ruler and
the entry and exit work. The third compares the two
dimensions. The last two test the rim inference.
The raw output retains the
attempts, admissions and detector counts. Omit
`--raw` for the readings alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p" --raw
python -B -m "$p.spatial" --raw
python -B -m "$p.plane" --raw
python -B -m "$p.rim" --raw
python -B -m "$p.survey" --raw
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
