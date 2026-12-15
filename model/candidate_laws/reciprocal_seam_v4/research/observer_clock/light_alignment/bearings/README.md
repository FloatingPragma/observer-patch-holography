# What volume can a screen of receivers reconstruct?

**Three slow electric modes give a closed surface enclosing
4.129216 ± .000140 cubic RMS radii.** Either of two receiver
pairs predicts the slow readings of other homes. The
unfiltered responses require more directions. The first
arrivals also rule out a simple interpretation of the
reconstructed coordinates as a ruler for signals.

This is a finite construction of a three-dimensional
description from shared records. It specifies how to
choose the band, locate the surface, and assign an interior
by straight segments from its centre. Agreement does not
require that choice of interior. A screen calculation
produces the same records without any propagation inside.

[Question](PLAN.md) · [Mesh rule](SURVEY.md) ·
[Graph and volume proof](VOLUME.md) · [Independent clocks](CLOCK.md) ·
[Calculation](reading.py) · [Controls](test_survey.py) ·
[Scalar checks](Bearings.lean)

## Which observers?

Use the Level 4 registration of `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [archive reader](../pair_source/loops.py) supplies
the wiring. These are fresh releases on the separate
[continuous field construction](../../../../openwave/joint_field/ACTION.md).
Each of the 5113 holders can report its own enrolled
ports. Two reports on the same link have opposite signs.
Use ascending address order for the comparisons.

Use the [signed pulse procedure](../pair_source/PULSE.md).
At each tested link compare a local electric change with
its omission on matched copies, with equal incoming flux
and the compensating sources held after release. Divide
by the signed change. Surveying every link assumes a
calibrated source at every address. The two
[charged contacts](../joint_price/README.md) instead
supply full writes of magnitude three in thirds.
Count continuing records locally, waits included,
with an agreed appointment and one free field visit per
count. The matching of visits, linear response and
stable gains are premises. No proper duration is assigned.

## When do three components help?

Take the drop from release to the next reading. Ask for
vectors whose dot products reproduce the signed drops
at each pair of ports. Count a reciprocal pair only once.

| Homes joined in order | One home | Two | Three |
| --- | ---: | ---: | ---: |
| 1207, 1204, 1192 | 2 | 3 | 4 |
| 1197, 1189, 1210 | 2 | 3 | 4 |

For the first nine nonzero frequencies, select the group
below the largest adjacent frequency ratio. The break is
between .055275 and .091380 radians per matched count.
There are three modes below it. Under that restriction,
each pair of homes recovers all three directions. Cross
readings with those homes predict the square of readings
between the other nine enrolled survey links, including
the other path. The [clock test](CLOCK.md) holds out
that square and a further lag of 21 counts. The two-axis
fits miss a late reading by over 7 × 10⁻⁹. The three-axis
fits have maximum error below 3 × 10⁻¹⁴ on the numerical
replay.

The [signed graph reconstruction](VOLUME.md) uses the
first drops at all ports. It recovers 1678 nodes with
no input face labels or positions. The three coordinates
are the integrated differences on that graph. A closed
triangulation needs a choice about five nodes with only
two neighbours. Treating every three-corner report as
a distinct face gives overlapping triangles. Keep those
five nodes in the response and omit them as mesh
vertices. The remaining 3342 triangles have one sheet
around the inferred centre. The volume bound refers
to that mesh, with the full survey fixing the length unit.

## Does this volume give a signal ruler?

Try the midpoint of each measured difference as its
aperture, with time nondecreasing in the straight-line
distance between midpoints. Allow a separate monotone
function for either source, including its launch delay.
Also allow a fixed delay at each receiving aperture.
Read the first arrival in common ordered bins. Use Y on
1192–1195 and Z on 1205–1213. These settings were
selected by searching the calculated arrivals for
a reversal. The distances use the unscaled coordinates
of the volume proof.

| Source | Distance to Y | Distance to Z | First Y | First Z |
| --- | ---: | ---: | ---: | ---: |
| 1207–1204 | .004409 | .002704 | 1 | 2 |
| 1197–1189 | .002854 | .004601 | 2 | 1 |

The first source would require a shorter delay at Y.
The second would require a shorter delay at Z. The
distance order survives the coordinate errors. The
first-stop nonzero magnitudes are 1/9. Both delayed
responses have magnitude above .014 at count two.
Use a threshold .007 with report errors below .006.
The [two shears](reading.py) give the table directly.

The exclusion applies to those point apertures with
stable offsets and the specified distance. Extended
apertures, direction-dependent delays and other
connections to proper distance remain possible.
The [aperture test](../../../../openwave/row_27/aperture_clock.md)
and [volume comparison](../../../../openwave/row_26/sky_volume.md)
use different preparations. Neither supplies a physical
clock or a metric for this reconstruction.

## What does a charge change?

The slow responses identify both single moves among
6789 possible links, including their signs, given a
known write magnitude. They resolve a small part of
the transverse work. A static gradient field gives zero
on every slow channel. The [clock and work tests](CLOCK.md)
therefore separate a measured change from a stationary
price. Giving these three coordinates to a
[two-component signal](../carrier_test/README.md)
would require a measured correspondence between its
analyzer axes and these directions. The calculation
gives neither a spatial spin nor a free rest energy.

## Replay

From the repository root in a POSIX shell

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.bearings
python -B -W error -m "$m.reading"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
