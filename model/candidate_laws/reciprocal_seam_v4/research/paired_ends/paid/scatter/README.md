# What can a neutral signal weigh?

**2a · Both receivers recover a charged rest energy and a
travel speed from two collisions.** A third launch tests the
outgoing directions and the work lost by the signal. Each
collision uses a single charge. The inference assumes a form
of the energy law. It needs neither a charged frequency
measurement nor a known charged speed.

[Design](PLAN.md) · [Contact and inversion](RECOIL.md) ·
[Reflection and terminal tests](PREDICTION.md) ·
[Count reader](score.py)

## What do L and R read?

L has an extra lower on a filled guide. R has a vacancy
on a separate copy. Each has a travelling neutral colour
mark and compares entry and exit on repeated preparations.
The mark can reverse direction and leave the charge in
motion. A switch can pay part of that cost. Both receivers
record the neutral clock, the switch and both outgoing
pitches. They compare results at matched counts from
their own releases, including waits.

The table gives rest energy in radians per T counts with
T = 2ⁿ for n internal pairs. Depth has no assignment to
sphere level. The intervals round outwards. The colour
estimate infers the charge's pitch by subtracting the
mark's pitch from the launch total. It uses separate
momentum counts and shares the clock and switch records.

| Pairs | Bank | Charged detector | Colour detector | [Separate work store](../packet/README.md) |
| ---: | :--- | :--- | :--- | :--- |
| 8 | L | .2944884 to .2946089 | .2944874 to .2946080 | .2945351 to .2945665 |
| 8 | R | .2944895 to .2946101 | .2944895 to .2946101 | .2945343 to .2945652 |
| 10 | L | .2944662 to .2945868 | .2944662 to .2945868 | .2945117 to .2945426 |
| 10 | R | .2944662 to .2945867 | .2944662 to .2945868 | .2945120 to .2945418 |

All four ordinary charged estimates put the speed between
.3535259 and .3535802 guide cells per count. The independent
[travelling calibration](../TRAVEL.md) agrees. The work
store uses that calibration and a different preparation of
the same branch. It supplies no data to the recoil fit.

## What distinguishes the alternatives?

* At depth eight L predicts reflection with probability
  .60534 ± .00923. The colour detector reads .6053401.
  Weakening the contact by a fifth leaves the rest
  readings compatible and changes the prediction to
  .52402 ± .00949. The detector reads .5240213.
* Reducing the rest coupling by a quarter moves the
  reading to about .22091. Slowing only the charge by
  a quarter gives a speed near .26517. The collision
  resolves the price even where the common speed
  assumption of the separate work experiment fails.
* Across both signs and depths all 16 interacting
  settings pass the withheld reflection, pitch and
  energy checks. All four bypasses give unresolved
  recoil. Stopping during the encounter distinguishes
  a paid switch from an omitted one.
* Selecting a reflected mark, both receivers distinguish
  the two charge signs. They also distinguish coherent
  turn order from an erased record and two identical
  deliveries from independently tagged arrivals.

## Which premises are supplied?

The measurements are synthetic. The construction adds
a filtered contact, a neutral frequency branch, a filled
reference with graded occupations, a spin port and a
coherent clock comparison. The exterior stays compensated.
The unitary accounts for energy during release and capture
of the interaction. The apparatus that prepares the modes,
implements the filters and resets the readers lies outside
that balance. A common fee per lower is unobservable here.

The axial motion can be implemented on a line. The turn
test uses the supplied axes of the guide. Nothing in these
recoil records establishes three spatial dimensions, a
physical clock or an electron identification. The
[absolute exclusion](../../SCALE.md) applies to this
rest coupling. The [v4 calibration](../../../../openwave/row_23/flow_vertex.md)
does not implement the added contact on the registered
schedule.

## Replay

The first command includes all 20 preparations and the
detector counts. Omit `--raw` for the readings alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.scatter
OPENBLAS_NUM_THREADS=1 python -B -m "$p" --raw
OPENBLAS_NUM_THREADS=1 python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
