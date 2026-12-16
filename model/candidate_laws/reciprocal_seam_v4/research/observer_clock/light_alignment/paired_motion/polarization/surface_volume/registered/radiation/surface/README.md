# Can the same charge records come from a surface and a volume?

**Yes. A surface with a specified memory reproduces every
electric return of a three-dimensional layered field at
the measured gates.** Within the finite periodic family
the records distinguish different depths. The first
mathematical difference can precede a resolved difference
by more than sixty local writes.

The background matters for a sharp charge frequency.
In the flat continuation below, arbitrarily weak thermal
occupation removes every spectral line in the large
surface limit. The layered continuation retains a line.
Both have a line in the vacuum. These results concern
a charge held after delivery, with a prescribed free
charge factor. They give no lifetime for a moving charge.

The [owner charge test](../charge/README.md) adds signed
transfers between layers. Two readers separate stored field
energy from the cost of delivery. The lowest coupled branch
fails the common rest and recoil test on that construction.

[Settings](PLAN.md) · [Surface memory and depth](MEMORY.md) ·
[Continuum comparison](SLAB.md) · [One live transfer](LIVE.md) ·
[Distant charge readers](PANELS.md) ·
[Line criterion and proof](LINE.md) · [Closed spheres](SPHERE.md) ·
[Scalar identities](../Wake.lean)

With controlled access to the uniform boundary, [two
readers](SLAB.md) infer depth from their own electric
increments and predict the normal response of a slab.
On the registered gates a [live AB exchange](LIVE.md)
can distort the response. Recording A's charge and the
first electric change resolves three of four preparations
at the assumed precision.

The [expanded chart](PANELS.md) adds 637 signed owner rows
and two groups of distant holders. Each group can recover
the final charge change at write eleven. Both field
extensions give the same response there. Repeating the
thermal test with all 1,182 rows preserves its result.

## What do the two holders compare?

Use [the held lower](../HELD.md) and its parked control.
Observer 0 at 1597151118 and home 1597151106 compare
the preparation, signed gate changes, field stops and
return probabilities. The gates in positive order are
AB = (1597177764, 1597177784) and R = (1597177413, 1597177458).
Test AB, reversed R and their joint drive. The current j
on the two links is (1,0), (0,−1) or (1,−1). Count field
writes from delivery. Each holder can read the opposite
sign at the other end of the same exchange. Neither the
registration length nor the sphere level measures time.

Use `20261203-electric-seams-v1`, Level 202, radius 3000,
seed 2026120202, shot zero, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [signed rows](../../../../../../../../../openwave/row_26/rail_flux.json)
have SHA-256
`6236176755ea7648bbc37a6c70cabfb46d233137b1fc6bc2abf1d2976477eb7d`.
The rows supply local geometry. Extended field histories
are calculated on replicas. No archived detector there
measures the chosen thermal background or the far side.

Give the first owner of AB the triangle (0,0), (1,0),
(0,1). Across each side reverse its order and reflect
the opposite corner. The [unfolding](plate.py) agrees
on all cycles of the 545 triangles. It identifies 313
vertices, 857 distinct links and 103 absent links.
Identify the two vertices of every absent link for the
field calculation. The 123 complete faces have all
203 of their elementary areas. A duplicated edge counts
with multiplicity. A loop carries zero circulation.

* On the plate keep the triangular field and enroll
  every unknown link.
* On the layered control retain this plate and add
  triangular layers. Suppress both perpendicular links
  at each of the 313 central vertices. Use area equal
  to degree over six before merging. The field step
  has the same signed incidence rule with this changed
  geometry. No new direction enters a measured triangle.
* On a complete Level 5 sphere place the same observed
  links across two adjacent base triangles. Enroll the
  rest, or draw two independent ballots per potential
  link with seed 2026120202 and enroll on two successes
  of probability 15/16 each. This seed labels a control
  draw. It does not reconstruct the Level 202 exterior.

The measured incidence block, areas and source columns
on the first two constructions agree exactly. The signed
electric differences through write three agree with the
[native exchange](../load.py) on all four to 10⁻¹¹.

## What changes at late stops?

At each stop k use yₖ = jᵀEₖ/3 relative to parking.
For each of two memory settings form the
[measured response](../EXTERIOR.md), then difference it.

    z(v) = exp(−2 asinh(√v/6))
    R(v) = ‖j‖² − (1−z) Σ zᵏ yₖ
    S(v) = [R(v)−R(2v)]/v

The record has 1,152 entries from k = 0. Use v = 1/256
and absolute resolution 10⁻⁸ on each yₖ. The tail and
reading errors together contribute less than .00000515
to S on each row, before rounding this table. The
[direct solves](returns.py) lie in these intervals.

| Exterior | Addition | Withdrawal | Joint |
| --- | ---: | ---: | ---: |
| Plate, side 32 | .113180 | .091800 | .242927 |
| Layered, side 32 | .096849 | .081524 | .191491 |
| Sphere, other links enrolled | .133978 | .104553 | .308530 |
| Sphere, other links by ballot | .124967 | .099354 | .281186 |

For the [reserved size comparison](https://github.com/FloatingPragma/observer-patch-holography/commit/7c1edbdf94ffdfc7740d35fd2c951c5f0b968e52)
take v to zero **on each finite box**. Periods are equal
in every available direction. The predicted larger
increase on the plate holds for all three drives.

| Side | Plate, addition | Withdrawal | Joint | Layered, addition | Withdrawal | Joint |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | .117663 | .094681 | .256322 | .098556 | .082755 | .196315 |
| 48 | .134071 | .104865 | .308251 | .099625 | .083420 | .199709 |
| 64 | .145787 | .112116 | .345365 | .100149 | .083746 | .201378 |

The [infinite calculation](LINE.md) takes the size limit
first. A large S at fixed resolution alone cannot
establish loss of a line. The charge, the field and the
construction of the comparison clocks have separate
premises. No observer has inferred an electron species
or a physical mass from these records.

Use the [parent commands](../../README.md) with
`radiation.surface.certificate`, `radiation.surface.returns`,
`radiation.surface.memory`, `radiation.surface.slab` and
`radiation.surface.live`, then `radiation.surface.panels`.
The [geometry tests](test_surface.py)
and [memory tests](test_memory.py) include the two small
depths, reversed orientations as a failure control, and
an independent modular check. The rounding budgets assume
the specified absolute reading errors. No interval proof
of the floating point arithmetic is supplied.
