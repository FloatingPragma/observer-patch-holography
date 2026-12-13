# Can two turns aim a signal without leaving a charge behind?

[A distant listener](flight/README.md) reads both inputs after two free comparisons. [Three other listeners](range/README.md) compare the areas spanned by the two signals after one comparison.

**Yes for electrical signals.** On a charged copy at 38077–38078,
observer 1360103643 selects two closed routes. All source labels
return to their initial owners. The preparations leave every contact
of observer 1360103510 unchanged until release. One comparison later
the listener distinguishes two independent changes. Taking the first
turn once and the second twice makes one of the three readings vanish
exactly. The other two change by −1/6 and +1/6. The sender can
distinguish a reply from a blocked attempt at count two.

**Do these readings measure the direction of light?** Five choices
of the turns exclude six ways of reading the signals as launch and
arrival bearings in the [spherical test](../local/FLIGHT.md). Even
choosing both radial axes freely cannot reconcile them. The result
is specific to these readers. It does not exclude rays in a different
observer reconstruction.

[Design](DESIGN.md) · [Addresses and trials](record.json) · [Nine opening rows](extra.json) ·
[Reader](read.py) · [Angle calculation](angles.py) · [Scalar implications](Bearing.lean) · [Tests](test_beam.py)

## Why move away from the original pair?

The [two-rim comparison](../echo/direction/pilot/README.md) at
77348–77458 resolves one independent exterior signal when the source
returns every charge and observers see no preparatory field change.
A check of **all 1,189 selected pairs** gives a related restriction
for the two rim supports with the field parked until release.
The catalogue selects pairs with a localized oscillation, so this
is a selection effect. The count gives no prevalence among other
pairs on the sphere.

Use the recorded signed incidence columns c and d of the two faces.
For the union of their listed rim edges the reader checks that both
columns close and the dimension edges minus vertices plus components
is two. Hence they span every electric shift on these edges that
restores each owner's charge. This follows by the [charge equation](../../../../../SPEC.md#electric-seams)
for differences and holds independently of the initial flux.
Start with zero magnetic difference. If the faces have a and b
corners, the reader checks for z = b c − a d that

    Cᵀ z = (t, −t, 0, …),       t > 0.

Since their areas are a/6 and b/6, applying C A⁻¹ Cᵀ to z gives
6t z/(ab). The free field rule therefore keeps the electric part
proportional to z and the magnetic flux on those two faces for
every count. It gives zero on all exterior electric contacts and
exterior faces. Only **one** independent combination can escape.
This also covers the 17 unequal pairs. It does not cover waits
during preparation, residual local charges, general coherent
launches or added edges. The [pilot proof](../echo/direction/pilot/README.md)
treats preparatory waits separately at the first charged patch.

## A source and a receiver on opposite sides of the charged cut

Use [38077–38078, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0),
release `20261203-electric-seams-v1`, run `level202-r7904`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The addresses, openings and labels are archived. The exchanges,
field comparisons and supplied sharp relay are simulated follow-ups.
Use c2, c3 and c6 of the [specification](../../../../../SPEC.md#declared-construction).
Count free comparisons on the continuing record of the sender
starting at release. Bookings park the field. A physical turnaround
would have to be measured and subtracted.

Prepare [the second cut](../cuts/README.md) on every copy, including
the outside exchange before charging. The sender is outside the cut,
the listener inside it. On faces **38129** and **38130** use the same
direct link 1360103642–1360103643. Exchange those two stocks, then
transpose them back along the other five edges, restoring all
intermediate stocks. Each turn takes ten full exchanges. Its reverse
changes the sign. Check every label and its owner, including equal
labels. Both turns cost 3/2 on the opening reference and differ from
the idle copy by a circulation of magnitude three in electric thirds.
They have no net charge change at any owner. Neither path uses a
receiving contact. No source booking follows release.

Use outward signs at each owner. At 3643 read taps 34, 36, 134 at
release. At 3510 read 1, 2, 35 after the first free comparison.
The common prefix is 136010. Subtract the idle comparison on the same
charged preparation. Its first readings at 3510 are −1/12, −1/39,
−139/156. The three differences at each station sum to zero.
The turn numbers u and v determine the two triples

    S = 3 (−u, −v, u + v),
    R = (−13v, 4v − 8u, 8u + 9v)/156.

| Turns | Sender S | Listener 156 R | Isolated work |
|---|---|---|---:|
| 1, 0 | −3, 0, 3 | 0, −8, 8 | 3/2 |
| 0, 1 | 0, −3, 3 | −13, 4, 9 | 3/2 |
| 1, 1 | −3, −3, 6 | −13, −4, 17 | 7/2 |
| 1, −1 | −3, 3, 0 | 13, −12, −1 | 5/2 |
| 1, 2 | −3, −6, 9 | −26, 0, 26 | 17/2 |

The two single readings predict all three mixed ones. The first rim
meets face 38070 twice. The second meets it once and face 38076 once.
The one-step change from the added electric shift e is −C A⁻¹ Cᵀ e/9.
The two faces have areas 13 and 4. This gives R directly. All faces
incident on the requested taps are covered by the [patch](../../../../../particles/observer_census/free_field/rest_term/README.md).
The calculation uses only their signed edges. A same-face bridge
contributes zero. No remote boundary condition enters either leg.

## Who sent the reply?

On fresh trials 3510 triggers if either of the first two absolute
differences exceeds 1/39. A first-tap-only threshold of 1/24 misses
the first turn. The two-tap threshold separates all five launches
and both reversals from the idle copy at errors strictly below 1/39
per difference. At the first signal use one closed turn around
38077 via tap 2. The reply restores the stocks. Compare the same
launch with this relay blocked. There is no difference at 3643
until the next free comparison. The outward change at **count two**
is (1/39, −1/39, 0). Delaying the turn by one gives the same first
change at three. The first contact alone detects the reply below
1/78 error in its difference. The signal emitted on the return need
not retrace the incoming path. The relay tests identity and timing.

These are exact simulated readings on matched copies. A sharp
controller is supplied. The error limits specify required precision,
without asserting quantum single-shot sensitivity. Thresholding
differences on matched trials needs a repeatable blank or a second
copy and a calibrated comparison. An unknown variable background
or a later action that changes the relay waveform requires new controls.

## Can a rotation turn these triples into physical bearings?

For a direct ray on fixed stationary spheres in a static spherical
vacuum, conservation of angular momentum and energy gives
sin²β = D sin²α, with one D > 0 across directions. See the
[outer bearing calculation](../local/OBLIQUE.md). It holds in
either order of radii. A direct crossing requires a nonzero radial
component. Light direction and electric polarization are distinct
comparisons. Here we **test** identifying directions with specific
readouts.

At each station use the balanced plane of three contact changes with
the equal weights of the quadratic work. Normalize a nonzero vector
in that plane. Allow an arbitrary fixed isometric embedding of the
plane in a three-dimensional sky, a separate unknown normal at each
end, any common gain per reading and any reversal of sign. At launch
use S, its component squares with their mean removed, or the
mean-subtracted loss of squared signal from release to the first
free comparison. At arrival use R or its component squares with
their mean removed. The square readings refer to the **differences**
from the blank. They measure the distribution of the added signal.
They make no assumption of absolute Gauss-balanced work or a
physical momentum current. These six choices were examined after
seeing the signed signals.

For each proposed vector x put cᵢ = xᵢ²/‖x‖² − 1/3. Let p be the
unknown projection of the radial unit vector into the same plane,
so p₁+p₂+p₃ = 0. The [scalar identity](Bearing.lean) gives

    cos²α = ‖p‖²/2 + 3(p₁²−p₃²)c₁ + 3(p₂²−p₃²)c₂ .

Use the analogous formula at the other end. The sine law is thus
one homogeneous linear equation in the five coefficients multiplying
(1, c₁, c₂, c′₁, c′₂). Five launches supply five rows. For each of
the six pairs the [exact inverse check](angles.py) gives full rank.
For S and R the determinant is 4329/3299198. All six inverse maximum
row sums are below 81. An absolute error below 1/324 in each
**normalized coordinate** preserves full rank by the geometric
series bound, since each row has four variable entries.

Consequently both triples of squared normal components must each
be constant. Three numbers of equal magnitude summing to zero
must all vanish. Every direction would graze its sphere. That is
incompatible with the tested crossing. Lean checks the implication
from the supplied rank condition and common angular law. The
[controls](test_beam.py) check a rotated detector and a nontrivial
sine ratio of 2/3 using known bearings. The exclusion applies only
to these detector maps, gains and geometric assumptions. The other
patch's [signal distortion](../echo/spectrum/README.md) gives a
separate test of identifying delay by a copied waveform.

## Replay

From the research checkout with its Python environment and Lean,
omit `--full` for offline checks.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/beam
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.beam
python3 -B -m "$m.read" --verify --full
python3 -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Bearing.lean")
~~~
