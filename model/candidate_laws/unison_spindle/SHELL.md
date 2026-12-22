# Can one event reach every affected observer?

[Replay write 62](https://floatingpragma.ai/experiments/spindle-shell.html) ·
[Download the settled records](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle) ·
[What sets the scale?](SPACING.md)

**2a · Observer measurements.** In L2-6093 at active write 62,
homes 145 and 156 compared −3.65164 with 1.19304 on seam 101.
Observers 0 and 319 can verify that comparison and the local load
reports after delivery. In a controlled replay reverse this one
decision at the same opening loads and keep all other comparison
bits. Thirteen homes would write different codes. Here are two.

| Home | Recorded triple | Predicted with the decision reversed |
|---|---|---|
| 43 | 40, 40, 28 | 40, 40, 40 |
| 319 | 10, 10, 12 | 10, 10, 0 |

Each code gives both incoming and both outgoing loads at a contact.
The three codes follow that home's slot order. Only the middle
column is a measurement. [Recompute both branches](remote.py) ·
[Receipt and bounds](remote.json)

**2b · Shared comparison.** Give a single fresh decision the whole
write to reach the reports that depend on it. On a proposed de Sitter
sky it can reach the selected pair, 145 and 154. Even the closest
points of patches 43 and 319 are too far apart. This fails a necessary
test of the proposed placement and timing. It leaves open a different
assignment of the reports to events or a different clock.

**Clock control.** A [fast alternative](WINDING.md) fits the travel
budget with extreme redshift and arranged routes. Counting the
recorded signs alone cannot reliably distinguish it from the
ordinary branch used below.

## What does the reconstruction borrow?

Start from the [clocks and echoes proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1829).
For a regular static round survey with areal radius $r$, the two
independent readings that would select de Sitter radius $R$ are
the clock rate $N^2=1-r^2/R^2$ and the central round trip
$2R\,\operatorname{artanh}(r/R)$ after removing turnaround time.
Here and below light speed is one. **We assume these relations to
test their predictions.** The delivered packet contains no direct
measurement of either function on a family of shells.

* Place the $F=320$ home reports on one round angular shell. Keep
  the **total** [gauge area](SPACING.md). Give each home the direction
  of the normalized sum of its three unit vertices in the
  [round chart](../../archived_laws/unison/round_screen/geometry.py). This replaces
  the earlier flat distance inside a parent face.
* Let $P$ be the shell's local period. Equating areas gives
  $a=r/P=\sqrt{3\sqrt{3}F/(16\pi)}\,L/P$. The ordinary gauge
  calibration $p=1/9$ gives $a=8.13385$.
* Use the [Spindle hand](CLOCK.md) with its supplied reference
  proportional to $3^{-G}$. The low angle $x$ gives modular
  increment $x/\log 3$. Try the [modular conversion](../unison_loom/MODULAR_CLOCK.md)
  $\kappa=2\pi x/\log 3$ of central static time in units of $R$.
  For $x=\pi/6$, $\kappa=2.99457$. Assign that increment to each
  aligned label. Central proper duration is $\kappa R$ and shell
  proper duration is $P=N\kappa R$. The signs test the turn. The
  redshift and alignment remain hypotheses.

Put $S=\kappa a$, $\chi=\operatorname{asinh}S$. Then $r/R=\tanh\chi$
and $N=1/\cosh\chi=0.04102$. This describes stationary addresses
under a chosen redshift. It establishes neither recession of free
bodies nor the physical growth of an observer's surveyed region.

## One source, three questions

In the static metric, divide spatial lengths by the lapse to get
light travel time. Substituting $r=R\tanh\chi$ gives the optical metric
$R^2(d\chi^2+\sinh^2\chi\,d\Omega^2)$. A shell direction $n_i$ has
unit hyperboloid coordinates $(t,S n_i)$ with $t=\sqrt{1+S^2}$.
For two points $(t_i,X_i)$ and $(t_j,X_j)$ the delay in writes is

$$
\operatorname{acosh}(t_i t_j-X_i\cdot X_j)/\kappa .
$$

Find the vector $v$ nearest to zero in the convex hull of the target
directions. Write $c=|v|$. [The calculation](shell.py) stores two
or three supporting directions and nonnegative weights summing to
one. It verifies $v\cdot n_i\ge c^2$ with equality on the support.
For any source the largest hyperbolic cosine of its distances is at
least the weighted mean on that support. The mean is minimized at
$(t,Sv)/\sqrt{t^2-S^2c^2}$ by the reverse Lorentzian Cauchy inequality.
There the largest value equals the mean. The best possible delay is

$$
\tau=\operatorname{asinh}(S\sqrt{1-c^2})/\kappa .
$$

The corresponding flat delay is $a\sqrt{1-c^2}$. Confining the
source to the shell while still allowing light through the interior
gives $2\operatorname{asinh}(S\sqrt{(1-c)/2})/\kappa$.

Use the 226 [paired choices](patches.json) from the four L2
histories. Each question gives the target list before optimizing
a common source. Results count writes, including repeated seams.

| Reports to reach within one write | Centre positions | Full patches, same source | Extra fits after moving source | Too far | Undecided |
|---|---:|---:|---:|---:|---:|
| Two selected homes | 218 | 226 | 0 | 0 | 0 |
| All triples changed by that choice | 165 | 209 | 16 | 1 | 0 |
| All homes downstream in slot order | 70 | 125 | 33 | 62 | 6 |

In each row the last four columns partition 226. The two controls,
flat geometry and a shell source, each fit zero selected pairs with
centre detectors. [Centres, sources and controls](shell.json) ·
[Full patches](aperture.json)

The first two questions allow the source to depend on other
settings. The third fixes one target list for each seam before
seeing settings. This is a stronger requirement. Some downstream
homes would see no change. For full patches, [try the nearest point](aperture.py)
in each spherical triangle to the chosen direction. When necessary
alternate detector and source placements, checking successful
placements by substitution. Only a lower bound on two whole patches
counts as too far. A failed search stays undecided. Each comparison
can choose its own detector positions. These successes give necessary
travel allowances only. A common trajectory through all writes and
an implementable timetable for intermediate contacts would be
additional requirements.

## Why write 62 fails even with wide detectors

Take the unit direction parallel to vertex 78 minus vertex 121.
Project each triangle's vertices on it. [Interval arithmetic](remote.py)
at 160 bits uses the exact icosahedral Gram entries $1,-1,\pm1/\sqrt{5}$
and barycentric labels. The three projections at 43 exceed 0.50143.
All three at 319 are below −0.50320. Normalizing convex combinations
preserves these signed bounds. Every allowed chord between the two
patches therefore exceeds 1.0046.

For chord $d$, the least possible maximum delay to two endpoints
is half their mutual delay. It increases with $a$ and decreases
with positive $\kappa$. On the ordinary clock branch for L2-6093,
the [angle envelope](profile.json) gives $x<0.537277$ and the
[loop envelope](spacing.json) gives $p<0.150463$, rounded outwards.
Even at both favourable endpoints,

$$
\operatorname{asinh}(\kappa a\,1.0046/2)/\kappa > 1.0003135 .
$$

The [replay](https://floatingpragma.ai/experiments/spindle-shell.html)
shows 1.0340 at the nominal calibration using enclosing angular caps.
The tighter projection argument above allows the calibration to vary.
The interval proof starts with the rounded bounds. The statistical
profiles themselves are numerical and have separate assumptions.

The failure concerns the response to **both** possible settings
under a fresh local input, no prior access and a common deadline.
A single observed outcome could be guessed. The replay establishes
the functional dependence for the specified repair. It gives no
model-independent evidence of faster-than-light communication.

## Can observer 0 occupy the centre?

There is a separate check. Place 0 at the centre and every other
address on the inferred shell. Follow 0's first fresh sign through
each of its three neighbours and back. The [journal comparison](echo.py)
recomputes the commitments with that sign flipped and isolates one
relay, leaving all parallel return paths at the recorded value.
The dependency takes two writes on 0's own labels in every case.

| History | Launch, relay, return | Shortest central round trip in the ordinary envelopes | Loss on loop 2 after changing spacing | Loss on loops 3–24 |
|---|---|---:|---:|---:|
| L2-6093 | 1, 2, 3 | 2.4477 | 0.655 | 794.33 |
| L2-7093 | 2, 3, 4 | 2.4774 | 1.000 | 823.37 |
| L2-8093 | 1, 2, 3 | 2.4657 | 0.345 | 869.36 |
| L2-9093 | 1, 2, 3 | 2.4555 | 0.081 | 734.99 |

The proposed round trip takes $2\chi/\kappa=2.59564$ nominally.
Column three rounds down using the [ordinary branch](CLOCK.md) and
the first two loop reports. A causal relay with nonnegative dwell
would already be too late **if** those imports are local physical
transmissions to the same distant address. A commitment dependency
alone supplies no reflected pulse or distant clock.
[Chains and per-write losses](survey.json)

Two other attempts keep all homes on the shell.

1. **Shorten every distance.** At the original bearings 360 of 480
   adjacent hops take more than a write, up to 1.03742. At fixed
   $\kappa$, the smallest product admitting every hop is
   $p=0.125676698\ldots$. Keep $d=1/3$, set $b=3p$ and use the
   [delivered transfers](survey.py). This geometric choice costs
   little log likelihood on the second loops. Its forecasts for
   writes 3–24 lose heavily against the original calibration, as
   shown in the last two columns. This checks one alternative on
   withheld reports, conditional on the measured currents.
2. **Move the bearings.** A [symmetric proposal](bearings.py) uses
   five adjusted barycentric weights, all directions inside their
   own triangles. The 480 unit chords agree to within two parts in
   $10^8$ near 0.17483203. This is a feasible layout with no proof
   of optimality. Admitting the edges requires $\kappa=3.00814$
   or $x=0.52597$. Also admitting a common source for any two
   centres in one parent face requires $\kappa=3.02510$ or
   $x=0.52894$. The geometry sets these values before scoring signs.

The active signs through write 52 or the earlier stop plus 0's own
seal leave both angles within $\log 20$ of the reference on each
history. With the [separate exchange of all seals](seal.json), the
second angle loses 12.29 and 13.56 log units on L2-7093 and L2-8093.
At that angle 51 of the 226 tests still miss at least one affected
centre. [All bearing results](bearings.json)

Recentring the hyperbolic optical chart at either receiver preserves
every null delay. It changes the proper clock rates assigned to the
other homes. The [independent tests](test_shell.py) check this identity,
the travel times, the reversed reports and a second loop implementation.
Agreement on delays alone leaves the observers' proper times open.

## What would decide the physical reading?

The missing comparison is a calibrated return from an independently
ranged source whose proper clock can also be compared. Measure a
turnaround delay there and subtract it on the receiver's clock.
Repeat across radii and match the same events in a second survey.
A nonlocal encoding of an address, extra clock turns or a different
area calibration remains possible. The static test alone establishes
no expanding 3+1D interpretation, matter response or gravitational
coupling. It cannot identify a particle spectrum.

## Reproduce

Start with the [spacing calculation](SPACING.md) and the committed
clock profiles. The commands run at the repository root. The final
HTML file includes the reports. The published page also uses the
experiment site's shared styles.

~~~sh
p=model.candidate_laws.unison_spindle
for part in shell survey bearings aperture remote
do
  python -B -m "$p.$part"
done
python -B -m pytest -q model/candidate_laws/unison_spindle/test_shell.py
python -B -m "$p.shell_view" spindle-shell.html
~~~
