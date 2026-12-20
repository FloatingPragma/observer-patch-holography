# Does observer 8 need a second shell?

**2a · One observer, two instruments.** Shift both opening offers on
seam 2, between homes 2 and 3. Observer 8's close on seam 23 changes
on write one. Its pentagon 10 reports exactly the same four readings
on write one and changes on write two. This happens with either sign
of the shift on both L0 openings. Source 11 gives the same ordering.
Both instruments are in [8's own packet](../../../unison_knot/records.py).

**If both instruments sample direct arrivals immediately at one speed,
the round chart needs distinct latitudes.** A pair of shells on a
three-sphere fits every time. A surface with different detector timing
also fits. There is a concrete reason to keep that alternative. Changes
in two loop reports predict the first remote close to within
$1.5\times10^{-15}$ on every comparison.

[Reader](read.py) · [Results and receipt hashes](read.json) ·
[Checks](test_depth.py) · [Original experiment](../README.md)

## What entered the comparison

Read the [202612769 archive](../response.json.gz) and the
[202612742 repeat](../replica/response.json.gz). These are matched
Unison Latch settlements with displacements $\pm0.001$ and the same
noise draws. This analysis is retrospective on both. It uses the
earlier [seam test](../PLAN.md) and takes the first origin write
where **any** of the four loop readings differs from the control by
more than $10^{-10}$. A period is $\pi/(6\log 3)$ on the active
clock. The time index labels the originating reading before delivery.
The measured differences require controlled replicas.

| Opening | Changed preparations | Off-site closes | Loop responses on writes 1, 2, 3 |
| --- | ---: | ---: | ---: |
| 202612769 | 60 | 1,740 | 120, 360, 240 |
| 202612742 | 12 | 348 | 24, 72, 48 |

**2b · Shared responses.** Use the [same seam directions](../README.md)
and place each loop along the normalized sum of its five seam directions.
For decreasing seam–loop dot products $0.850651,0.525731,0,-0.525731,
-0.850651$ the measured bins are $1,2,2,3,3$. At $10^{-12}$ all
agree. At $10^{-8}$ two of 720 primary readings miss and all 144
repeats agree. Testing each component alone at the main tolerance
gives two misses in the third component of the primary. Cycling the
loop labels by one misses 444 primary and 88 repeat times.

## Why one latitude fails even with the loop bearing free

Use points $(\rho n,\sin\lambda)$ on a unit three-sphere with
$\rho=\cos\lambda$. For two bearings separated by $\theta$ on
one latitude the central angle is
$D_\rho(\theta)=2\arcsin(\rho\sin(\theta/2))$. Require one launch
phase, one angular advance $\Delta$ per period and detection at the
first sample at or after arrival. The [seam directions](../read.py)
are supplied from the contact layout. The equator gives a round
two-dimensional surface.

On 202612769, sources 2 and 3 reach seam 23 on writes one and two
at bearings $\pi/3$ and $2\pi/5$. Thus the one-period cap on a
common latitude has angular radius in $[\pi/3,2\pi/5)$. With the
prescribed pentagon centre, source 2 lies at only 1.01722 radians
from loop 10. It should arrive by write one.

Allow **any** unit bearing $q$ for loop 10. Sources 3, 12, 25, 27, 29
all reach it by write one. Their mean direction $p$ must have
$p\cdot q>0$. The next five sources 2, 4, 11, 13, 23 all take two
writes. Their directions form a regular ring about $p$ with projection
$x=\sqrt{(1-1/\sqrt5)/2}$. For $\beta=\angle(p,q)\le\pi/2$ one has
azimuth within $\pi/5$ of $q$, hence dot product at least

$$
 x\cos\beta+\sqrt{1-x^2}\cos(\pi/5)\sin\beta\ \ge x>1/2 .
$$

This forces at least one write-one arrival, a contradiction.

Even with free seam latitude and speed, the [seam bounds](../README.md)
give $\rho>\sin(\pi/5)/\sin(2\pi/5)$. Keeping the prescribed loop
bearing $p$, the triangle inequality therefore requires

$$
 |\lambda_{\rm loop}-\lambda_{\rm seam}|>
 D_\rho(\pi/3)-D_\rho(\arccos x)>0.0169\ {\rm rad}.
$$

The difference increases with $\rho$ by differentiation. This bound
concerns the specified angular assignments and sampling rule.

## What fits and how to tell

Keep the [original](../read.py) seam scale $\rho=0.98$ and
$\Delta=1.07$. Write $Z=\sqrt{1-\rho^2}$. Both loop heights
$-0.4$ and $-Z$ fit all 864 times with seam height $+Z$. The
second choice has equal transverse radii on opposite sides of the
equator. The readings do not establish two different intrinsic radii.
Height $+Z$ for both classes misses 288, as does the equator alone.
On the equator, either adding 0.1 period to the loop receiver or
reducing the angular advance to 0.95 for that receiver fits all times.
These comparisons also fit every off-site seam bin.

**Proposed discriminator.** Launch at vertex 10 before write one.
Assume a calibrated point source, no launch delay and the same
receiver rules. Observer 8 would read the following first writes.

| Model | Seam 23 | Loop 7 |
| --- | ---: | ---: |
| Loop height −0.4 | 2 | 1 |
| Loop height $-Z$ | 2 | 2 |
| Surface with slower or delayed loop receiver | 1 | 2 |

This reverse launch has no measurement here. In the [actual law](../../law.py)
changing loop noise only changes a meter. Driving five incident seams
instead would make an extended source. A vertex intervention that
affects the field and its independent launch calibration remain open.

## A control from the repair itself

One plus the least [seam graph distance](../read.py) from the source
to a loop's five edges predicts every loop bin. The
[Wilson update](../../../unison_loom/connection.py) also ties the
two readings together in amplitude. Write $a_v,b_v$ for the changes
in the imaginary triplet and doublet traces at loop $v$. Matched
noise cancels. Removing the common trace gives
$c_v=(2a_v-3b_v)/5$. Cyclicity of trace leaves only the traversal
sign $\sigma_{ve}$ around each incident loop. At first response,
before the local offers diverge, the change of close at remote seam
$e$ is predicted by

$$
 -\frac13\frac65\sum_{v\sim e}\sigma_{ve}c_v .
$$

Scan this expression alone for the first threshold crossing. The
reader verifies equal offers through that write and equal load
records, signs and settings. Timing and signed changes agree on
all 2,088 comparisons. Reversing the sign misses all 2,088 at
$10^{-10}$. The oriented map has rank eleven. The two instruments
share the same kick, so distinct physical propagation paths, depth
and gravity remain open. Spindle remains the reference and the
final repair law has yet to be found.

From the repository root run
~~~sh
python -m model.candidate_laws.unison_latch.light.depth.read
python -m pytest model/candidate_laws/unison_latch/light/depth
~~~
