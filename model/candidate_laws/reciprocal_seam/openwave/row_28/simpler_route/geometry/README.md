# A paired-front OW-28 comparison without an absolute ruler

**Two marked inward and outward signals separate the vacuum
growth from their ordinary crossing of the observers' region.**
They give a test of the frozen capacity prediction with three
relative transverse readings. No volume is counted or assumed.
The experiment is conditional on a shared effective geometry.

## The inside experiment

Choose a round sector from the records of a named central observer
and overlapping witnesses. Mark the same two angular generators on
both an inward and an outward prompt null front. The witnesses read
their common initial proper transverse arc $S_0$ and the corresponding
arcs $S_-$ and $S_+$ at the same later cut, relative to one stable
ruler. A common unknown calibration or angular opening cancels.
The cut uses separately established common elapsed proper time
$\Delta\tau$ for the relevant comoving observers. It is not a
scheduler step, an all-sphere clock zero, or a state of a container.
There is no moving mirror or need to see outside a horizon.

On the proposed flat FLRW description, put $g=a(T)/a(0)$ and
$D=c\,a(T)\int_0^T d\tau/a(\tau)$. The two outgoing and
ingoing areal radii are $R_\pm(T)=gR_0\pm D$. Thus

$$
G=\frac{S_++S_-}{2S_0}=g.
$$

This ratio measures the common scale change on the sampled interval.
It cancels the ordinary optical travel term. On the constant-$H$
vacuum branch, $H=\log G/\Delta\tau$ and
$\Lambda=3H^2/c^2$. Freeze $H_*=c\sqrt{4\pi/A_*}$ from the
independently calibrated Level 202 screen area $A_*$, then forecast
$G_*=\exp(H_*\Delta\tau)$. If the held ratio excludes $G_*$
with the branch, sensor and interval controlled, the fixed-area
vacuum prediction fails on that domain. In the reference control
$H=c=1$, with $R_0=1/2$ and $\Delta\tau=\log(5/4)$, both
readout points are strictly inside the horizon and $G=5/4$.
There is no need to measure an absolute proper arc, area, or volume.
[Exact reference controls](paired-front.json)

With a known error $\epsilon$ on each arc reading and
$S_0>\epsilon$, bound the ratio by
$(S_++S_--2\epsilon)/(2(S_0+\epsilon))$ and
$(S_++S_-+2\epsilon)/(2(S_0-\epsilon))$. Propagate an independent
elapsed-time interval before using the result as a bound on $H$.
A shorter booking with error larger than the expected departure
of $G_*$ from 1 cannot resolve the vacuum rate.

For scale planning only, the calibrated screen formula gives
$H_*t_P=\sqrt{\pi/(5P_*)}\,2^{-L}$. With $P_*=1.6309682414$,
a single proper $t_P$ on Level 1 predicts $G_*=1.36389$, while
the two-$t_P$ reading on Level 2 predicts the same value. Launch
at one third of the assumed reference horizon radius so that
the Level 1 control's final radii are about 0.819 and 0.091 of
that radius. Both can report on this supplied geometry. On the
Level 202 prediction the relative growth in one proper $t_P$
is only about $9.66\times 10^{-62}$. This calculation sets
instrument sensitivity, not a reason to order a larger archive.
[Cross-level clock and area assumptions](../../LEVEL_SCALING.md)

## A related direct horizon diagnostic

For the constant-$H>0$ flat branch, the finite signed radius
changes obey $\Delta R_\pm=(HR_0\pm c)F$, where
$F=(e^{H\Delta\tau}-1)/H$. The ratio

$$
B=\frac{S_++S_--2S_0}{S_+-S_-}=\frac{HR_0}{c}
$$

cancels the common time factor as well as the transverse gain.
If the marked sector is independently attached to the candidate
screen and the vacuum description is proved to continue,
$B=1$ identifies its areal radius with $c/H$. The whole-screen
area then enters the existing horizon theorem. More generally
the same inputs give $\Lambda A_{\rm screen}=12\pi B^2$.
For a flat control with $H=0$, replace $F$ by $\Delta\tau$
and the ratio is exactly zero. The quantitative ratio bounds
use numerator uncertainty $4\epsilon$ and denominator
uncertainty $2\epsilon$. A contrast below that precision
gives no test. [Lean cancellation](PairedFront.lean) ·
[Existing area and horizon theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)

Do **not** ask the named central observer to receive a direct
return from the outward front of its own horizon. That front is
outside its accessible region. The direct version would need
appropriate witnesses with an independently proved central-horizon
attachment. The interior experiment avoids that issue. Even if
its $H$ agrees with the capacity prediction, a proof of de Sitter
continuation and the link to the same physical screen are separate
premises for the claimed mechanism. A finite interval does not
establish an event horizon. For a counterexample, $a(t)=(1+t)^2$,
$c=1$, and $T=1$ give $B=1$ for $R_0=2/3$, but the event horizon
radius at launch is $1$. The radius is obtained by integrating
the remaining null travel, not by naming the surface stationary
for one pair of readings. [Existing continuation obstruction](../../OBSERVER_FUTURE.md) ·
[Hubble sphere versus event horizon](https://arxiv.org/abs/astro-ph/0310808)

A second exact foil changes only the chosen inward angular
pick-off on a half-radius launch. Its reported $B$ moves from
$1/2$ to $1$ without any change to the metric. This is why the
record comparison must name and follow the same generators and
why an apparent rim area cannot supply its own calibration.

## What to run on the native law

Use a sufficiently interior small-sphere aperture first. Verify
that both named signed fronts measure prompt paths rather than
report transfers. Hold out one transverse arm or a second cut with
the angular marks, gain and elapsed reference frozen. Purposefully
advancing the report instead of the physical front should fail
the mark comparison. Nearby fitted charts alone cannot supply
the transverse ruler. The current Level 1 trial has an exact
field disconnection on the named path and its moving orbital
counter reads commissioned exposure. It cannot be used as this
optical instrument. No larger sphere run is needed for these
qualifications. Same-law transfer, shared geometry, vacuum branch
and the horizon attachment must keep their stated scopes.
[Actual Level 1 clock and field controls](../../emitting_beacon/geometry/clock_simplex/two_tick/README.md)

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.simpler_route.geometry.paired_front --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/simpler_route/geometry/PairedFront.lean)
```
