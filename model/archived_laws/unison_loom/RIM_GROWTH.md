# Can the same clocks describe a growing world and a stationary one?

**2a · Yes, for every calibrated sign in this comparison.**
On four [settled Loom spheres](manifest.json) the same
7,425 hand readings have identical conditional probabilities
in each placement below. Each observer can place itself
at the centre of a survey by light returns. In one placement
every pair's predicted range grows, in another every range
is constant. Flat space admits both behaviours too.

**2b · What would distinguish the placements?** On L2-6093
home 0 sends to home 3 and times a prompt return on its own
clock. Repeat near the end. Here are forecasts for half
the round trip, in units of the trial horizon light time.

| Description | At the start | One period before the end |
| --- | ---: | ---: |
| Fixed separation in flat space | 0.0734847 | 0.0734847 |
| Growing separation in flat space | 0.0734848 | 0.0742152 |
| Fixed separation in de Sitter | 0.0734682 | 0.0734682 |
| Growing separation in de Sitter | 0.0734683 | 0.0741982 |

These are **predictions for a proposed timing experiment**.
The [actual returns of a load](LOAD_RETURNS.md) allow waiting.
Assigning their intervals to prompt light travel would select
a geometry by assumption. Even a measurement of growth leaves
the curvature open unless other records constrain the motion.

[Construction](rim_growth.py) · [All predictions](rim_growth.json)
· [Independent checks](test_rim_range.py) · [Distance comparison](RIM_RANGE.md)
· [Modular time limits](RIM_TIMING.md)

## From the signs to a common test of the clocks

Use the [L1 hand calibration](MODULAR_CLOCK.md) of
\(\theta=0.52534410485\) radians per local active write.
Keep the reference odds 3, the analyser and the calculated
transport. Under direct identification with the central
de Sitter modular parameter, one proper period is
\(\gamma=2\pi\theta/\ln3=3.004548916\) in units with
\(R=c=1\). Use this same time unit in the flat control.
This assignment uses no extra winding. Each origin supplies
its reset and trigger labels i and j. For signs through
52 or earlier stop, a phase of \(\theta(j-i)\) predicts
the [two detector probabilities](CLOCK_FIT.md). The receiving
home may differ from the origin.

Condition on the measured opening contrasts, transfers, resets
and stop. Keep the law's rule that the accumulated phase belongs
to the origin before the final hand readout. The calculation
does not infer the evolution of a freely falling clock in flight.
Each placement gives exactly \(\gamma(j-i)\) on the origin's
own clock. Thus for every possible pattern of these signs the
conditional probability is the same in all the placements.
This equality would also hold for a different common calibrated
rate if the delay allowance fits. It is independent of which
signs actually occurred.

## How to place all the comparisons

Use the [earlier assignment of groups](rim_static.json) for
the neighbours and the ends of all four-home comparisons.
Start with the four vertex directions of a regular tetrahedron.
Give each home the direction of its group rotated in a fixed
plane by \(10^{-4}i/320\) radians for home i. Write this unit
direction as \(u_i\). Repeat in a plane with three groups and
a regular triangle. The placements have different spatial
ranks, with distinct positions in both. The auxiliary centre
is a coordinate choice. No event or observer is recorded there.

Take the spatial position of home i to be \(r(s)u_i\), using
its proper time s. Start at radius 0.045, or
\(0.045\sqrt{8/9}\) for the triangle to match the initial
edge. Either hold this radius or increase it linearly by
one percent in \(T\gamma\), with T the active length of
the settlement. Call the slope v. This choice tests an
ambiguity. The growth and grouping are supplied. These
worldlines can require acceleration.

In the static patch use
\(ds^2=f\,dt^2-dr^2/f-r^2d\Omega^2\), \(f=1-r^2\).
For flat space set \(f=1\). Along each trial clock choose

\[
 \frac{dt}{ds}=\frac{\sqrt{f+v^2}}{f}.
\]

All homes have the same function. Choosing a common start
in this chart is allowed for an example. It supplies no
observable universal time zero. The formula gives unit
proper speed by substitution. No one home's clock must
be sped up relative to the others.

Test the one-bit radius in [the range comparison](RIM_RANGE.md)
on these slices. A static spatial slice of de Sitter embeds
as \((x,\sqrt{1-|x|^2})\) on a unit three-sphere. At equal
radii and chord h, the areal radius at the other home is
\(h\sqrt{1-h^2/4}\). In flat space it is h. The minimum on
all tested pairs exceeds 0.07343 for both shapes, above
0.072886. This checks each boundary separately. No addition
rule for overlapping regions or flat-space horizon is assumed.

For a null signal in the static patch the coordinate travel
time equals the optical length. On the straight segment
between any two positions the optical line element is at most
\(|dx|/f_*\), where \(f_*=1-r_{\max}^2\). This follows from
\(d\ell^2=|dx|^2/f+(x\cdot dx)^2/f^2\). Hence even at
different times an upper bound is

\[
 \frac{r_{\max}\max_{ij}|u_i-u_j|+r_{\max}-r_{\min}}{f_*}
 <0.07483 .
\]

A proper period admits at least \(\gamma\) coordinate time.
Even 40 successive intervals of 0.075 fit. This covers the
[specified allowance](RIM_TIMING.md) for the active contacts,
consent and two additional exchanges, with waiting permitted.
It is a compatibility check on the delay budget. It assumes
a one-way transfer per layer, negligible processing and no
separate bandwidth limit. No duration of an internal service
has been measured. The claim concerns the active histories
in the delivered archives.

## A prediction for every observer

Define radar range as half the elapsed proper time from a
tagged emission to reception of the prompt reflection. Use
\(z=|u_i-u_j|>0\). In the first proper period the largest
radius is \(r_E=r_{\min}+v\gamma\). In the final period
the smallest is \(r_L=r_{\max}-v\gamma\). Both legs of
each proposed return fit within its period.

For a leg of proper duration h the spatial chord is at most
\(r_E z+vh\) early and at least \(r_L z\) late. Optical
distance lies between the chord and the chord divided by
\(f_*\). Coordinate duration lies between h and
\(h\sqrt{1+v^2}/f_*\). Thus

\[
 h_E\le\frac{r_E z}{f_*-v},\qquad
 h_L\ge\frac{r_L z f_*}{\sqrt{1+v^2}}.
\]

For every growing placement the ratio of the lower coefficient
to the upper exceeds 1.00537. [The radar lemma](RimRange.lean)
carries these two bounds through both legs. Every observer
would see growth by more than **0.5%** to every other home in
the specified comparison. Constant radii give identical early
and late delays by time translation. Neither result depends on
a preferred site. A growing range centred on each observer
does not require an isotropic sky. These few groups give a
highly anisotropic example.

For the numerical forecasts solve for the null arrival and
then the return. For de Sitter the optical distance between
the endpoints x and y is
\(\operatorname{arcosh}((1-x\cdot y)/\sqrt{f_x f_y})\).
The [second calculation](test_rim_range.py) instead uses
the expanding coordinates \(\tau=t+\tfrac12\ln f\),
\(X=e^{-\tau}x\), and equates the comoving chord to the
decrease of \(e^{-\tau}\). The two solutions agree within
\(10^{-10}\) in range. This checks the calculation. The
instruments have no demonstrated precision at that scale.

## Why a delayed reply can erase the difference

For this two-home experiment with no competing traffic,
let the listener hold the answer. In each placement
the earliest round trip takes less than 0.15 and a
proper period exceeds 3. The listener can reply at
once or wait until 0's next closing time in the chosen
slicing. The first choice arrives early, the second
arrives late. By continuity some permitted wait gives
a receipt exactly one period after the emission in
every placement. This is an example of the ambiguity
with uncontrolled waiting. It imposes no delay on the
actual [load comparisons](LOAD_RETURNS.md).

## How fine a clock would a return require?

For 0 and 3 the growing de Sitter example predicts a
difference in round-trip time of about 0.00146, or
0.00049 of a local period. A single integer write label
cannot resolve that comparison. With known prompt reflection,
a worst-case absolute error below 0.00036 per round trip
would separate the two predicted changes, allowing error
at both epochs. The phase reference, delay through the
detectors and a subperiod readout all need independent
calibration. Resolving the much smaller curvature contrast
also requires an independent motion and distance comparison.
The archive establishes no such discrimination.
