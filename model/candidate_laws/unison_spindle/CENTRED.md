# What can a receiver reconstruct from a settled sphere?

**Yes for a limited 2+1D field.** Sixteen complete Spindle histories
support the earlier driven field for two angular bands, through the
last active measurement. A classical field is equally competitive.
The next band exposes an error in the predicted frequencies.

**There is a common order. Its geometry is ambiguous.** All 23,240
receiver seals across five laws agree with the public history of
their respective runs. A curved surface can represent every tested
order of journal imports exactly. A three-dimensional extension can
do so too, with either sign of a tidal response.

**Each receiver has a useful sky. A physical radius remains open.**
Angular separation improves predictions on the two homes' own
meters. Replacing the radius by a packet delay makes the predictions
worse and the inferred distances disagree between homes.

[Plan and timing of choices](CENTRED_PLAN.md) · [Verification](test_centred.py)
· [Clock and repair](README.md) · [Survey growth](GROWING_VIEW.md)

## 2a · Does a relativistic field predict the actual reports?

[Reader](field_transfer.py) · [All results](field_transfer.json)
· [Loom derivation](../unison_loom/RELATIVITY.md)
· [Canonical equivalence in Lean](../unison_loom/Relativistic.lean)

Take the [eight original spheres](manifest.json) and the
[eight clock replicas](clock_replica/manifest.json). These are
archived local runs, separate from any new server generation.
Home 0 and the last home, 79 or 319, compare complete deliveries
after settlement. They agree on each active report. Count each
shared reading once. These are retrospective tests.

Keep the Spindle free turn. With the specified reference proportional
to 3 raised to the negative hand generator, a local write advances
the modular parameter by π/(6 log 3). The earlier field convention
assigns h = 1/3 to one such write. Thus the field's time coordinate
is h divided by that modular increment times local modular time.
We fit no clock history. Matching origin labels across the delivered
packets uses the service protocol. A common SI duration and a clock
for moving bodies would require separate comparisons.

The field lives on a proposed unit angular sphere with two spatial
coordinates. It obeys the Klein–Gordon equation between impulses.
Use the earlier calibration of speed and mass from the first two
angular frequencies of the received layout. There are three dipole
and five quadrupole components. Predict their opening electric
average, magnetic loop combination and closing electric reading.
That gives 24 scalar readings per active write.

| Spindle histories | Active writes | Withheld readings | Field χ² | Upper tail | χ² without polarization |
|---|---:|---:|---:|---:|---:|
| Eight originals | 420 | 10,080 | 10,163.71 | 0.277 | 21,943.42 |
| Eight checks | 617 | 14,808 | 14,724.20 | 0.686 | 37,252.03 |

**What the field needs.** The source reader gets the first opening
difference, transaction words and layout. It receives no magnetic
readings, opening sums, closing readings, hand signs, random seed
or saved link trajectory. The nonlinear polarization is computed
by replaying the full calibrated interaction in its original
arithmetic order. This is a substantial input. Removing it fails
on both sets. The field does not predict the transaction history.
The two low frequencies determine the two dispersion parameters,
so agreement in those bands tests the conditional measurement
model and its implementation. It leaves the higher frequencies
as a separate test.

The projected oscillator and the calculated network means agree
within 2 × 10⁻¹³ in these runs. A separate implementation of the
source agrees within 3 × 10⁻¹² over the first 24 writes or stop.
The longer calculation depends on floating point order. The
independent short check supplies no late error bound. The original
short-window result is reproduced on Spindle, χ² = 3,649.80 on
3,672 readings.

**Quantum interpretation.** Use the [earlier pointer model](../unison_loom/QUANTUM_SURFACE.md)
at the previously chosen action 0.000109. Its log likelihood gains
only 0.082 and 0.0014 natural log units over zero action on the two
sets. With equal conditional means and the ideal Gaussian detector,
the total variation bounds from the extra quantum covariance are
0.04977 and 0.05756 separately. These are bounds on differences in
event probabilities for these projected readings with the specified
drive. They exclude neither classical statistics nor a different
model of other detectors.

### A predictive limit

Keep the drive fixed. Predict degree three without using its
frequency to set speed or mass. Test the residual in the direction
from the proposed mean to the conditional discrete mean, normalized
by the proposed noise. This [contrast](../unison_loom/RELATIVITY.md#a-check-beyond-the-two-calibration-bands)
can expose errors hidden by an acceptable overall χ².

| Eight L2 checks | Reports | Round model, SD | Icosahedral model, SD |
|---|---:|---:|---:|
| First 24 writes | 4,032 | 4.68 | 2.60 |
| Through settlement | 12,957 | 18.40 | 6.84 |

The second column of predictions uses the original
[icosahedral spectrum](../unison_loom/facets.json), subdivision 5,
with the split into three and four modes. Subdivision 4 gives 6.40
on the full check. Neither angular prescription extends unchanged
to this band. None of these tests establishes a field for every
measurement or convergence of the whole driven experiment.

**[A finite-spacing test](spectroscopy/README.md)** uses the
earlier two numerical subdivisions to predict the response
without an added gap. It gives third-band Z of −0.88 on
the full eight checks. The independent 48 preparations
give Z of 1.68 at degree three and −1.22 at degree four
through report 24 or settlement. The classical alternative
also survives. Use the same supplied polarization when
comparing the different dispersions.

## 2a · A check using measured forces alone

[Two readings](flat_inbox.py) · [Scores and the first radial estimates](flat_inbox.json)
· [Regular wave derivation](HORIZON.md)

Drop the calculation of the network trajectory. Keep the actual
transfers and the magnetic loop readings in the same two angular
bands. On the eight checks accumulate the measured transfer minus
the calibrated loop impulse. Compare with an independent electric
channel, the mean of the closing report and the next opening
average where available. Propagate both instruments' errors through
the sum. The 4,936 electric components give χ² = 5,017.13, upper
tail 0.206. Omitting the transfers gives 5,509.45, omitting the
loops gives 14,832.86, and omitting the accumulated past gives
10,526.70. These components reuse the earlier records. The
comparison verifies an impulse relation. It cannot determine
the dispersion by itself.

For an **explicit conditional 3+1D decoding**, let a receiver use
its shared sky as incoming data. On each interval use the existing
smooth pulse with the measured impulse as its integral. In the
flat case the regular solution is

$$
r\phi_{\ell m}(t,r)=
\int_{t-r}^{t+r} P_\ell((v-t)/r)\,j_{\ell m}(v)\,dv .
$$

Here j is the interpolated impulse and P is a Legendre polynomial.
Only use windows inside the received history. At a fixed last label
u the reading at positive r is evaluated at t = u − r, so the latest
input is u. This is a retrospective reconstruction. At radius one,
the first dipole component is half the difference of the first two
impulses. The electric channel estimates that same difference.
The code computes both through every eligible window. Choosing
this boundary interpretation, pulse, speed and radius is part of
the construction. Neither estimate comes from a detector at depth.

Test whether a fixed spatial direction can be omitted **inside
this continuation**. In a missing direction the central gradient
and two mixed Hessian components vanish. The existing
[axis test](HORIZON.md#can-the-observer-discard-one-spatial-direction)
removes the corresponding homogeneous time functions and bounds
the minimum over all axes. It uses impulse templates and checks
them on the paired electric detector. At 0.05/8 the flat reading
requires all three directions on L2-111093, L2-112093 and L2-113093.
Subtracting the two electric readings cancels their common signal
and gives zero exclusions. On the other five spheres a missing
axis remains unresolved. This conditional result coexists with the
2+1D reading of the same data.

## 1 and 2b · Which history is common?

[Reader](centred_order.py) · [File digests and certificates](centred_order.json)
· [Delivery and pass theorems](../../archived_laws/unison/Consensus.lean)

Start with the original whole spheres, including the quiet and
driven preparations listed in the results. Audit every stored
commitment from initialization through the local seal. Check the
paired load records, meter choices, stop and final coverage.
Two named receivers independently unpack each public history,
including all active hand signs and the laboratory columns where
present. They are 0 and the last home, or 0 and 15 on Rise.

| Law | Histories | Local seals checked | Opening and active commitments |
|---|---:|---:|---:|
| Unison | 6 | 4,260 | 650,860 |
| Arc | 7 | 5,540 | 901,740 |
| Rise | 4 | 5,120 | 599,040 |
| Loom | 16 | 4,160 | 322,080 |
| Spindle | 16 | 4,160 | 322,080 |
| Total | 49 | 23,240 | 2,795,800 |

At the same enrollment size all these archives have the same
contact graph. There are four graphs, including the 20-home case.
Some preparations share initializations or exact analogue records.
The totals count verifications, not independent physical replicates.

**Recover the common events.** Within a run identify copies by
origin and version and require matching committed payloads.
The quotient contains one event per such class. Keep the last
private sign at its owner. Independently match the duplicated first
opening meter pairs with only their home names, withholding peer
names and arrival times from the matcher. Check the inferred links
against the delivered incidence. Propagate origin sets one label
at a time and independently compute shortest path lengths d.
The predicted new origins at each delivery write reproduce every
local seal. This relies on commitment integrity, immutable payloads
and the protocol assigning the same meter to both endpoints.

Each active commit imports its own previous version and those of its
three peers. For s below t, the exact **public import order** is

$$
(i,s)\prec(j,t)\quad\Longleftrightarrow\quad d(i,j)\le t-s.
$$

Each reference travels at most one hop. Conversely a shortest path
followed by local copies supplies the reference. This proof is
independent of any servicing order that respects the predecessors.
The shared record itself also requires fixed local appointments
and matched outcomes. The [consensus proof](../../archived_laws/unison/Consensus.lean)
covers immutable journal entries and commuting disjoint comparisons.
The seal verification supplies agreement on the realized histories.
It does not equate independent random runs.

**The scope matters.** The order includes references through silent
writes. It omits intra-write comparisons, field propagation,
[consent aggregation](../unison_loom/CONSENT_ORDER.md) and final
delivery operations. The [Rise exchange](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_rise/CAUSAL.md)
shows how extra recorded signals change an order. The
[Loom loop test](../unison_loom/PHASE_COPIES.md) shows why missing
imports cannot be read unconditionally as physical silence. This
order is a common part of the causal history. No proof here says
that it contains every cause of a detector result.

### Why direct flat light cones fail

[Lean inequalities](CentredOrder.lean) · [Earlier Loom obstruction](../unison_loom/FOUR_HOMES.md)

As a test, suppose each home is fixed in flat Euclidean space,
an import is possible exactly inside or on the light cone, and one
local write is one light-time unit. Allow arbitrary clock origins.
A hit both ways at k implies distance at most k, since adding
the two inequalities cancels the starting offsets. A miss both
ways at k−1 implies distance greater than k−1. For an absent hit
beyond the stop, only the miss through the last available label
is used.

On every 320-home history take the four origins in cyclic order
**0, 104, 208, 296**. The four side lags are 13, 10, 13, 10.
Both diagonals take 23. The sum of squared diagonal lengths must
exceed 968. The sum of squared side lengths can be at most 538.
In any real inner product space the second sum minus the first
is the squared length of the difference between the two sums
of opposite position vectors. It is nonnegative. This contradiction
persists even allowing each optical step to range independently
from 0.9 to 1.1, since 968 × 0.9² exceeds 538 × 1.1².

Every one of the 49 orders has a checked four-point contradiction
at unit steps. This extends an earlier example across the laws.
The earlier Loom proof allows more clock freedom for its own
four homes. The [32-sign example](../unison_loom/DIMENSION.md)
uses a selected suborder and a conformally flat chart. These are
different claims. A chart for a selection need not work on the
full order. Dropping reflection of absences allows waiting and
removes the lower bounds.

### A curved surface fits the whole public import order

The following construction is a control for uniqueness. It uses
the full graph to design the metric. It has no independent predictive
credit. The mathematical argument here is separate from the Lean
inequalities.

The two copies per edge, one cycle per vertex link, connectedness
and Euler characteristic two certify an oriented triangulated sphere
in each received layout. Draw the dual graph on that smooth surface.
Let D be its graph diameter and choose λ = 1 − 1/(4D).

For each vertex i of the dual graph, define a function on the
vertices by fᵢ(j) = λ d(i,j). Extend it constantly in small disjoint
neighbourhoods of the vertices. Along each edge use the same smooth
monotone interpolation from 0 to 1 for the fraction of the change,
constant near both ends. Extend constantly across a thin strip
around the middle of the edge. These strips can be disjoint off
the vertex neighbourhoods. The functions agree on overlaps and
can be cut off smoothly outside a smaller neighbourhood of the
graph. Put any smooth background metric g₀ on the sphere and use
its normal coordinates across each edge strip.

Take a smooth positive conformal length multiplier ρ with

$$
\max_i |\nabla f_i|_{g_0}\le \rho
\le \max_i |\nabla f_i|_{g_0}+\epsilon .
$$

Such a multiplier follows by uniformly approximating the continuous
maximum on the compact sphere by a smooth function to error ε/3,
then adding 2ε/3. In the metric ρ²g₀ every fᵢ is 1-Lipschitz, so
the distance from i to j is at least λ d(i,j). On the graph each
edge has integrated maximum gradient at most λ. Indeed the
derivatives are tangent there and each endpoint difference is
at most λ times one. Choose ε times the longest background edge
length below 1−λ. Every edge then has length below one, including
the parts where the functions are constant. For distinct vertices
the new distance lies strictly between d−1 and d. Its causal order
at integer writes under the metric −dt² + ρ²g₀ is exactly the
public import order. This time coordinate is a witness to
representability. The reconstruction introduces no measured
global epoch.

One spatial dimension cannot do this in a stationary smooth
one-dimensional space with the same unit clock assumptions.
At each origin three neighbours are within one unit and every
two neighbours are more than one apart. Two shortest paths must
leave along the same side of a line or circle. Their endpoints
would be within one unit. Thus **two spatial dimensions suffice
and are minimal for this class of curved representations**.

### The same clocks and order allow different tidal responses

Write g for the surface metric just constructed. Add a spatial
coordinate z and place the recorded sites at z = 0. The product
metric −dt² + g + dz² preserves the entire order since a path
cannot shorten its projection onto the surface. Multiplying this
metric by exp(σ κ z²), for κ positive and σ either sign, preserves
all causal comparisons and the clocks at z = 0. Each stationary
observer there can use its own local frame. A nearby freely
released probe at rest has initial transverse acceleration
−σ κ z to first order in displacement, from the time-time
connection coefficient. Thus a three-dimensional extension can
give opposite tidal readings on an unmeasured displacement.

This is a mathematical ambiguity of the order and clocks. It
does not assert that either metric solves the sourced Einstein
equation or realizes the full matter dynamics. The
[beam comparison](FOCUSING.md) gives the related ambiguity for
a conformally coupled field. An independent area response or a
complete source-to-gravity theorem on the same law could resolve it.

## 2a and 2b · Does packet arrival supply independent depth?

[Personal charts](centred_depth.py) · [Held scores and disagreements](centred_depth.json)

Use the original four L2 histories to calibrate and eight separate
L2 histories to score. These records have been examined before.
Keep the [same launches, analyser and error propagation](GROWING_VIEW.md).
The disclosed settings set the projection direction. Only the
recorded loop readings give its measured value.

The three slow directions give a unit vector at each corner. For
home h put the origin at the centroid of its own three corner
vectors. The vector from there to a corner defines its proposed
bearing. The length of that vector gives the **shell** prediction.
The entire shell is determined by angular labels. It has no
independently measured depth.

Keep these bearings fixed. For each corner read the earliest
delivery lag of any home carrying that corner at h. Try a radius
proportional to this lag plus 0, 0.5 or 1 write. The scale factor
2/23 just sets the units. Predict each response by its separation
from the nearer launch endpoint. Fit a common amplitude, latency,
rise width and distance coefficient per model and centre on the
training spheres. The check uses 152 launches. The receiver's
**own** score uses only its three meters as outcomes. Other homes
supply settings. The remaining score uses all other delivered meters.
Reports reused at several launches share noise.

| Centre | Own distinct readings | Lag alone | Surface arc | Arrival radius + 0.5 | Other meters with arrival radius + 0.5 |
|---|---:|---:|---:|---:|---:|
| 0 | 1,073 | +217 ± 69 | +3 ± 8 | +54 ± 18 | +1,031 ± 152 |
| 319 | 1,086 | +192 ± 62 | +3 ± 7 | +36 ± 18 | +1,131 ± 156 |

Each score gives extra squared error relative to the shell on
the same readings, with one conditional noise SD. A positive number
favours the shell. Both observers gain from angular separation.
The first and last offset choices also have larger pooled errors
than the shell. The unshifted choice places all three local meters
at the origin. An assumed rise on the transverse control loses
the preference for the shell. The two centres share settings and
most of their remote measurements. Do not add their scores.

The two half-write charts disagree by **18.96%** in the norm of
the matrix of pairwise distances after the best common rescaling.
For example, corners 3 and 107 are 1.770 and 1.133 chart units
apart before rescaling. The shell agrees to roundoff by construction.
The disagreement excludes that stationary distance assignment with
a common scale. It does not exclude motion, curved geometries or
other calibrations of delay.

## Which law to keep and what would prove depth?

Keep Spindle as the main clock experiment and Loom as its simpler
control. The extra hand frequency tests [clock ambiguities](CLOCK_TRIAL.md).
It changes neither the order nor the analogue measurements on the
paired runs. For those questions alone Loom gives the same evidence.
[Arc](../../archived_laws/unison/round_screen/README.md) and [Rise](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_rise/BALL.md)
remain especially useful for testing actual returns. Rise measured
alternating signs on two working clocks. The available two-station
experiment by itself supplies no independent third direction.
Removing a de Sitter target leaves the independent gravity, source,
clock transport and angular-band tests intact.

A proof of the stronger claim needs an observer comparison on which
the alternatives disagree.

1. Pick the centre, the same identifiable source and a second
   receiver. Retain each person's own modular clock. Use the record
   of emission, a controlled reply and reception to obtain a
   round-trip duration with a measured turnaround. A missing reply
   needs a sensitivity control before it constrains a cone.
2. Calibrate bearings and a baseline independently of the return
   used for depth. Predict a later bearing or return from a different
   centre. Test a surface explanation including routing delays.
   The source IDs, causal direction and measured changes must agree
   wherever the two reconstructions overlap.
3. Separate dimensionality from gravity. Link the measured source
   to a clock difference, beam area or free separation by the
   [finite implication on that preparation](../../../AGENTS.md#closing-a-physical-premise).
   A complete implication earns its predicted reading. Otherwise
   keep the tidal alternatives above.

This is one route. Equivalent independent readings can do the same
job. The existing records close only parts of this chain.

### A sufficient test in a locally Euclidean regime

The [six-station follow-up](SIX.md) tried this comparison on the
Spindle meters. The return time remains unresolved.

Suppose the source identities and calibrated returns give reciprocal
distances between a centre O and three probes and between the probes.
Use independent bounds on timing error, motion and curvature over
the survey. Form

$$
G_{ij}=(r_{Oi}^2+r_{Oj}^2-r_{ij}^2)/2 .
$$

In a Euclidean chart this is the Gram matrix of the three displacement
vectors from O. If its smallest eigenvalue exceeds the operator norm
bound on the combined error in G, every allowed chart in this class
requires three independent directions. A positive definite G supplies
coordinates by factorization up to an orthogonal transformation.
Use the measured distances from a fourth probe to O and the first
three probes to solve for its three inner products. With those
coordinates frozen, predict its distance to a fifth independently
located probe. Withhold that direct return. Repeat around a second
centre and compare on shared events. Changing the centre should leave
the predicted return invariant after the measured clock conversion.

This test establishes a local spatial reading within its error model.
Without an independent curvature or routing bound, the curved surface
construction above is still available. Replacing the distances by graph
hops or by a radius computed from the same fitted angular chart would
put the proposed answer into the test.

## Reproduce

Run from the repository root with the pinned dependencies. The
order audit verifies the full settlement records and prints every
case. No random initialization is needed for these replays.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.centred_order"
python -B -m "$p.centred_depth"
python -B -m "$p.field_transfer"
python -B -m "$p.flat_inbox"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_centred.py
cd Lean && lake env lean ../model/candidate_laws/unison_spindle/CentredOrder.lean
~~~
