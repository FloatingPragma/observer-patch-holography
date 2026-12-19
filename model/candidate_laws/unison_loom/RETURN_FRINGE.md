# Can a charge bring a second clock back to its owner?

**Home 271 has a four-crossing return on L2-9093.**
An additional comparison there would give a match with
probability 1 under equal accumulated turns and 0.00764
under the [one-turn loss on every flight](APPOINTMENT_CHART.md).
Both rival readings fit the native hands. The contrast
holds for any feasible number of extra whole turns per
period in that family. The home needs no distant clock
synchronization.

**Only the routes and ordinary signs have been recorded.**
The second frequency, its coupling to proper time and its
readout are new apparatus. The calculation predicts a test
of two proposed clocks on the same recorded transfers.
It supplies no measurement of proper time or mass.

[Spindle](../unison_spindle/CHARGED_FLIGHT.md) puts both
frequencies into the ordinary hand and records fresh signs.
The comparison here keeps Loom and adds a separate monitor.

[Reader](return_fringe.py) · [Register calculation](return_five.py)
· [Checks](test_return_fringe.py) · [Algebra](ExchangeSum.lean)
· [Ordinary hand comparison](EXCHANGE_SUM.md) · [Quiet seal proposal](APPOINTMENT_PROPOSAL.md)

## 1 · What returns?

Use [the same deliveries to 0 and 319](EXCHANGE_SUM.md#1--what-crosses)
and the active writes in the table. Follow a vacancy or
double by reading the two tuples of each contact in order.
Require the same mark throughout and stop on strict repair.
An ordinary sign ends a leg. Independently follow all the
[hands](TRAVEL.md) from their previous resets. These two
readers agree on every listed destination, sign address and
crossing. Write zero means local preparation. Positive starts
are just after the sign at the indicated home.

| History | Mark | Home | Start to end | Route | Ordinary signs in order |
|---|---|---:|---|---|---|
| L2-9093 | Vacancy | 271 | 4 to 7 | 271 → 268 → 271 → 269 → 271 | − + − |
| L2-9093 | Vacancy | 163 | 8 to 11 | 163 → 162 → 174 → 162 → 163 | + − + |
| L2-9093 | Vacancy | 209 | 11 to 14 | 209 → 211 → 208 → 211 → 209 | − − + |
| L2-7093 | Double | 40 | 0 to 3 | 40 → 144 → 40 → 43 → 40 | − − − |

For 271 the sign addresses are 268 on write 5, 269 on
write 6 and 271 on write 7. A monitor left at 271 can
meet the travelling monitor again at the end of write 7.
Read once there. Reading on the first visit back would
change the experiment. The recorded reset count selects
the end locally. Each edge occurs equally often both ways,
so fixed reciprocal scalar phases cancel.

## 2a · A proposed detector on these routes

Use two extra registers with cycle shift R on five positions.
The generator $(2I-R-R^\dagger)/2$ has Fourier eigenvalues
$1-\cos(2\pi j/5)$. The gaps from the ground to modes 1
and 2 are $(5-\sqrt5)/4$ and $(5+\sqrt5)/4$. Normalize
the lower gap to the hand rate. The upper rate is then
$\rho=(3+\sqrt5)/2$ times the lower. This choice uses
the [second transition](APPOINTMENT_PROPOSAL.md).
The native hand has only one quiet relative frequency.

Prepare $(|0,2\rangle+|2,0\rangle)/\sqrt2$ in the cycle
Fourier basis. Leave the first register with the owner and
swap the second along with the mark. Isolate both from the
ordinary hand resets and port rotations. At return, project
onto the preparation. If the two arms accumulate lower
angles $A,B$, the amplitude is
$(e^{-i\rho A}+e^{-i\rho B})/2$. This assumes coherent
transport, common calibration and unchanged ordinary routes.
Any imprint of which register was excited can reduce
visibility. The test compares the phases of the added
registers only.

## 2b · What distinguishes the clocks?

Use the proposed comoving period as unit in the travelling
chart. At $\Omega=\pi/6+2\pi n$ a revolution takes
$\lambda=2\pi/\Omega$. An arm starting at i and ending
at j after D writes and M flights gives the trial duration

$$
U=D+(k_j-k_i-M)\lambda .
$$

Here $k_i\lambda$ is the fixed home offset. Adding legs
around a return removes all offsets. The owner accumulates
$A=D\Omega$, the traveller $B=(D-M\lambda)\Omega$.
For any feasible n their difference is $2\pi M$. Thus

$$
P(\text{match})=\tfrac12(1+\cos(2\pi\rho M)).
$$

For $M=4$ the upper displacement is 0.47213595 turns from
an integer. A lower-gap comparison still gives 1. The
equal-turn alternative has $A=B$ and gives 1 at **both**
frequencies. At the supplied $n=78$ the [second calculation](return_five.py)
solves each flight from the light crossing, integrates proper
duration and evolves both five-position registers by matrix
exponentials. It finds $U=3-4\lambda=2.948772678762$ on
all four paths in both the steady and the growing chart
with growth 0.001 per period. Both charts give the same
probability. The test cannot distinguish their growth.

Allow a common locked ratio within 0.005 of $\rho$,
differential phase error at most 0.01 radian across the
whole trip, visibility $0.96\le V\le1$ and a read error
probability at most 0.001. Use $(1+V\cos\phi)/2$ before
the read error. The phase distance from zero in the
one-turn case is at least
$2\pi(0.47213595-4\cdot0.005)-0.01$. The match probability
is below **0.0440** there and above **0.9789** for equal
turns. These are calibration requirements. With zero
visibility both give 1/2. If the loss were 89 whole turns
on each crossing, the ideal match probability would exceed
0.996. This arithmetic control makes no claim that such
a flight fits the supplied appointments. An unrestricted
loss, a time-dependent link phase or uncalibrated coupling
can defeat the inference.

## Two options without a shared excitation

On L2-9093 the [reader](return_fringe.py) also selects
twelve closed vacancy routes with two legs each. Prepare a
single register in $(|0\rangle+|2\rangle)/\sqrt2$ and
project back after compensating the ordinary upper phase
for the recorded age. Assume aligned frames, ideal
visibility, absolute residual phase error at most 0.01
radian and read error at most 0.001 per measurement.
Use independent outcomes conditional on the paths and
calibration. The event here is **every read matches**.

* **One read per route, six routes.** Keep coherence across
  one ordinary reset. Match routes of the same age with
  two and six crossings. The starting homes and writes are
  (227,0) with (172,2), (29,19) with (267,0) and (80,26)
  with (70,34). The unknown common phase within a pair
  cancels in the difference. It can vary between pairs.
* **One read per leg, twelve routes.** Reset each extra
  register at the ordinary sign. Add (177,3), (289,5),
  (130,10), (311,12), (168,27) and (181,35). The leg
  phases add around each return, cancelling the home offsets.
  This version needs a common winding across routes.
  All 24 measurement addresses are distinct.

Write d for the distance in turns from the difference or
sum to the nearest integer. By the product formula for
cosines, the product of two ideal match probabilities
at fixed d is at most $\cos^4(\pi d/2)$. The two phase
errors can reduce $\pi d$ by at most 0.01. Bound each
pair by the smaller of one and
$\cos^4(\max(0,\pi d-0.01)/2)+0.002$ including read errors.

For six reads use $d=\mathrm{dist}(4\rho,\mathbb Z)$.
For 24 use $d=\mathrm{dist}(Dx-M\rho,\mathbb Z)$ on
each route with the common $x=n\rho$ modulo one.
Cover the entire circle with 4,096 equal cells. Reduce d at
each center by at most $D/8192$ before applying the bound.
Use 100-bit ball arithmetic and round the product upward
to $10^{-10}$. An independent fine grid with a derivative
bound checks the 0.05 threshold.

| Readings | Equal turns, lower bound | One turn lost per flight, upper bound |
|---|---:|---:|
| 6 | 0.99386 | 0.02784 |
| 24 | 0.97568 | 0.04631 |

These last bounds use the specified exact ratio. All three
designs condition on already identified routes. A fresh
run would need a rule for missed returns, apparatus
calibration and access to its own detector records. The
archived histories contain no such outcomes.

## Replay

~~~sh
python -B -m model.candidate_laws.unison_loom.return_fringe
python -B -m model.candidate_laws.unison_loom.return_five
python -B -m pytest -q model/candidate_laws/unison_loom/test_return_fringe.py
~~~
