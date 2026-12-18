# A return in four contacts

**2a · A sender reads its own reply.** On the settled Loom
sphere L2-7093, home 0 saw a vacancy leave at write 5.
Home 48 received it at 6 and gave it back at 7. Later in
that same write home 0 recorded its return. Each transfer
was measured at both ends. There are **129** such four-contact
returns on the four larger spheres. Independent electric and
loop measurements resolve their average direction. The
travel time of light remains open.

**2b · An expansion test.** On L2-8093 home 168 recorded
the same route twice with a double. The gaps between sends
and between receipts both equal 15 cycles. Home 169 has the
same property on its own clock. If the two homes are comoving
with steady clocks, expansion requires an increase in effective
travel speed in at least one direction. This rules out treating
both trips as direct light returns under those assumptions.
It leaves a slower signal with variable delays available.
Unison Loom is a candidate. The final law remains open.

[Plan and follow-ups](LOAD_SIGNAL_PLAN.md) · [Settlements](manifest.json)
· [Routes](load_signal.json) · [Meter](return_meter.json)
· [Hands](return_clock.json) · [Distances](return_range.json)
· [Lean implications](LoadReturns.lean) · [Independent tests](test_load_signal.py)

## Inspect the actual comparisons

From the repository root run
`python -B -m model.candidate_laws.unison_loom.return_view loom-returns.html`
and open the file offline. Compare the two trips from 168,
the trip from 0 and the silent control. The [builder](return_view.py)
reads both sides of the selected contacts. Each card displays
the stored before and after loads. The last panel calculates a
requirement on a proposed interpretation of the two trips from 168.

![Four comparisons from home 168 on L2-8093](loom_returns.png)

## 1 · What survives each repair

Use the [unaltered law](law.py) and the [delivered journals](manifest.json)
after settlement. Receivers 0 and 79 on L1 or 0 and 319 on L2
check the same active commitments. A contact is addressed by the
pair and its occurrence. A local cycle is the interval between
successive visits to the same slot of a home. It spans three
local appointments. Receipt of a packet later adds no active
cycles here. No private state or twin run enters the readings.

Call 1 a single, 0 a vacancy and 2 a double. At a contact of
a single with a discrepancy of sign k (−1 or +1), the
[repair](../chime/sphere.py) sends the discrepancy across or
leaves it in place. The combined load is conserved. The
comparison sign alone decides the allocation. Its electric
mean cancels in the opening difference. For the finite audit
the sign for every other appointment is held fixed, including
those at even totals where it was unused. This is a comparison
of admissible load records. It does not hold field and hand
outcomes fixed under an altered history.

Take A holding the discrepancy and B a single. Hide this one
allocation. The [reader](load_signal.py) follows the branch
where B receives it. Before the first contact back with A,
require a single at every new encounter in both branches.
The discrepancy can wait or move. It never splits or meets a
second discrepancy in this part of the transmitting branch.
The same carrier address in the other branch has a single.
At the first contact back with A require A to be a single
in the transmitting branch. If either branch would have stopped
before the return, the test cannot use it.

Let b be 1 for a send, 0 for a hold. The actual incoming partner
load at A is \(1+kb\). Reading whether that number differs from
one recovers b at the selected contact ([Lean](LoadReturns.lean),
`read_tag`). A needs only this one value to read the answer once
the event is identified. Finding and certifying the eligible
events uses shared records. This is a retrospective comparison.
There was no active protocol announcing the next arrival to A.

**Check the identification.** Changing one allocation puts
opposite unit differences at its two ends. A subsequent
comparison with a single changed input moves the difference
to just one output, since each output is monotone in the sum
and the total changes by one. A comparison of both differences
cancels them. The sparse calculation visits only affected
contacts. An [independent calculation](test_load_signal.py)
starts from the initial loads, omits the launch coin entirely,
runs both assignments through every gate up to reception and
checks the stopping counts, path and detector. The earliest
and latest legal service orders agree. Reordering disjoint
contacts preserves the local path by commutation.

| Addresses, including holds | L1 | L2 |
|---|---:|---:|
| Eligible send or hold at opening of a contact | 1,201 | 11,326 |
| Failed isolation or terminal test at A | 744 | 6,670 |
| Archive ended before a return | 134 | 541 |
| Other branch stopped earlier | 18 | 104 |
| Identified return reading | 305 | 4,011 |
| Of these, sent | 146 | 2,033 |
| Sent and transferred back into A | 74 | 1,049 |
| Both load assignments agree after reception | 67 | 677 |
| Actual four-crossing trips through a third home | 10 | 129 |
| Matching four-contact controls, held at launch | 8 | 115 |

A path in the last two rows uses A, B, C, B, A. The
transmitting branch must actually return the unit into A.
For a hold, the middle two comparisons record only singles.
In the strict subset the alternatives have identical loads
after reception, hence identical later load histories and
stopping decisions. Only 11 of the 129 trips satisfy that
additional condition. Neither of the two repeated double trips
does. All records refer to the actual settlements. The counts
share events and do not represent independent trials.

## What the two ends recorded

| Sphere | A → B → C and back | Kind | Four write labels | A cycles | C cycles |
|---|---|---|---|---:|---:|
| L2-7093 | 0 → 64 → 48 | vacancy | 5, 6, 7, 7 | 2 | 1 |
| L2-8093 | 168 → 171 → 169 | double | 34, 34, 35, 36 | 2 | 1 |
| L2-8093 | 168 → 171 → 169 | double | 49, 49, 50, 51 | 2 | 1 |

For the second and third rows seam 304 connects slot 2 of 168
to slot 1 of 171. Seam 306 connects slot 2 of 171 to slot 3
of 169. Thus the two contacts with the same write label are
ordered at 171. Each leg exchanges (2,1) to (1,2) in travel
order. The route returns a discrepancy of the same kind.
There is no assertion that a single object persisted for the
15 cycles between the launches.

Among the 129 trips the pairs of cycle counts (A,C) are
(2,1) on 116, (3,2) on 11 and (4,3) on two. **The difference
of one cycle is built into this selection.** The outward
handoff to C must precede the next meeting with A, which would
otherwise terminate tracking. On returning from C the first
meeting with A closes the route. The two portions at B thus
span the complementary parts of one appointment cycle. The
difference by itself supplies no propagation speed. Two other
routes repeat after 52 and 133 cycles but exchange a vacancy
on one trip and a double on the other. Keep them separate.

## 2a · An electric check without the load readout

Keep the routes and directions fixed. Do not fit a trajectory.
At a selected contact orient the transfer positive into the
lower-numbered home. The source sign k and the direction along
the route predict a signed gain J of +1 or −1 for a send and
zero on the two middle contacts for a hold. Use the two opening
reports only through their average o, the closing c and the
four quadratures at the two incident loops through z, as in
[electric balance](BALANCE.md). In the notation of that section
\(B=C\,\mathrm{diag}(6/\deg)/3\). Test the prediction
\[
 Y_t=c_t-o_t+Bz_t,\qquad E[Y_t]=J_t .
\]

Here the conditional settings are the contrast signs and
preparation. One can condition on the full contrasts as well.
Given them, under the calibrated instrument, the remaining
errors in c, o and z are independent with variances 3, 3 and
\(3(13/25)\). The mean cancellation uses the measured loop
force, including on the silent control. For an array w of
signed weights count each physical report once and use
\[
 {\rm Var}\langle w,Y\rangle
 = 6\|w\|^2 + 3(13/25)\|wB\|^2
\]
with time as the first index of w. The shared loop terms are
retained. The [test](test_load_signal.py) builds coefficients
again from each named instrument address. The signs used by
the route finder depend only on opening **differences**. Using
one opening side by itself would bias the measurement.

| L2 comparison | Unique readings | Mean signed response ± one SD |
|---|---:|---:|
| Leaving A | 129 | 0.906 ± 0.222 |
| Into C | 129 | 1.025 ± 0.222 |
| Leaving C | 129 | 0.919 ± 0.222 |
| Into A | 129 | 0.948 ± 0.222 |
| Both C contacts | 258 | 0.972 ± 0.157 |
| Both C contacts, trips through 24 | 114 | 0.747 ± 0.236 |
| All four contacts | 510 | 0.936 ± 0.113 |
| Both C contacts on holds | 230 | 0.463 ± 0.166 |

The expected means are one except for the last, where zero is
expected. The last reading is **2.79 standard deviations above
zero**. The difference of sent and silent means on that first
test is \(0.509\pm0.229\). The silent excess deserves a check.

For the [follow-up](return_meter.py), drop first and last
writes from both samples and substitute
\(Y'_t=o_{t+1}-c_{t-1}+Bz_t\). The neighbouring closing and
opening measure the same electric means across each boundary.
For \(uY+vY'\) the coefficients of \(c_t,o_t,z_t\) in the
projection are \(u w_t-vw_{t+1},-uw_t+vw_{t-1},(u+v)w_t B\).
This accounts for common readings.

| Interior C contacts | Sent, 253 | Held, 228 | Difference |
|---|---:|---:|---:|
| Within write | 0.967 ± 0.159 | 0.422 ± 0.167 | 0.545 ± 0.230 |
| Adjacent reports | 1.174 ± 0.159 | 0.068 ± 0.167 | 1.106 ± 0.230 |
| Average | 1.071 ± 0.136 | 0.245 ± 0.144 | 0.826 ± 0.198 |

The average distinguishes sent and held by 4.17 standard
deviations. The silent discrepancy between the two methods
is 2.09 standard deviations. The second reading does not
reproduce the first excess. The discrepancy is left visible.
On the interior sent contacts, test a one-write timing shift
by projecting \(Y-J_{\rm shifted}\) on \(J-J_{\rm shifted}\)
and dividing by the squared length of that difference. A pure
shift predicts zero. The unshifted ledger predicts one. The
measurements give \(0.989\pm0.103\) against an early response
and \(0.970\pm0.103\) against a late one. These are conditional
Gaussian comparisons on overlapping data. They time the
electric response to an identified local transfer. They do
not time a ray between different stations.

## How far do the hand readings take us?

Keep the 99 L2 trips ending by write 52. An exchange triggers
the hand measurement at the end of its write. For A use the
reset in the launch write through the read in the return write.
For C use receipt through release in the same manner. Include
any intervening reset. Trace the actual hand to its detector.
A reading that ends at another home belongs to the clock at
its origin. Require that the ages add to the entire span.
Count a sign only once. The phase samples cover write-end
intervals. Identifying them with the gaps between like slots
requires a stable offset of that slot within a cycle.

For example the hand reset at 0 on write 5 of L2-7093 gives
plus at 64 on write 7 after two increments. The hand reset at
48 on write 6 gives minus at 16 on write 7 after one. Their
predicted plus probabilities are 0.751 and 0.130. The
[hand comparison](return_clock.py) uses the same [sign
likelihood](CLOCK_FIT.md) with the 0.525344 radian L1 rate
held fixed. A second propagation by spectral exponentiation
matches every L2 probability through 52 within
\(5\times10^{-10}\) on the reference run. This checks numerical
agreement on these records. No sign determines which trip
is selected.

| Sample | Signs | Log gain over zero phase | Gain over one extra increment per sign |
|---|---:|---:|---:|
| Sender | 107 | 20.53 | 0.75 |
| Reflector | 99 | 9.47 | 0.56 |
| Union | 205 | 29.96 | 1.31 |
| Union through 24 | 121 | 17.13 | −1.03 |
| Repeated double trips alone | 4 | −0.10 | 0.22 |

The signs distinguish a running clock in the pooled responders.
The extra increment and the four-sign clock remain unresolved.

### Subtracting the reflector's wait

Allow a different phase per write at sender A and reflector C.
On a two-cycle trip with a one-cycle wait the residual in
[modular units](MODULAR_CLOCK.md) is
\[
 U=(2\theta_A-\theta_C)/\log 3 .
\]
This uses the supplied five-level reference, no extra winding
and the same conversion of phase into duration. Use disjoint
sign sets. Invert the likelihood ratio against the fixed L1
point forecast Q. At the true law L, \(E_L[Q/L]\le1\). Retain
all boxes with upper log likelihood at least \(\log Q-\log20\)
using the [phase grid and Taylor bound](clock_fit.py) for each
sample. Take the smallest and largest U in the union. The
following are separate conservative 95% intervals on
\([0,2\pi]^2\) under their respective calibrations.

| Common rates assumed within | A signs | C signs | Outer interval for U |
|---|---:|---:|---:|
| Echo spans only, omitting one sign shared between roles | 106 | 98 | −0.305 to 7.067 |
| All writes through 52 at homes having only one role | 809 | 654 | 0.357 to 0.551 |
| Just homes 168 and 169 through 52 | 12 | 8 | −5.720 to 11.439 |

Only the second calibration resolves a positive duration.
It assumes a stable rate per role even away from the
echoes. Both endpoints in 83 two-cycle trips belong to
those disjoint groups, including the two repeated double
trips. Under the additional assumptions of a static geometry,
no other waits and a common known speed v, the corresponding
one-way range would be \(vU/2\) in modular time units.
No speed was measured this way.

## 2b · Can the same signal travel twice in an expanding chart?

Use only the two double trips on L2-8093. Interpret A and C
as fixed comoving stations at positive separation in the
[flat slicing](SKY.md) of de Sitter space. Attribute the
exchange with B to a travelling signal. This test does not
give B an additional fixed position. Assume each station has
its own constant conversion of cycles to comoving proper time
over these observations. Synchronization, equal rates and a
particular optical normalization are unnecessary.

Let a be the interval between the two sends on A. It is also
the interval between the two returns on A. Let c be the
corresponding common interval between the two arrivals and
between the two releases on C. Each is 15 cycles of its own
clock. If the outward durations are x and y and the inward
durations u and v in comoving proper time, then
\[
 y-x=c-a,\qquad v-u=a-c.
\]
At least one leg therefore takes no longer on the second trip.

At positive constant expansion rate H define
\(F(t)=1-e^{-Ht}\). A radial path starting at time S, taking
time t and covering a comoving distance d obeys
\[
 H d = e^{-HS}\,\bar v\, F(t)
\]
when the scale factor is \(e^{HS}\) at departure. The speed
\(\bar v\) is the mean velocity component toward the destination
weighted by \(e^{-H\tau}\) over elapsed time \(\tau\).
A wait contributes zero. A direct light ray has unit speed
in these units. The test needs positive net advance.
It allows different speeds in the two directions.

* If \(c\le a\), the second outward time is at most the first.
  Thus \(F(y)\le F(x)\), and the later outward speed must
  be at least \(e^{Ha}\) times the earlier one.
* If \(a\le c\), the same argument on the return gives a
  factor at least \(e^{Hc}\ge e^{Ha}\).

[Lean](LoadReturns.lean) checks the implication from the two
gaps and the propagation equations, including monotonicity
and the contradiction for fixed positive speeds. Hence an
unchanged effective speed on each leg, in particular two
direct light returns, fails for **every** positive H with
these endpoint and clock assumptions. The actual law permits
waiting, and this sample selects particular itineraries.
The theorem excludes no de Sitter reading in which this
messenger has sufficiently variable speed, or in which the
stations have a different interpretation.

### How large a change is required?

Write \(\gamma\) for H times one sender cycle. The floor on
the speed ratio is \(e^{15\gamma}\). For example if an
independent calibration limited both ratios to 1.1, then
\(\gamma\le0.006355\). That calibration is an example.

| Hypothesis for one cycle | Minimum factor on at least one leg |
|---|---:|
| Constant separations and clock rates | 1 |
| [Area rule and Planck time](LATE_SIGNAL.md#area-and-one-planck-time-per-write), γ = 0.155170 | 10.25 |
| [Hand matched to optical flow](MODULAR_CLOCK.md), γ = 3.004549 | \(3.74\times10^{19}\) |

**A control that fits all eight contact times.** For just A
and C give both one time unit per cycle. Set the first send
to time zero. Allow a clock offset at C. Keep the one-unit
reflector wait. Take equal speeds in both directions of each
trip. With \(z=e^{-\gamma}\), put
\[
 f=\frac{z(1-z)}{\gamma(1+z)},\qquad
 x=y=-\log(1-\gamma f)/\gamma,\qquad u=v=1-x.
\]
Choose the second speed \(1/2\), the first \(e^{-15\gamma}/2\)
and \(d=f e^{-15\gamma}/2\). The four integrals of velocity over
conformal time give the same d. At zero expansion take
\(f=x=1/2\), giving \(d=1/4\). The [calculation](return_range.py)
and [direct quadrature](test_load_signal.py) check both the
expanding and constant-distance examples. The speeds and
distances are supplied. This is an endpoint example only.
It makes no claim about a common translation of other observers.

**What would decide the geometry?** The spacetime paper's
[`prop:pair-history-clock`](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010) needs balanced optical directions, the
[limiting current clock](SKY_CURRENT.md) and an actual change
of fixed separations. Here one can identify a returning
signal and check clock readings on the same events. An
independent bound on its speed variation or on unrecorded
delays is still missing. A useful next comparison is the
arrival of that same unit through the separate loop response
at more than one receiver, with the local contact contribution
removed. The [late information](LATE_SIGNAL.md) already
distinguishes some remote responses. A measured earliest
arrival and a geometry identifying it with a null front
remain open. These results provide no gravity measurement
or particle assignment.
