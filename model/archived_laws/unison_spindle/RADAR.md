# A return timed by observer 0

**The direct identification of the hand with a de Sitter clock
makes an extreme prediction.** On L2-6093 observer 0 receives
a late chain of dependencies through home 264 and back. Under
that identification, a light pulse sent at write 2 to an ideal
mirror at 264 must be able to return before write 3. An
immediate return would take less than $3\times10^{-177}$
of one period. No such mirror measurement is in the archive.
The bound exposes the scale of the clock assumption.

[Observer calculation](radar.py) · [Routes and bounds](radar.json)
· [Independent checks](test_radar.py) · [Lean inequalities](Fringes.lean)

[Continuous clock comparison](COAST.md) tests the additional
hypothesis that a moving hand keeps proper time on these routes.
The original placements fail that test at the ordinary calibration.

## 2b · A conditional three-dimensional reading

Use [Spindle's own delivered histories](manifest.json) on the
four 320-home spheres. Rebuild the local appointment order,
neighbour lists and corner incidence from those packets.
The active operations use the same addresses as Loom. Take
its [proposed spatial coordinates](../unison_loom/cutoff_events.json)
as a calibrated chart. Its 962 sites include 320 home events,
480 seam events and 162 loop events per write.

For each history check 4,640 directed or symmetric travel
constraints in integer units. A hand can visit its three
appointments in order. The loop and link updates, loop
copies and imports of previous roots have positive time
slack. Aligned boundaries are a choice in this construction.
All internal optical offsets lie in the interval from 0 to
0.84. The constraints hold for optical periods from 0.84 to 1.
The paired opposite distances exceed 2. The checks cover
active dependencies. They assume preparation, computational
slack and admission of each write. The global consent check
and the later seal exchange have no flight times assigned here.

In the chart of receiver i use $x_j-x_i$ for each event.
Its direction gives two angles and its norm gives the
comoving radius. In a flat de Sitter slicing with comoving
observers and period P the proper range on a chosen slice
is $a(\tau)\|x_j-x_i\|$. Successive optical periods have
ratio $q=\exp(-HP)$. For each of the following choices every
required active comparison fits on all four spheres.

| Reading | First optical period | Ratio q |
|---|---:|---:|
| Expanding | 1 | 0.999 |
| Steady | 1 | 1 |
| Contracting | 0.84 | 1.001 |

This places a finite set of comparisons about the receiver.
It supplies the positions, permits waiting and treats the
hand turns as operations at the assigned events. It does
not derive the hand's elapsed time along a moving trajectory.
In particular, increasing the number of received reports
measures the growth of a survey. It cannot select growth
of physical separations.

**Why three dimensions?** Regenerating the
[opposite-pair certificate](../unison_loom/cutoff_dimension.py)
from the parent lists gives the same 81 short cycles.
Under [the common arrival cutoff and physical misses](../unison_loom/CUTOFF.md#2b--four-labels-suffice-to-exclude-a-plane)
the parity argument excludes a plane with flat distances.
Dropping the physical misses lets all 962 sites fit on a
line at successive separations of $10^{-7}$. Its diameter
is 0.0000961. The smallest allowed time on any required
link is 0.000518. Both descriptions preserve all recorded
sign probabilities when the turn is a local operation.

## One early measurement that would constrain the conversion

Use light speed one. Assume fixed comoving homes, physical
communication along each recorded previous-version import,
and one common proper duration P per active write for observer
0. There is no need to synchronize offsets at other homes.
Let $\alpha=HP>0$ and normalize the remaining optical distance
at observer 0's write 2 to one.

Choose the fewest neighbour steps to a home with no route
in two passes under the following rule. Allow signals to
pass through all ordered appointments in a write and then
to every holder of each affected corner. Also allow the
reverse of any such route. Break ties by address. Require
time for a later chain back before the active stop. These
choices depend only on the reported address lists and length.

For L2-6093 the path is
$0,3,1,12,6,7,4,100,264$. Start at 0 on write 149, follow
one parent import per step, reverse the path and finish at
0 on write 165. The returned dependency need only carry
a commitment. These are real inclusions in the journals.
Let d be the distance to the target in these optical units,
m the path length, L the last active label and $k=L-2m$.
The chain implies

$$
2d\le B=e^{-\alpha(k-2)}(1-e^{-2m\alpha}) .
$$

This is also an upper bound for an immediate earlier radar
return from a comoving ideal mirror. In observer periods its
duration u would satisfy $1-e^{-\alpha u}=2d$, hence
$u\le-\log(1-B)/\alpha$.

To use the hand as **the** comoving de Sitter modular clock,
assume the [paired-clock correspondence](../unison_loom/CUTOFF_CLOCK.md)
$\alpha=2\pi\Delta u_{\rm mod}$ and the supplied Spindle
reference $x=\log(3)\Delta u_{\rm mod}$ modulo whole turns.
Use the low-angle lower edge of the separate 40-fold active
likelihood test. Positive extra turns increase the inferred
rate. Here $\alpha>2.34$ and $k\ge28$, so B decreases
throughout each allowed range. The table rounds the resulting
upper limits outwards. The clock inference assumes common
stationary calibration across the tested signs, including
transported hands.

| History | Target | Late labels at 0 | Largest direct return in periods | Upper limit on HP if the early return misses |
|---|---:|---:|---:|---:|
| L2-6093 | 264 | 149–165 | $3\times10^{-177}$ | 0.01797 |
| L2-7093 | 40 | 71–87 | $4\times10^{-75}$ | 0.03643 |
| L2-8093 | 85 | 46–66 | $7\times10^{-46}$ | 0.05700 |
| L2-9093 | 40 | 28–44 | $6\times10^{-29}$ | 0.08503 |

The last column instead assumes a direct return **cannot**
arrive by write 3. Then $1-e^{-\alpha}<2d$, so
$1<\sum_{j=k-2}^{L-3}e^{-j\alpha}$. The boundary is the
unique positive root where that decreasing sum reaches 1.
An independent calculation sums the terms at 240 decimal
digits. The last column conflicts with the direct clock
conversion on every tested history **if** the miss is physical.

The same lower bound follows from two physical one-way misses
under the single-cutoff convention. Write C for cutoff, E for
emission and T for the home event. If 0's write 1 misses the
target's write 3 and the target's write 2 misses 0's write 4,
then

$$
T_0(3)\le C_0(4)<E_j(2)+d\le C_j(3)+d
  <E_0(1)+2d\le C_0(2)+2d\le T_0(2)+2d .
$$

The two self imports justify the bounds on emissions.
A slow relay can arrive late even when a direct pulse would
arrive early. The absence of a route in the lists leaves
the physical miss open. A timed direct reply with bounded
processing delay, or a theorem identifying these cutoffs
with physical signal reach, would decide this comparison.

## 2a · Does an assigned travelling clock agree?

The [Loom example](../unison_loom/APPOINTMENT_CHART.md)
permits 78 extra low turns per write. A steady chart and
one expanding at $HP=0.001$ both fit the available flight
windows. On the delivered Spindle addresses, recompute the
offsets, windows, chord bounds and geodesic flight durations.
Place each contact turn and any link transfer at departure,
two low revolutions after the common window opens. A flight
loses exactly one revolution of proper duration. Advance the
hand for the remaining proper time between successive operations
in the same instrument frame. The adjustable launch speeds
give equal sign probabilities for the two charts.

On the original central hand this interpolation preserves
every tested probability to $2.4\times10^{-12}$. On Spindle
both charts lose to the ordinary discrete prediction by
401.52 natural log units on L2-6093 and over 35 on every
other history. This tests a particular placement of operations,
speed rule and calibration. It excludes neither expansion
nor all moving-clock assignments. The conditional three-dimensional
placement above makes different timing assumptions.

[Flight reader](flight.py) · [Timing and sign comparisons](flight.json)
· [Tests](test_spindle.py)
