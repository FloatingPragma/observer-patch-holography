# Can the moving hand use the same calibration as a clock at home?

**2a · On the four Unison Loom settlements, the hand signs challenge
one reading of the three [appointment charts](CUTOFF.md).** Give a
clock at home one proper period per active write. Let a moving hand
visit its recorded appointments and acquire at most 0.60 radians per
unit of its own proper time, in either direction. Even with free
appointment times, waits and accelerations, that reading predicts
the signs poorly. The result uses the proposed positions. The
addresses of the starting and finishing homes alone give little
evidence against this clock.

**2b · There is an exact ambiguity.** Keep every appointment and
all three scale histories. Two different motions between appointments
can give every sign the same probability at different proper durations.
An independent rate or motion measurement is missing. Loom is a
candidate. The final law is open.

[Reader](route_clock.py) · [Reverse traversal and controls](test_route_clock.py)
· [Scalar inequalities](RouteClock.lean) · [Sign calibration](CLOCK_FIT.md)

## Which observer can repeat the test?

Receivers 0 and 319 compare the same [deliveries](manifest.json)
on L2-6093, 7093, 8093 and 9093. Count each sign once through
local write 24. A hand starts at preparation or reset. Follow the
three appointments **at the current home** in order. At an odd
exchange the hand continues down the other home's remaining list.
It may cross again. A repair of opposite loads changes the loads
without exchanging hands. End the interval at the sign and reset.
In earlier silent writes the hand returned to its origin.
There are 5,272 complete intervals. The reverse check starts at each
sign and reads the comparison words backwards.

Use the [L1 fit](clock_fit.json) of 0.525344 radians per write
from 984 other signs at receivers 0 and 79. Its individual 95%
outer interval runs from 0.4542 to 0.5956 under the common
increment model. As a sensitivity test allow 0.60 in proper units.
Identifying this calibration with a rate at rest is a hypothesis.
The comparison uses familiar data. The numerical tests below are
individual retrospective comparisons. They have no correction
for choosing the question after inspecting the settlements.

## 2b · Allow every timing of a route

Let \(A\) count writes from reset through the sign. Use the same
comoving coordinate system between boundaries. In optical time
\(\eta\), require total duration \(D\le A\), scale \(a\ge f=0.998\)
and comoving elapsed time \(\int a\,d\eta=A\). The three charts
meet these conditions. For a write with optical period \(P\le1\)
and ratio \(q\), the scale at offset s is

\[
 a(s)=\frac{1-q}{-\log q}\frac{1}{P-(1-q)s}.
\]

The first factor lies between 1 and q. The denominator is at most
\(P\max(1,q)\). At \(q=1\) use \(a=1/P\).
No observation here establishes these normalizations.

Sum the straight optical lengths of the visited legs to get R.
Every timelike route through those positions has speed \(v<1\)
with \(\int v\,d\eta\ge R\). Set \(p=R/A\) and
\(u=\sqrt{1-p^2}\). The unit-vector bound
\(pv+u\sqrt{1-v^2}\le1\) gives
\(D-\int\sqrt{1-v^2}\,d\eta\ge A(1-u)\)
by integration and \(D\le A\). Thus the hand's proper duration obeys

\[
 T=A-\int a(1-\sqrt{1-v^2})\,d\eta
 \le A(1-f+fu).
\]

This bound drops the individual appointment times and allows
any additional travel. It still holds when R is any certified
lower bound on route length. In the endpoint control, keep only
the last write's home displacement and give each earlier write
its full comoving allowance.

## 2a · A single test for all paths in the bound

Use the [sign analyser](CLOCK_FIT.md). Its conditional probability
of plus at phase x is \(b+\Re(c e^{-ix})\). The design comes
from transactions and opening differences. The signs cannot
influence that design. For an absolute rate bound w and a proper
duration bound T, take the extrema on \([-wT,wT]\) including
interior turns. Let p be the L1 forecast at phase \(0.525344\ldots A\).
Project p onto the allowed probability interval to obtain q.
Both are fixed before reading this sign.

Score plus by \(p/q\) and minus by \((1-p)/(1-q)\). For any
allowed conditional probability r the mean factor minus one is
\((r-q)(p-q)/(q(1-q))\le0\). This allows mixtures and changes of
path based on earlier signs. It requires the conditional analyser
to remain valid given that past and the design. Multiplying the
factors gives a test with mean at most one. A log score of at least
seven therefore has probability at most \(e^{-7}\) under a fixed
such comparison. Each row below uses the same signs.

| Route assumption | L1 rate bound | 0.60 | 0.80 |
| --- | ---: | ---: | ---: |
| Fixed appointments, steady | 51.27 | 32.14 | 8.25 |
| Fixed appointments, growing | 52.18 | 32.92 | 8.60 |
| Fixed appointments, shrinking | 95.12 | 73.12 | 40.67 |
| Times free, same positions | 20.25 | 8.69 | 0.25 |
| Times free, at least 80% of route length | 7.20 | 0.55 | 0.00 |
| Home endpoints alone | 0.87 | 0.01 | 0.00 |
| [Line control](CUTOFF.md#control-without-the-opposite-misses) | 0.00 | 0.00 | 0.00 |

At the L1 bound and with free times the four scores are 7.83,
4.04, 3.33 and 5.05. Only the first individually reaches seven.
With the fixed steady appointments the 19 signs from origin 0 score
0.25 and the 176 signs without an exchange score −0.12. Neither
subset suffices.

**Is the effect specific to charge?** Of the intervals, 3,044
start at a single load, 1,908 retain a vacancy or double and 320
lose it. A hand follows its load through odd exchanges. After
a strict repair it carries a single until reset. With the fixed
steady appointments the three scores are 40.42, 8.51 and 2.33 at
the L1 bound. Freeing the times leaves 16.77, 2.45 and 1.03.
Most of the evidence comes from the single loads. The retained
sample alone cannot settle the freely timed comparison.

## 2b · Keep the appointment times

The largest proper duration between two events of optical
separation \((e-s,r)\) is the timelike geodesic duration. For
\(h=-\log q\) and \(U(s)=P-(1-q)s\) it is

\[
 \frac{2}{h}\operatorname{asinh}
 \left(\frac{(1-q)\sqrt{(e-s)^2-r^2}}{2\sqrt{U(s)U(e)}}\right).
\]

At zero h use \(\sqrt{(e-s)^2-r^2}/P\). To see the maximum,
align velocity with displacement and choose constant momentum k
so that \(v=k/\sqrt{k^2+a^2}\) integrates to r. This is possible
by continuity and strict monotonicity. The tangent of
\(a\sqrt{1-v^2}\) has slope \(-k\) throughout the leg. Its
integral bounds every other velocity with the same displacement.
Substituting U in the distance and duration integrals and eliminating
k gives the displayed expression. The tests solve for k independently
by quadrature. Add these maxima on the actual route for the first
three rows of the table.

If each leg takes that maximum and the rate is constant, allow any
rate from \(-4\pi\) through \(4\pi\). The L1 forecast beats all of
them by at least 61.48, 62.15 and 103.60 natural log units in table
order. The best sampled rates are near 0.755, 0.759 and 0.837.
The line control can match the forecast within 0.01. The reader
bisects frequency cells using the [log probability bound](CLOCK_FIT.md)
with duration in place of age. These are floating point comparisons.
The best sampled and upper log probabilities differ by less than
0.001. Faster rates outside this band remain untested.

## An exact tie with different motions

Every hand leg in the four integer charts satisfies
\(400r^2<399(e-s)^2\) even at the smallest period of 0.84.
Choose any proper fraction \(0<u\le1/20\). Travel at constant
optical speed \(v=\sqrt{1-u^2}\) in two straight segments. At
the time midpoint displace the spatial midpoint perpendicularly
by \(\sqrt{v^2(e-s)^2-r^2}/2\). Both halves have the required
speed. Each leg now takes u times its comoving duration.
The comoving durations telescope to A even when hands exchange.
At rate \(\theta/u\), with \(\theta\) the L1 calibration, the phase
is exactly \(\theta A\). This works simultaneously for every hand,
every choice of exchange and all three scale histories.

This example supplies bends without a cost or a separate detector
response. It tests what can be inferred when only the appointments
and the sign analyser constrain the motion. Comparing two paths
with measured speeds or comparing a moving and a stationary copy
of a calibrated oscillator would restrict this freedom. The
journals still admit a turn imposed by the apparatus. No charge
species or rest energy follows.

Run from the root with
`python -m model.candidate_laws.unison_loom.route_clock`.
