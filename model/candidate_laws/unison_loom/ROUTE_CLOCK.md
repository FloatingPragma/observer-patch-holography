# Can motion account for the difference between the two clock readings?

**2a · A common clock fails on its first turn.** Treat a level 1
write as one period at rest. Give a travelling level 2 hand the same
unknown rate per unit of proper time. Let it wait, turn, accelerate
and visit the recorded appointments at any compatible times.
On the two proposed placements the signs challenge every rate
from zero through \(2\pi\) radians per period. This test assumes
a common scale for the two levels and bounds on the route lengths.

**2b · Extra turns can reproduce every sign probability.**
A clock making two more turns per rest period passes the same
comparison exactly, with a specific change of motion. Independent
calibration inside a period remains open. These are Unison Loom
readings. The final law has not been found.

[Reader](route_clock.py) · [Checks](test_route_clock.py)
· [Scalar inequalities](RouteClock.lean) · [Sign calibration](CLOCK_FIT.md)

## Which observer can repeat the test?

Use all 7,425 sign intervals of the [journey comparison](TRAVEL.md).
Receivers 0 and 319 compare the same [deliveries](manifest.json)
on L2-6093, 7093, 8093 and 9093 through local write 52 or the earlier
stop. Count each sign once. Follow the [recorded transfers](travel.py)
from preparation or reset to the sign at the final address.
An odd exchange changes which home list the hand follows. A repair
of opposite loads changes the loads without exchanging hands.
The [reverse check](test_travel.py) starts at each sign.

The [L1 fit](clock_fit.json) of 0.525344 radians per write comes
from 984 other signs at receivers 0 and 79. The common rate test
carries the uncertainty of that calibration. All comparisons
are retrospective. The individual bounds assume the conditional
sign law and have no correction for selecting questions on familiar
data. The two levels use different preparations and bookings.
No experiment here establishes a common physical time unit.

## 2b · Allow every timing of a route

Let \(A\) count writes from reset through the sign. Use the same
comoving coordinate system between boundaries. In optical time
\(\eta\), require total duration \(D\le A\), scale \(a\ge f=0.998\)
and comoving elapsed time \(\int a\,d\eta=A\). Both [sets of appointments](TRAVEL_CLOCK.md)
meet these conditions for the steady, expanding and contracting
examples. For a write with optical period \(P\le1\)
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
any additional travel. To cover both placements take the shorter
of the two total lengths separately for every sign. More generally
R can be any certified lower bound on that length. In the endpoint control, keep only
the last write's home displacement and give each earlier write
its full comoving allowance.

## 2a · A single test for all paths in the bound

Use the [sign analyser](CLOCK_FIT.md). Its conditional probability
of plus at phase x is \(b+\Re(c e^{-ix})\). The design comes
from transactions and opening differences. The signs cannot
influence that design. For an absolute rate bound w and a proper
duration bound T, take the extrema on \([-wT,wT]\) including
interior turns. Let p be the L1 forecast at phase \(0.525344\ldots A\).
Widen the interval by
\(10^{-7}\) on each side for numerical sensitivity and project p
onto it to obtain q.
Both are fixed before reading this sign.

Score plus by \(p/q\) and minus by \((1-p)/(1-q)\). For any
allowed conditional probability r the mean factor minus one is
\((r-q)(p-q)/(q(1-q))\le0\). This allows mixtures and changes of
path based on earlier signs. It requires the conditional analyser
to remain valid given that past and the design. Multiplying the
factors gives a test with mean at most one. A log score of at least
seven therefore has probability at most \(e^{-7}\) under a fixed
such comparison. Each row below uses the same signs.

| Allowed motion | L1 rate bound | 0.60 | 0.80 |
| --- | ---: | ---: | ---: |
| Fixed original appointments, steady | 64.27 | 40.38 | 10.80 |
| Fixed fractional slots, steady | 27.04 | 10.27 | −0.06 |
| Any of the six timed charts per sign | 26.52 | 10.23 | −0.06 |
| Times free, original positions | 23.87 | 9.68 | 0.48 |
| Times free, second positions | 22.75 | 8.27 | −0.06 |
| Times free, either placement per sign | 21.31 | 7.80 | −0.03 |
| At least 80% of the shorter route | 6.93 | 0.15 | 0.00 |
| Original home endpoints alone | 0.52 | 0.01 | 0.00 |
| [Line control](CUTOFF.md#control-without-the-opposite-misses) | 0.00 | 0.00 | 0.00 |

For the timed charts, use the [free leg durations](TRAVEL_CLOCK.md)
as upper bounds on all motions, taking the largest total per sign
when pooling charts. The earlier relaxed comparison allowed the
denominator to pick the most favourable phase **after** each outcome.
That gives a valid but loose likelihood bound. The projection
uses both possible signs to choose one test before the outcome.
Its mean bound holds even if the true probability differs from q.

At the L1 rate bound, allowing either placement with free times,
the four scores are 8.18, 2.61, 3.77 and 6.75. The 5,272 signs
through write 24 contribute 18.16 and the later 2,153 contribute
3.15. Widening the interval to allow an absolute probability error
of 0.02 still gives 9.19 overall. This is a sensitivity test.
The 32 signs from origin 0 score −0.45. The 187 signs without
an exchange score −0.15. Neither subset suffices.

**Is the effect specific to charge?** A hand follows its load
through odd exchanges. After a strict repair it carries a single
until reset. Of the intervals, 4,390 start at a single load, 2,699
retain a vacancy or double and 336 lose it. Their contributions
are 18.65, 1.46 and 1.20. The retained sample alone cannot settle
the comparison.

## 2a · Test one unknown rate on both levels

Suppose L1 advances by w radians per write. Assume that an L2
comoving period has the same proper duration and that the moving
hand turns by at most w radians per such unit of its own proper
time. Include either direction on L2. Use \(0\le w\le 2\pi\).

1. Score the L1 outcomes by the likelihood of an equal mixture
   of 7,200 fixed rates divided by the likelihood at w. The
   factor has mean one under w. Use the existing
   [continuous cell bounds](clock_fit.py) on the denominator.
   Include both ends of the cell centred at zero.
2. On each band of width 0.01 from zero to one use the smallest
   L1 log bound among all intersecting cells. Use the upper edge
   of the band for the L2 allowance. Above one use only L1.
   The L1 estimate supplying the L2 forecast is a function of
   the first sample. Conditional on it and the designs, the
   second factor still has mean at most one under w.
3. Add the log bounds and take the minimum over bands. For the
   band containing the true w this lower bounds the log of a
   test with mean at most one before taking logs. Taking the
   minimum preserves the bound without a search penalty.

With free appointment times and either placement the lower bound
is **8.50 natural log units**. The weakest band is 0.57 to 0.58.
The part from 1 through \(2\pi\) gives at least 92.12 on L1 alone.
Keeping the six timed charts gives at least 11.56 overall. Allowing
the L2 rate to exceed the L1 rate by 5% still gives more than
\(\log 20\) with free times. At 10% this test is inconclusive.
With just the home endpoints, or just retained charges, the common
rate bound is negative. The computations use floating point. The
Lean file verifies the scalar implications for the deficit and the
probability projection.

## 2b · Two more turns give an exact alternative

Let \(\theta\) be the L1 calibration, or the declared \(\pi/6\).
Set \(w=\theta+4\pi\) and \(u=\theta/w<1/20\).
The L1 phase on every whole number of writes is unchanged modulo
\(2\pi\). In **both** L2 placements the integer legs satisfy
\(400r^2<399(\Delta\eta)^2\) at their shortest periods, 0.84 and
0.845 respectively. Thus every leg permits the same speed
\(\sqrt{1-u^2}\). Use the [transverse midpoint turn](TRAVEL_CLOCK.md#a-control-that-preserves-the-sign-law)
at that speed, adjusting the bend each period. The moving duration
sums to uA on every route, even with exchanges. Its phase is
\(wuA=\theta A\). Replacing two extra turns by any larger integer
and changing u accordingly gives the same readings again.

This construction supplies unobserved acceleration without a cost
or an additional detector response. An independently timed fractional
period or a measured speed constraint could distinguish these paths.
Neither a frequency in physical units nor a charge-specific rest
energy follows from the sign comparison.

Run from the root with
`python -m model.candidate_laws.unison_loom.route_clock`.
