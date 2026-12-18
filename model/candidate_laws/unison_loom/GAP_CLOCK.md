# Do two signals come back farther apart?

**The signs test a large stretch. Slow expansion remains unresolved.**
In four fully settled Loom histories, 371 comparisons have recorded
clock signs at emission, relay and return, with no sign used twice.
If the signals are light and the entire first round trip is flight,
the signs disfavor a logarithmic growth of 0.1 per calibrated write
even with a free oscillator frequency over two turns. At 0.01 the
return signs hardly distinguish expansion from equal intervals.
Allowing a shorter flight and longer processing changes the result.

This is a test of a proposed reading of the commitments. Identifying
their propagation with light, giving the hands a common physical
frequency and assigning a duration to flight are open. No surface
field or external time is needed for the comparison.

[Protocol and statistics](GAP_TEST.md) · [Records and scores](gap_clock.json)
· [Calculation](gap_clock.py) · [Independent checks](test_gap_clock.py)
· [Finite implications](GapClock.lean) · [Settlements](manifest.json)

## 1 · Two records travel to a relay and back

Home 0 and home 319 verify the same active commitments in each
320-home sphere. A hand interval starts at a local reset and ends
at the next trigger at that same origin. The hand accumulates a
phase there. On the last write it can be carried to a different
home for the sign measurement. Track both addresses.

In **L2-6093**, consider two commitments from home 193. Follow
each to the first commitment at 277 that includes it, then to
the first new commitment at 193 including that relay version.
The three intervals each have an observed hand sign.

| Interval | Home | First local write | Second local write | Sign recorded at | Outcome |
|---|---:|---:|---:|---:|---|
| Send | 193 | 1 | 3 | 178 | Minus |
| Relay | 277 | 8 | 10 | 279 | Minus |
| Return | 193 | 15 | 17 | 193 | Minus |

The two launch versions and their returns differ by two writes
at 193. Both round trips span fourteen of its writes. These are
[ancestry relations](JOURNAL_RANGE.md). No further messages were
sent. The three minus signs alone give no estimate of the gap.
With its L1 calibration, the hand model assigns each two-write
interval 0.95638 modular units on the supplied reference.

Across the four spheres, 1,184 triples use 1,585 distinct signs.
Only two triples start at home 0. In L2-6093 the gaps are
6–7 at 0, 9–10 at 18 and 12–13 at 0. The signs are plus, minus,
minus at 48, 44 and 18. In L2-9093 the gaps are 1–2 at 0,
5–6 at 49 and 9–10 at 0, all minus at 3, 51 and 32.
Home 0 by itself has little leverage. The larger comparison uses
what the receivers learn by sharing reports from many origins.

## 2b · What expansion would do to one clock

Use the flat comoving reading of the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009),
**prop:pair-history-clock**, and the [optical time relation](PROFILE_CLOCK.md).
Keep both endpoints comoving and the same route for both signals.
Let g be positive logarithmic growth per unit of proper time.
Use one calibrated source period as the unit. Let G be the
proper gap at emission and U the gap at return on that source's
clock. Let F be the sum of the proper durations of the light
legs of the first signal in comoving cosmic time. The delays
spent processing can be arbitrary, provided each delay has the
same proper duration on the two trips.

Normalize remaining optical time to one at first emission.
A proper wait multiplies this coordinate by a constant. A
fixed comoving light leg subtracts a constant. Composing them
gives one map \(m\mapsto wm-b\), with w the product of the
wait factors. First and second arrivals then have remaining
times \(w-b\) and \(we^{-gG}-b\). The first satisfies
\(w-b=w e^{-gF}\). Dividing gives

\[
             1-e^{-gU}=e^{gF}(1-e^{-gG}).
\]

Thus a finite second return needs the right side below one.
A positive flight requires **U greater than G**, even with
unknown stable processing time. If both gaps use exactly the
same proper time per counted write at the origin, the listed
triples violate that condition. This exact statement needs
no synchronization with the relay. An individual sign cannot
establish that both gaps are equal. The next test uses the
signs directly.

With an independent bound \(U-G\le\epsilon\), the equation gives

\[
 F\le g^{-1}\log\left(1+\frac{1-e^{-g\epsilon}}{e^{gG}-1}\right).
\]

For the fourteen-write example, assigning all fourteen units to
flight predicts return gaps of 2.304, 3.094, 4.255 and 13.283
at g of 0.01, 0.03, 0.05 and 0.1. At 0.05, an independent limit
of one unit of extra gap would allow at most 54.43% of the
fourteen for flight. This is a required resolution, not a
measured precision.

## 2a · Do the measured signs resolve the change?

Select triples using only reset and trigger addresses. Use
371 triples with distinct signs. Anchor the outgoing gap to
the count G in calibrated periods. Allow the proper duration
of the return gap to differ even at equal write count.
Predict how the observed plus and minus signs change. Use
the same [transport and analyser](CLOCK_FIT.md) throughout.

Let d be the first outward ancestry lag and put \(F=2df\).
The scale f is supplied. The table reports log likelihood of
the fixed equal-gap forecast minus that of the expanding
forecast. Positive values favour the former. The third column
uses the L1 phase for both. The fourth lets the expanding
model fit a common frequency from zero to \(4\pi\) radians per
unit, scoring both send and return signs. The last column
adds the relay signs under an immediate reflection hypothesis.
The last two columns give conservative lower bounds, rounded
down. Scores in different columns use different comparisons.

| g | f | Fixed phase | Free phase | With relay and free phase |
|---:|---:|---:|---:|---:|
| 0.01 | 1 | −0.28 | −0.62 | −0.76 |
| 0.03 | 1 | 0.65 | −0.84 | −0.60 |
| 0.05 | 1 | 6.71 | 0.47 | 0.95 |
| 0.10 | 1 | 53.37 | 12.15 | 15.07 |
| 0.10 | 0.5 | 8.03 | 0.78 | 1.30 |

For the specified conditional sign test, 3 log units suffice
for a 5% test. At 0.1 and full flight the return comparison
exceeds 12 even after allowing the frequency to change. At
half the flight, a sampled frequency already brings the
advantage below one. At 0.05 a change in frequency alone
removes the apparent rejection. At 0.01 even if equal gaps
are correct the expected fixed-phase advantage is just 0.17
with standard deviation 0.59. These are exploratory tests
on a familiar archive.

The direct [modular identification](MODULAR_CLOCK.md) gives
g about 3.005. Even f of 0.25 then puts all 371 second returns
beyond reach. That failure follows from the flight assignment
and chart before looking at the signs.

**What remains indistinguishable?** Shorten the flight and
allow the processing delay to change. Put \(x=e^{-gG}\)
and choose any desired common trip factor \(0<a<1\).
Take a fixed total optical travel distance \(0<b<x(1-a)\).
The two signals arrive at \(1-b,x-b\). Waiting until \(a,ax\)
gives the original gap exactly with positive waits and the
same end signs. [Lean](GapClock.lean) checks both the
stable-delay implication and this freedom. Source motion,
a change of route or alternative frequency branches beyond
the tested range also remain open.

The [angular fits](PROFILES.md) give response timings for
another preparation on the same histories. They supply no
value of f for these routes. A bound on travel as distinct
from processing, a clock calibration for the same endpoints
and an independently identified free reflector are still
needed to infer physical expansion or gravity.
