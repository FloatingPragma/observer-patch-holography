# How much time passes on the travelling hand?

**The first event placement fits the light cones and fails a
moving clock test.** When the hand runs at a common frequency
in its own proper time and travels freely between those
appointments, it predicts the wrong pattern of signs. Allowing
one adjustable turn between appointments removes the conflict.
The turn is unobserved. The signs do not identify expansion.

**A second result is independent of a choice of speed.** In 103
repeated journeys, an exactly repeated comoving track with
fixed timing fractions and a constant intrinsic frequency cannot
give the same *probability law* as Loom under strictly positive
or strictly negative constant growth, on the clock branch below.
The finite observations have much less resolving power. A small
trial growth passes the comparison.

[Plan in stages](TRAVEL_PLAN.md) · [Placements and predictions](TRAVEL_CLOCK.md)
· [Measured journeys](travel.json) · [Repeated comparisons](travel_repeat.json)
· [Finite lemmas](Travel.lean) · [Checks](test_travel.py)

## 1 · Which hand did they measure?

Use [the same four settled Loom spheres](manifest.json) with
320 homes each. The active histories have 165, 87, 66 and 44
writes. Recipients 0 and 319 compare the two deliveries. The
[reader](travel.py) checks the active commitments and follows the
ordered load comparisons. Both hands change tracks at an odd
split with nonzero transfer. Any crossing triggers a measurement
and reset at both homes by the end of that write.

The [reverse check](test_travel.py) starts at each measured
sign and uses the second legal interleaving to trace the hand
back to its preparation or previous reset. All 9,174 signs
agree on their origin and every appointment. The file gives
origin, final holder, write, start boundary, signed result,
number of exchanges and the three proposed elapsed times in
the original placements. Distances and elapsed times are
predictions. No location was read out.

The probability test retains 7,425 signs through write 52
or the earlier active stop. This is the numerical cross-check
window of the [transport reconstruction](return_clock.py).
The remaining 1,749 itineraries enter the timing checks but
carry no sign likelihood here. The calibration of the opening
contrasts and subsequent transport is supplied. Active timing
excludes global consent, sealing and delivery.

## 2a · One observer's repeated trip

On L2-8093, a hand from home 0 passed through seams 1, 0
and 240 and was read at home 16 on three separate occasions.
Each exposure lasted one active write. The home names and
seam order agree on both copies of the record. The conditional
plus probabilities use the [L1 clock calibration](CLOCK_FIT.md).
The last column assumes a fixed track starting at speed 0.8
in light units and successive optical periods in ratio 0.999.

| Write | Measured sign at 16 | Steady phase | Growing chart, fixed track |
| ---: | :---: | ---: | ---: |
| 41 | + | 4.90% | 5.32% |
| 48 | − | 30.75% | 30.13% |
| 49 | − | 37.49% | 37.18% |

A single plus at 41 resolves neither probability. Different
settings account for different probabilities even with a
constant phase. The 32 signs originating at 0 across all four
spheres give a log advantage of only 0.78 for the steady phase.
Home 0 can check the wider comparison using the other observers'
records on delivery.

### Replay the readings

From the repository root, generate a local file and open it
in a browser.

~~~sh
python -B -m model.candidate_laws.unison_loom.travel_view loom-travel.html
~~~

Choose a journey and change the growth rate. The
[viewer](travel_view.py) keeps the same measured signs
and analyser settings for each prediction. It pools all
eligible signs in the selected time window. The 103 repeated
journeys are a separate test of distinguishability.

## 2b · A prediction from the same path at a later epoch

Follow the [spacetime paper's expanding branch](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
as a hypothesis. Give the comoving home one unit of proper time
per write. Write g for log growth over that period and
\(q=e^{-g}\). Then the optical duration scales by q per write.
Use the same comoving path \(X(f)\) in each repetition, where f
runs from zero to one in fractions of that write's optical time.
This means repeating both the track and its timing. It is an
extra assumption even when the same three appointments recur.

In period n starting at zero, with first optical length b,
the local speed is \(|X'(f)|/(b q^n)\). The comoving proper
time element is \(w(f)df\) with

\[
 w(f)=\frac{1-q}{(-\log q)[1-(1-q)f]}.
\]

It is positive, integrates to one and is independent of n.
Use one for q equal to one. The travelling proper time is

\[
 A_n=\int_0^1 w(f)\sqrt{1-|X'(f)|^2/(b q^n)^2}\,df.
\]

For a piecewise smooth path between distinct fixed endpoints,
speed is nonzero on a set of positive length. As long as all
legs remain timelike, \(A_n\) decreases strictly for expansion
and increases strictly for contraction. The pointwise
inequality is [less_age](Travel.lean). This applies to
arbitrary common speed profiles including waiting. Changing
the path or its timing can evade the conclusion.

### A single sign analyser has two possible phases

With measured settings the sign law is
\(p_+=a+\Re(c e^{-i\phi})\). The phase commutes with the
block-preserving carriage. At nonzero c the only phases giving
the same probability as an age-one reference turn θ are
\(\theta\) and \(2\arg c-\theta\) modulo a full turn.
Restrict each total phase to the same branch \([0,2\pi)\)
and use a common positive frequency. The exact law has
\(\theta=\pi/6\). The smaller spheres estimate 0.525344.

In the three visits above the other angles at the declared
turn are 1.249, 2.328 and 1.159 radians. They have the order
third, first, second, all above θ. No choice from the three
pairs is strictly increasing or strictly decreasing. If two
choices take θ they are equal. Otherwise a direct check
of the remaining possibilities gives neither order.
[Lean check for this ordering](Travel.lean) · [Analyser rows](travel_repeat.json).

For each identical age-one itinerary between distinct homes
on a single settlement, [the search](travel_repeat.py) encloses
both alternatives for every reference from 0.50 to 0.55 radians.
It enlarges each range by 0.001 radians, skips wraps and
requires interference magnitude above 0.0001. For each direction
and each possible single reference position, greedily take the
smallest permitted next value in that direction. If even weak
ordering fails, exact strict order would require at least two
equal reference phases. The recorded settings give the following
sufficient cases. The check of the coefficients uses numerical
transport and depends on that calibration.

| Settlement | Routes repeated at least three times | Both strict trends excluded for equal probabilities | Signs on those routes |
| --- | ---: | ---: | ---: |
| L2-6093 | 51 | 20 | 75 |
| L2-7093 | 54 | 26 | 96 |
| L2-8093 | 73 | 28 | 114 |
| L2-9093 | 68 | 29 | 109 |

This excludes exact agreement of distributions on those settings.
It supplies no minimum detectable growth. Taking g arbitrarily
close to zero can make the two forecasts arbitrarily close.
The [finite sample test](TRAVEL_CLOCK.md) uses actual outcomes.

### What an ideal clock comparison could identify

If all homes share a phase increment in each epoch, the
differences between boundary phases determine the interval
phases. The converse also holds in these probability experiments.
Take two signs with the same start and end labels. If the
two complex coefficients form an invertible real two by two
matrix, the two probabilities fix cosine and sine of that
interval's phase. Join those labels by an edge. On each
sphere the graph connects every boundary to label zero
through the tested window. The smallest absolute determinant
on the four chosen trees exceeds 0.016. The
[tree certificates](travel_repeat.json) include both sign indices.
This result concerns the probability law. Each detector
produced only one sign at the listed setting.

For constant initial speed v along all fixed tracks, squared
phase per write has the form \(A-Bz^n\), with
\(A=\omega^2\), \(B=A v^2\) and \(z=q^{-2}\).
Three consecutive squared phases give z by dividing the
second difference between adjacent values by the first,
provided the first is nonzero. Equality across two consecutive
values with nonzero B forces q equal to one. See
[three and stationary](Travel.lean). This is a narrow clock
comparison one can in principle make without supplying the
frequency. A time-dependent path can again give the same
readings at nonzero growth.

The [earlier placement](CUTOFF.md) recovers a three-dimensional
chart conditional on opposite misses. The clock comparison
here makes an additional prediction for that reading. It does
not discharge the direct optical calibration or identify gravity.
