# Can the same distant observer hear a second choice?

**Yes, the shared loop readings carry information about later
repairs.** Across four settled Loom spheres the recorded choices
rank **55 out of 65,536** in a comparison using 5,638 distant
loop reports. The test before a signal could affect the readings
gives a complete tie. We can use the order of local appointments
to test a proposed expanding world without first fitting a
surface field.

**The light clock remains open.** If the first signal must
show up as soon as a light front passes, a fast expansion would
put the listeners out of reach of a second signal. The common
clock inferred from these senders is too fast for that account
with the proposed modular conversion. A detector that stays
insensitive after the first front passes can give a different
answer. Allowing a different hand rate at every source also
leaves this test inconclusive.

[Comparison plan](REMOTE_PLAN.md) · [Deliveries](manifest.json)
· [Legal choices and detector addresses](repeated.json)
· [Phase signs](repeated_clock.json) · [Checks](test_remote_loops.py)

## 1 · What can change in a settled history?

Use the four 320-home [Loom settlements](README.md). Receivers
0 and 319 have the same measurement records after settlement.
Read each report at its origin. A corner is a short loop of
contacts. Its two complex trace readings give four real numbers.
The homes incident on a corner record copies of one measurement.
Count that measurement once.

On an odd split of load, conceal which end won. At either end
the difference between the two possible allocations is one
unit. Require the difference to stay at those two homes until
their next shared contact, then disappear. Changing the decision
alters the gains at those two visits by opposite units. All
other gains and the stop must stay the same. The intervening
loads can change. Each branch is a legal load history. The
changed signs of the phase hands and the later field readings
are free to differ.

Find the first such offer per seam at writes 2–16. Pair it with
one in 18–48 at least thirteen cycles later, leaving twelve
cycles from the later offer through write 60 or the stop.
Take the four largest gaps on distinct seams in each history.
The [selection](repeated.py) runs again under every alternative.
All sixteen late words per sphere survive. A full replay in
the other legal order checks those changes and each early flip
both alone and with its corresponding late flip.

The source of randomness is the [opening comparison](law.py).
The common electric offset cancels in the difference. After
the first opening the independent, symmetric innovations
enter the loop forecast only through load gains. Condition
on the first opening differences, unselected allocation bits,
initial loads, geometry and the retained selection. The surviving
words have equal weight under this instrument. Keep the affected
records, opening values at the hidden choices, later electric
readings and phase signs out of this forecast.

## 2a · What the distant detectors predict

For each assignment [calculate](field_tag.py) the two traces
from the first recorded opening differences and the proposed
sequence of gains. This uses the Loom interaction and its
calibration. No simulated link history or random seed is read.
An [independent calculation](reach.py) agrees within 0.000001
per component on this test. Turning off the loop force removes
all dependence on the word at the selected detectors.

Use only corners two or more corner edges from every chosen
seam, with the timing condition below. Withhold the measurements
from the first write after the last compensating transfer through
60 or the earlier stop. Compare the sum of squared errors over
the four components. With variance three the log score is
minus that sum divided by six, up to an additive constant.

| Settlement | Source homes in order of decreasing gap | Gaps in source cycles | Local labels scored | Corners | Rank of actual word out of 16 |
|---|---|---|---|---:|---:|
| L2-6093 | 213, 278, 301, 277 | 40, 30, 28, 27 | 49–60 | 118 | 4 |
| L2-7093 | 210, 48, 166, 160 | 46, 38, 32, 24 | 50–60 | 115 | 1 |
| L2-8093 | 282, 193, 204, 161 | 44, 40, 29, 24 | 48–60 | 125 | 1 |
| L2-9093 | 314, 298, 82, 80 | 26, 20, 19, 17 | 33–44 | 111 | 3 |

If the measured panel contains no information about the hidden
choices conditional on those settings, its joint rank has an
exact randomization test. Sum the four scores for each word
combination. Count ties against the observed assignments.
The 65,536 entries are possible words on just four runs.
The Gaussian score orders them. Its calibration is unnecessary
for the rank under this independence hypothesis.

| Condition | Reports | At least as good out of 65,536 | Fraction |
|---|---:|---:|---:|
| One holder with a chain from every source | 5,638 | 55 | 0.000839 |
| Every holder has the required chains | 2,288 | 7,492 | 0.1143 |
| Two cycles at one holder | 2,897 | 1,182 | 0.0180 |
| Even corners of the first set | 2,853 | 29 | 0.000443 |
| Odd corners of the first set | 2,785 | 544 | 0.00830 |
| Before dependence is possible | 16,720 | 65,536 | 1 |

**Home 0's own readings are inconclusive.** With the same
distance and order requirements at home 0, there are 36, 0,
39 and 24 reports in the four settlements. The observed words
rank 16th, tied across all 16, ninth and fourth. Taken together
these 99 reports give 28,704 out of 65,536 (0.438). The stronger
result above uses what home 0 can learn by comparing the
records delivered from other homes.

These are retrospective comparisons on reused histories.
The [plan](REMOTE_PLAN.md) records how questions changed as
results came in. The fractions refer to fixed questions and
do not account for the full search over readers. The controls
overlap. Agreement across the panel does not identify every
source or the route taken by its signal.

## Can one local loop resolve both choices?

**Yes in a selected example, with the shared settings.**
On L2-6093, home 133 recorded loop 159. Home 301 won the
comparison with 303 at its own writes 3 and 31 on seam 474.
The first time it kept the unit. The second time it received
the unit. Hide both winners together. With the first opening
contrasts and other transfers supplied from the settled
deliveries, which pair best predicts this one loop?

| Through home 133 write | 303 then 303 | 301 then 303 | 303 then 301 | 301 then 301 |
|---|---:|---:|---:|---:|
| 32 | 0 | 2.319 | 0 | 2.319 |
| 60 | 0 | −7.873 | −4.782 | 6.056 |

The entries are cumulative log likelihoods relative to the
first column. The source choices are in chronological order.
The second outcome cannot affect this loop through label 33.
By 60 the actual word leads all three alternatives. For example,
the final four reported numbers are 0.573, −0.129, −0.720,
−2.864 rounded. In a separate clock reading, the hand from
133 was read minus at 141 on write 49 after 25 increments.
Its 11.955 modular units use the earlier calibration. Neither
the hand nor the source's local times enter the likelihood.

[Reports and scores](visibility.json) · [Calculation](visibility.py)
· [Direct checks](test_visibility.py) · [Offline reader](listener_view.py)

Run the following command from the repository root and open
the output file. Advance the local write slider to see how
the four scores separate.

~~~sh
python -B -m model.candidate_laws.unison_loom.listener_view loom-listener.html
~~~

### Why this example and what it misses

For each of the sixteen pairs, compare each offer separately
against reversing that one allocation. Use the same distant
corners and holders as in the main test. If the means differ
by a vector of norm \(D\), the best probability of distinguishing
two equally likely alternatives with independent variance
three is \(\Phi(D/(2\sqrt{3}))\), with \(\Phi\) the standard
normal distribution function. Project along the difference
and split halfway between the means. This assumes known
calibrated alternatives, including the other offer. It gives
a sensitivity estimate for this detector.

* On the first permitted report at each corner the best
  single loop anywhere in the panel reaches only **50.067%**
  accuracy, rounded up. Even pooling the first reports at
  all selected corners gives at most 50.144%. The observed
  scores favour the actual allocation on six of sixteen
  early offers and nine of sixteen later offers.
* Give each early offer as many subsequent writes as the
  corresponding later one has through 60 or stop. At a
  declared 90% accuracy threshold, just **one of 1,876**
  source and corner pairs reaches the threshold twice.
  It is the example above. Across all corners pooled per
  source, four sources qualify twice.
* Using the full remaining history after each offer gives
  eleven qualifying pairs on five sources. With the loops
  pooled, seven sources qualify twice. The extra exposure
  improves discrimination of the earlier choice.

The early and late windows can overlap. The four-word
comparison counts each report once. We selected the example
by sensitivity conditional on the recorded settings, so
its success is descriptive. Its early and late two-choice
accuracies reach 90% at labels 32 and 51. The first allowed
effects are at 6 and 34. The lag between those labels and
reliable discrimination cannot be used as a light travel time.

## 2b · An order comparison on one sender's clock

Let an early offer occur at local write \(s\). At corner
distance \(d\) from its seam, the recorded loop is independent
of that decision through label \(s+d\). The loop samples the
links before the update due to this write's transfers. Each
later force update can spread the difference by at most one
corner edge. Induction gives the stated support, including
the compensating transfer. The numerical comparison checks
both possible allocations. This is an exact absence of input
in the forecast up to a given report. The measured noise
can hide a response for much longer.

Start with a **later visit to the identical source slot**.
Follow shared appointments forward, respecting each home's
three local slots and its transitions to the next write. If
the path uses \(l\) such transitions to reach a holder, it
can start \(K=d-l\) cycles after the first offer and still
reach that holder by the last insensitive report. Count the
report at the end of that holder's appointments. Use only
corners with one holder for which \(K\ge1\) for every source.
The [path search](contact_cone.py) and an independent count
of slot wraps give the same earliest reachable labels.
No equal clock origins, distances per edge or equal durations
at the receivers enter this order calculation.

For example, on L2-9093, home 80 met 83 on seam 259 at writes
12 and 29. Their first choice cannot affect corner 0 through
label 16. Start instead from their next meeting at 13. In
local order the chain passes through seams 261, 90 and 260,
then 257 and 64 in the next cycle, then 62, 242 and 240,
then 1. Home 0 has the report by the end of its write 16.
Thus the first insensitive interval includes at least one
full cycle on 80. Home 80's hand was read minus at 24 on
write 26 after 14 increments, then plus at 83 on writes
27 and 29 after one and two increments. These signs are
separate observations. The order alone gives no seconds.

## What a physical front would imply

Take the [expanding chart](SKY.md) with fixed comoving
source and listener. Identify both choices with local
emissions at the same point and slot. Count the common
opening comparison as local to that source. Exclude advance
information, extended emitters and shortcuts. Suppose that
every report after the front arrives would already depend
on the first allocation. This includes a timing assumption
about when the loop is sampled. A delayed copy of an older
measurement need not satisfy it. Jointly inaccessible choices
must leave the joint distribution of the panel unchanged
conditional on the stated settings.

Let \(\gamma=H T\) for a steady source period \(T\) on
that chart, and \(G\) the gap between offers. Normalize the
remaining conformal interval at the first emission to one.
Write \(r\) for the comoving separation in these units.
For a light front the insensitive report requires
\(r\ge 1-\exp(-\gamma K)\). For the later choice to
influence this listener at any finite time requires
\(r<\exp(-\gamma G)\). The same calculation works for a
first front of constant physical speed below light if we
normalize by that speed and the later signal is no faster.

Consequently
\[
                 1 < e^{-\gamma K}+e^{-\gamma G}.
\]
This is [the checked inequality](ModularClock.lean)
**reply_budget** with its variable \(d=r/2\). The two terms
are the remaining fractions after the minimum flight time
and after the gap. For approximate expansion one needs bounds
on those fractions over the actual propagation interval.
A local estimate of expansion by itself supplies neither bound.

Here \(G\ge17\) and \(K\ge1\), so a common rate at or above
**0.125666** rules out every later influence in this panel
under the stated hypotheses. This is a conditional restriction
on fast expansion per source cycle. The [area conversion](bearing_budget.py)
with one Planck time per cycle gives 0.155170. At that rate,
even the smallest gap requires the first flight to take
less than 0.47818 cycles. More than 0.52182 cycles would
have to be hidden in emission, sampling or detector delay
to explain the one-cycle absence by that route.

There is a direct counterexample to inferring flight time
from this absence alone. Put \(a=e^{-\gamma K}\) and
\(b=e^{-\gamma G}\). Choose \(r=b(1-a)/2\). Then
\(0<r<1-a\) and \(r<b-ba\), so both signals can arrive
within K cycles of their respective launches. A detector
with delayed sensitivity can still have an insensitive
report at K. This is the [waiting example](ModularClock.lean)
on the same convention for \(d\). It is a construction for
two timing constraints. It does not fit a whole sky.

## Check the hand at the emitting home

Use the [phase reading](MODULAR_CLOCK.md) of the hand at its
origin between resets, including when the sign is eventually
read elsewhere. Work with the supplied reference odds three,
no additional turn and the hypothesis that the hand parameter
equals the optical modular parameter. Only then does a phase
increment \(\theta\) give \(\gamma=2\pi\theta/\log 3\).
A journal version alone supplies no such conversion.

On the sixteen homes through write 52 or earlier stop, 40
of 162 signs were plus. With one stationary rate the 95%
outer set for the increment is 0.4367–0.6218 radians, rounded
outward. Restricting each sign to a phase span wholly between
the corresponding write boundaries leaves 21 plus out of 79
with outer set 0.4201–0.6436. The weakest one-cycle limit
would require less than 0.02198 radians. These are conditional
hand estimates. The signs do not fix the optical reference,
winding or the length of one second.

[Reading the signs](repeated_clock.py) · [Scores](repeated_clock.json)
· [All clock assignments](clock_partition.py) · [Numerical comparisons](clock_partition.json)

A weak clock at one home can allow a signal from there even
when other clocks run fast. To account for this, consider
every division into sources slow enough to allow a signal
and those too fast for one. Keep the panel fixed throughout.

* For fixed slow choices, divide the observed loop likelihood
  by its mean over all words on the fast sources. This has
  expectation one if their fair choices cannot affect the
  panel, even with an imperfect loop forecast.
* For the slow sources divide the likelihood of their signs
  under the earlier L1 calibration by an upper bound on the
  likelihood at any allowed slow rate. The [sign calculation](clock_fit.py)
  bounds every interval between grid points. Under the
  independent calibrated hand instrument, conditional on
  openings, choices and loop reports, this ratio has
  expectation at most one. The clock readings can depend
  on the hidden choices. They stay out of the loop forecast.

The product therefore has expectation at most one under
that division. Its minimum over divisions is bounded by
the product for the true division. Take the reciprocal,
capped at one, for a conservative tail bound by Markov's
inequality. With separate rates the minimum factors by
settlement. For a common rate in a group, allow that whole
group to signal below the weakest threshold in it.

| Stationary phase assumption | All source signs through 52 | Spans between offers |
|---|---:|---:|
| One rate | 0.00312 | 0.00312 |
| One per settlement | 0.0230 | 0.0666 |
| One per home | 0.1351 | 0.1188 |

These are bounds for the specified comparisons rounded up.
They test the conjunction of clock conversion, prompt response,
geometry and calibration. The same data informed the choice
of comparisons. The result with separate clocks at each home
does not exclude that conjunction.

## A second detector for an identified trip

For the [four-contact returns](LOAD_RETURNS.md), a stricter
[selection](remote_trips.py) gives six offers for which flipping
the launch changes only the four gains. After conditioning on
selection, L2-9093 admits just one word and contributes no
ranking information. The others give 32 joint words. On
11,711 informative distant reports after the returns, the
observed word is first. It is eighth through the returns,
and sixteenth on just the earliest permitted samples.
[Forecast](remote_loops.py) · [Ranks](remote_loops.json)

In a separate calibrated comparison include all six. With
\(m_1\) the forecast for the recorded word, \(m_0\) the
comparison and \(v=m_1-m_0\), fit the amplitude of \(v\)
in the reports \(Y-m_0\). The fitted amplitude is
\(\langle v,Y-m_0\rangle/\|v\|^2\) with conditional standard
error \(\sqrt{3}/\|v\|\). Relative to holding every launch,
the gain is **1.006 ± 0.021**. Removing just the pair of
source transfers gives **0.995 ± 0.022**. Removing just
the far pair gives **0.988 ± 0.028**. The latter two
calculations change the field input while keeping the
other gains fixed. They can violate the load rule.

For [timing](loop_timing.py) accumulate the Gaussian log
likelihood ratio against the specified omission forecast.
Stop at the first crossing of \(\log(m/0.05)\) for a family
of m groups. Under that forecast the conditional expectation
of the next likelihood ratio equals the current ratio. The crossing probability is at most \(0.05/m\)
per group under the null. The bound applies to that family
and calibrated model. A crossing indicates that the data
have distinguished the forecasts by then. It does not
locate the first flight.

On L2-8093 home 243 sent through 240 to 104 and back at
writes 21–23. With twelve distance groups, rings 0 through
9 cross at labels 31, 33, 36, 40, 42, 45, 51, 54, 54 and
60. The last two rings do not cross by 60. With a separate
correction for 162 individual corners, 43 cross. For home
0's trip on L2-7093 the first ring crosses at 16 and ring
10 at 49. [Times and powers](loop_timing.json)

For home 168 on L2-8093, the last contacts occurred at
36 and 51 on seam 304. At 149 distant corners with a
one-cycle chain, omitting the second final transfer from the
forecast costs 17.51 natural log units through 66. Shifting
that input a write earlier costs 13.40 and a write later
4.64. The omission costs only 2.03 with a two-cycle chain.
The [one-contact comparison](contact_cone.json) helped
choose the legal test above. A solitary missing transfer
would leave the earlier load history unexplained.

## What would decide expansion?

The spacetime paper's [paired clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
requires balanced optical directions and a limiting current
clock. To distinguish a growing survey from growing separations,
measure the response delay at the same detector independently
of the field forecast, compare the hand with a separately
timed optical signal and repeat the range measurement to an
identified neighbour. The present comparisons give no
independent depth, gravitational response or particle spectrum.
