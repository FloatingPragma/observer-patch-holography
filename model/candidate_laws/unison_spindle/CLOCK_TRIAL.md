# Can the moving hand and the electric meter share a de Sitter clock?

**The reset history predicts a reading that the receiving wait misses.**
Both Spindle and Loom show this difference. **Both fail the direct
conversion to de Sitter proper time** under the optical assumptions below.
Spindle's second frequency makes that disagreement visible even on
the subset carrying charge in the ordinary clock test. The final law
has not been found.

[Spindle measurements](clock_replica/manifest.json) · [Matched Loom measurements](../unison_loom/clock_replica/manifest.json) · [Results](clock_trial_fresh.json) · [Earlier histories](clock_trial_known.json) · [Checks](test_clock_trial.py)

## What the two homes learn

Homes 0 and 319 check both copies of each active record after delivery.
They count each observed sign once. Each home counts its own writes.
A reset fixes the start for the next reading at that home. Both
receivers can follow exchanges in the recorded appointment order.

In the eight confirmation pairs, each law supplies 17,397 signs through
write 52 or the earlier stop. Of 6,435 arrivals carrying a vacancy or a
double to a different home, 958 follow more than one turn since reset.
The optical comparison uses 1,167 first readings, including 384
retaining charge. It uses the electric records through the full stop.

A score **above 7.378** challenges the interpretation in that row.
Smaller scores are inconclusive. The scores are natural logarithms
of tests against different restrictions. Their difference across laws
does not rank physical accuracy.

| Interpretation tested on the eight pairs | Spindle | Loom |
| --- | ---: | ---: |
| Receiving wait supplies the two turns at the ordinary rates | 1041.56 | 1011.02 |
| Receiving wait group supplies a mixture of total angles | 37.27 | 23.41 |
| Same, with a separate mixture for each crossing count | 24.93 | 20.09 |
| Direct optical conversion, all first signs | 59.58 | 10.26 |
| Direct optical conversion, signs retaining charge | 13.08 | 3.13 |
| Allow free rotation anywhere during the trip, all first signs | 21.42 | 2.12 |
| Same freedom, signs retaining charge | 3.67 | 0.75 |

The last four rows allow different starting dates and estimate electric
noise separately on each settlement. Choosing when the hand turns matters.
The broader envelope also permits paths that a particular geometry could
forbid. A low score under that envelope does not exhibit a fitting path.

On the four familiar L2 pairs the crossing groups score 12.07 and
8.39. The direct optical scores on all first readings are 44.51 and
16.32. On retained charges alone they are 19.19 and 6.05. These
are retrospective checks. They reproduce the Loom comparisons of
[transported phases](../unison_loom/ARRIVAL_PHASE.md) and
[remaining interaction](../unison_loom/OPTICAL_BUDGET.md).
They contribute no observations to the confirmation panel.

## 1 · Transfers and preparation

The confirmation uses every Level 2 booking in the table. The same
initial draws and analogue meters give matching transactions in the
two laws. The hand evolution and the sign draws differ. Each law
runs to its own stop and seal. The [Collider forward service](repair.mjs)
and Python check different legal orders. The [generator](trial_booking.py)
checks a second simulation and both native receiver receipts. Each
settlement has 320 homes. Across the eight starts all 296,160 contacts
per law were checked, including 314 strict repairs.

| Booking | Writes | Strict repairs | First interval upper bound with measured noise |
| --- | ---: | ---: | ---: |
| 106093 | 54 | 42 | 0.596 |
| 107093 | 39 | 31 | 0.699 |
| 108093 | 34 | 42 | 0.766 |
| 109093 | 57 | 39 | 0.599 |
| 110093 | 89 | 36 | 0.405 |
| 111093 | 166 | 40 | 0.148 |
| 112093 | 95 | 41 | 0.220 |
| 113093 | 83 | 43 | 0.428 |

Values are rounded for display. Use the [full precision results](clock_trial_fresh.json)
for bounds. A vacancy or double moves on an odd exchange with a
single. Opposite deviations cancel. A crossing fires both detectors
and the outgoing readings reset both hands. The comparison follows
one hand from reset to readout. It establishes no survival across
a cancellation or identification with a particle.

## 2a · Whose wait predicts the sign?

On booking 106093, home 193 resets at write 1. At write 2
a double arrives from home 178 after one exchange. The incoming
hand has had two free turns since preparation. Home 193 has
waited one. The predicted plus probabilities are 0.428 for the
incoming clock and 0.186 for the receiving wait. Home 193
records minus. This individual sign favours the receiving wait.
The pooled comparison favours the incoming clock.

The [reader](clock_trial.py) rebuilds the port sequence, transfer and
firing mask from the two deliveries. It withholds the measured signs
until scoring. The [hand calibration](CLOCK.md) gives a low angle
$\theta=\pi/6$ and a high angle $\rho\theta$, with
$\rho=(3+\sqrt5)/2$. The free triplet rotation need not commute with
the measured pulses. For an incoming hand of age $a$ the probability
of plus at total angles $x,y$ is

$$
r_i(x,y)=\left|\sum_{j=0}^{a}c_{ij}e^{-ijx/a}+b_i e^{-iy}\right|^2 .
$$

This divides the low turn equally across the incoming free intervals.
All intervening operations retain their order. The nominal forecast
uses $x=a\theta,\ y=a\rho\theta$. The fixed receiver test substitutes
the receiving wait for $a$ in the totals while preserving the actual
number of incoming operations. Loom has zero low turn and high turn
$\theta$. A second test keeps the calibrated low rotation on every
step and varies only the central total. Its crossing groups score
82.05 on Spindle and 20.09 on Loom.

For the mixture test group by settlement, receiving wait and retained
sign of charge. Split again by number of exchanges for the tighter
control. Each group can choose any distribution of total angles,
including arbitrary whole turns. Assume independent outcomes given
settings, with the same mixing distribution in a group. The test
leaves a shared hidden draw, arbitrary redistribution across
noncommuting operations and a receiver using the source history open.

For nominal probabilities $p$ choose comparison probabilities $q$
by approximate minimization of expected log loss before reading signs.
Put $w_i=(p_i-q_i)/(q_i(1-q_i))$. Subtract an upper bound on
$\sup_{x,y}\sum_i w_i(r_i(x,y)-q_i)$ from the observed log likelihood
ratio in each group. This also bounds mixtures by linearity. The
expected likelihood factor per event is $1+w_i(r_i-q_i)$. Using
$1+v\le e^v$ and conditional independence gives expected corrected
factor at most one. The bound pays for incomplete optimization.

The [two-angle calculation](two_turns.py) maximizes over the high
phase analytically by taking the modulus of the joint cross term.
Scan the low total over $2\pi$ times the least common multiple of the
ages. The spacing is $2\pi/4096$. At fixed high angle, low frequency
differences are at most one. Bound the absolute second derivative by
$\sum_i |w_i|(\sum_j|c_{ij}|+|b_i|)^2$ and pay this times the squared
spacing divided by eight before maximizing over the high phase.
Single-age groups, periods above 120 turns and comparisons without
positive expected gain after the correction can abstain. The results
include numerical allowances. The probabilities are calculated in
floating point. The checks include off-grid angles, exact enumeration
of binary outcomes on a small example and independent spectral propagation.

## 2b · Which clock conversion fails?

Use the [paired clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
as a conditional prediction. Supply the [Spindle clock reference](README.md#1--what-changes-during-settlement),
$\sigma\propto3^{-G_{\rm hand}}$, and try identifying this clock with
the limiting optical current. Then the low angle on a trip of proper
duration $\tau$ is $H\tau\log(3)/(2\pi)$. One ordinary turn on a
comoving clock would require $H\tau=2.995$ to three decimals.

The electric readings constrain this conversion independently of
the signs. Apply [the corner inequality](../unison_loom/OpticalBudget.lean)
to the same measured transfers and Spindle's first pulse contrasts.
Use the [width two filter](../unison_loom/optical_budget.py), the
closing reports for selection and the distinct opening averages
for scoring. The first force uses 224-bit enclosures. The electric
change must equal the measured transfer less a loop response with
nonnegative weights. Each later normalized trace is bounded by 12/5.
Assume the given Gaussian loop errors with independent copies.
For the estimated noise test use the upper scale from paired differences
of closings and next openings. Conditional sign probabilities must
remain valid given this electric comparison.

In the expanding flat chart let $g=HT_0$ for the first comoving span.
If the response per unit optical time never exceeds its first value
at each corner, later weight divided by first weight cannot exceed
$1/(\exp(g)-1)$. The measured lower bound on that ratio gives the
upper bounds in the table. Unequal later periods are allowed.
Assume each home has first span at most $T_0$. For a hand going from
home i to home j, elapsed time is bounded by that span plus the
difference in starting dates. Those differences cancel around
the first permutation cycles. Thus any trip on a cycle of length
$L$ gets at most $L T_0$, even when scoring a subset of the cycle.

For the ordinary turn before contact bound the allowed probability
on the entire phase interval, with a second derivative interpolation
allowance. For arbitrary placement, the angle between the turned and
zero-turn rays grows by at most half the generator's spectral width
times the total low angle. Indeed the angular speed is the generator
standard deviation, bounded by half the width. Common unitary kicks
preserve the angle. The angle to the plus ray can change by no more
than this amount. Convert the extreme angles back to probabilities.
Project the nominal probability onto the allowed interval. The
[one-sign inequality](../unison_loom/OpticalBudget.lean) then gives
expected likelihood factor at most one under the restriction.

For each panel the comparison threshold is $\log(1600)$. For the
confirmation family the union bound is at most
$60/1600+32\Pr(Z>4)+16(0.0005)<0.047$ for standard normal $Z$.
This covers the six arrival and 24 optical comparisons on each law,
the electric margins and the noise limits. The two laws, histories
within a comparison and overlapping tests are never multiplied as
independent discoveries. Sign factors within a test require the
stated conditional independence. The error allocation covers the
specified family under its calibrations.

**Constraint for the next law.** Preserve the dependence on the
incoming reset history. Derive an independent relation between
the free hand and the optical current, or show with measured
responses why the optical weight assumption fails. A change of
normalization by fitting these signs would need a separate test.
The result leaves the spacetime interpretation, gravity and masses open.

### Independent check on timing assumptions

The [flight helper](flight.py) asks for integer starting offsets
on a particular grid before propagating the signs. That grid
fails on 109093 and 112093. With the fixed parameters 78 and 4
the [offset inequalities](../unison_loom/appointment_chart.py)
sum to $0\le -1$ on the cycles $(100,103,101,266,267,264)$
and $(54,55,52,40,43,41)$ respectively, returning to the first
home. The [checks](test_clock_trial.py) verify both obstructions
from the partner lists. Direct spectral propagation needs only
the recorded contact order. It covers all eight histories.
The failed assignment concerns that grid alone.

## Replay

Use the two confirmation directories and the same Collider checkout
at 1510d6f5e11f963990f80451bf813f30eab4ccac. The tests read the
saved settlements. The last two commands generate and evaluate
a separate copy in a new directory.

```sh
p=model.candidate_laws.unison_spindle
python -B -m pytest -q model/candidate_laws/unison_spindle/test_clock_trial.py
python -B -m "$p.clock_trial" known.json
python -B -m "$p.trial_booking" copy /path/to/large-defect-collider
python -B -m "$p.clock_trial" fresh.json --fresh copy
```

Confirmation manifest SHA-256 digests

* Spindle `e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c`
* Loom `bac10280c2c4290091d6b02abd11de17a8baa23c5f7947859ebbd31c15674378`
