# Can the same electric change be seen by a meter and a travelling clock?

**Two meters resolve a change while the clocks wait. The clock
records allow zero response to it.** They also rule out sizeable
changes in several specified clock models. The distinction matters
for gravity. These observations constrain a response to a known
electrical signal. They leave its conversion to a gravitational
source open.

[Plan](PLAN.md) · [Seals and digests](records.json) ·
[Clock results](clock.json) · [Flux](FLUX.md) · [Phases](PHASE.md) ·
[Motion](MOTION.md) · [Replay](#replay)

## 1 · The same event on both sides

On six ordinary neutral Shuttle L3 spheres, home 0 reads the
delivered reports at settlement. Home 1279 independently checks
the other copy. Each origin advances by $\pi/(6\log 3)$ on the
reference clock per active write. The two deliveries count once.
These are retrospective calculations on existing histories.

At labels 2 through 22 take a double or vacancy exchanging with
a single when each changes load just once on that write. The two
hands cross in opposite directions. Trace each back through the
actual recorded ports to its preparation or last reset. Include
the last free turn at the origin and the remaining operations at
the destination. Every later use of the same home starts with a
new hand after a read. The two records belong to the same exchange
even when the waits differ. A hand from a single still sees the
link at the crossing.

The [first reader](pairs.py) works by propagating all the local
operators. The [second](audit.py) walks each path using the other
delivery and a separate link calculation. They agree on all
5,317 pairs, 10,634 signs, waits and origin charges, and on the
eight point probabilities within $1.4\times10^{-12}$. Moving
opening differences one floating-point step changes these
probabilities by less than $2.2\times10^{-13}$. Neither reader
fits the signs. They apply the stipulated detector and link law.
The [tables](pairs/) store one direction per row with these
settings, amplitudes and probabilities and the actual sign.

## 2a · Which turns are visible?

The first exposure $U$ uses [earlier opening means](../journeys/HAND.md).
Subtract three from the mean square over three edges and up to
eight preceding labels, clip below zero, and map $u$ to $u/(3+u)$.
This statistic can be positive from noise alone. The second exposure
uses [change since reset](FLUX.md), with two separate meter checks.
Each tests $1-gU$ times both free frequencies with pulse, transport,
reset and detector fixed. We compare conditional probabilities of the
delivered signs. The alternative rates supply no new observations.

Use the independent Bernoulli model conditional on the settings.
For each history compare single, positive and negative origins
and the combined sample. The four groups overlap. For the first
exposure spend 1% across both directions of seven comparisons
and a two-sided count check for each group. Under a specified
alternative the nominal likelihood divided by its likelihood
has expectation at most one. The log threshold is $\log 36000$.
The smallest two-sided Poisson-binomial tail for nominal plus
counts is above 0.024. **Every group rejects frozen and half-speed
hands**, with minimum log ratios 48.38 and 12.98 rounded down.
Each single-origin group rules out $g=\pm1$. Neither charge sign
alone rules out any of the five exposure multipliers.

### Common values left by all four groups within each history

| L3 start | Pairs | Earlier means | Change since reset |
|---|---:|---:|---:|
| 717002 | 998 | [−0.203125, 0.359375] | [−0.125, 0.359375] |
| 818010 | 796 | [−0.203125, 0.78125] | [−0.15625, 0.328125] |
| 919006 | 873 | [−0.375, 0.1875] | [−0.28125, 0.15625] |
| 1020040 | 872 | [−0.265625, 0.328125] | [−0.171875, 0.234375] |
| 1130007 | 930 | [−0.296875, 0.390625] | [−0.234375, 0.25] |
| 1240030 | 848 | [−0.4375, 0.203125] | [−0.203125, 0.203125] |

Each column gives an outer cover for $-1\le g\le1$, with a
separate 1% allowance across 24 comparisons. For any given
true $g$, rejection on one of these groups requires a likelihood
ratio above 2400. No correction for counting the grid points is
needed to cover the true value. These allowances apply to each
specified family under its instrument assumptions. They do not
cover choosing the family retrospectively.

To bound whole intervals, remove a global phase so the free
generator is centred. For one path put
$D=(\pi/6)(3+\sqrt5)\sum U/2$. The first two derivatives of the
final vector have norm at most $D/2$ and $D^2/4$ by the product
rule and unitarity. Hence either sign probability has second
derivative bounded by $D^2$ in magnitude. At spacing $h=1/64$
add $D^2 h^2/8$ to the chord between measured-design probabilities.
Bound the log of this upper chord by its midpoint tangent, sum
tangents and take the larger endpoint. The [implementation](clock.py)
pads the upper probabilities up and the nominal probabilities
down by $10^{-10}$. This is a floating-point calculation.
[Checks](test_clock.py) include a hidden peak and perturbations
of the point probabilities.

## 2b · Which physical premise remains?

The [paired phase test](PHASE.md) asks which conclusions survive
uncertainty in the link. The [movement test](MOTION.md) leaves
the additional exposure coefficient compatible with zero after
fixing the chosen contact. Shuttle still steers **which** contact
goes first. A common field change or a different reference could
affect both the interpretation of motion and the clocks.

The [clock propositions](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1684)
require [two exact compensated fringes](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
or [two matched queries](../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean)
to separate elapsed time from a changed generator by those routes.
A noisy binary sign with two frequencies leaves these hypotheses
open. The [exterior clock comparison](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3324)
needs [a weighed source](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
including its supports, stationary exterior and calibrated radii.
Neither exposure provides this calibration. A limit on $g$ here
gives no limit on Newton's constant.

## Replay

Use the [full releases](../relays/REPLAY.md) and the repository
environment. The stored tables suffice for clock and phase scoring
without reopening the archives.

~~~sh
p=model.candidate_laws.unison_shuttle.balance_test
d=model/candidate_laws/unison_shuttle/balance_test
work=$(mktemp -d)
python -m "$p.clock" > "$work/clock.json"
python -m "$p.phase" > "$work/phase.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Phase.lean")
~~~

For both original deliveries run the following in Bash. Keep the
[original record pins](records.json) when checking the flux and
reference against the archived settings. The independent audit
compares the new extraction with the other receiver.

~~~sh
set -- ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007,1240030}
mkdir -p "$work/new"
python -m "$p.pairs" "$work/new/pairs" "$@" > "$work/new/records.json"
python -m "$p.audit" --blocks "$work/blocks" "$@"
python -m "$p.clock" "$work/new" "$work/blocks" > "$work/new/clock.json"
python -m "$p.phase" "$work/new" > "$work/new/phase.json"
python -m "$p.reference" "$@" > "$work/reference.json"
python -m model.candidate_laws.unison_shuttle.neutral.extract ../runs "$work/cache"
python -m "$p.audit_flux" "$work/cache" ../runs > "$work/audit.json"
python -m "$p.flux" ../runs "$work/audit.json" > "$work/flux.json"
~~~

[Motion replay](MOTION.md#replay) · [Phase-insensitive loop readings](../neutral/README.md)
