# Can a clock measure the work beside a probe?

**At junction 6 it can count how many of the two onward links
store a unit.** Send a double and a vacancy in separate releases.
For each sign, count ticks at 6 until the next movement or face
repair. The timing predicts which sign can go forward when the
source is reversed. It leaves two reflected routes tied.

This test uses [Duet](../../SPEC.md) and the [Duet Shared
control](README.md) on the complete Level 0 sphere. Both have
a finite price for changing an edge reading. That price explains
the deflection and the apparent difference between two clocks.
One unit means the work stored on a link with reading of
magnitude one. Rest mass, gravitational coupling and the
final law remain open.

[Preparations](fork_trial.py) · [Clock reader](fork_clock.py) ·
[Scoring](fork_read.py) · [Default hands](fork_native.py) ·
[Bounds](fork_bounds.py) · [Action checks](test_fork.py)

## 1 · What is changed

The [earlier paired launches](FACE.md) changed the distribution
of two mobile halves. Their reports could all be reproduced by
a walk on pairs. Here a separate signed probe encounters work
stored in the links after the source has cancelled. This is a
new preparation. Both studies use energy analysers during preparation.

Use single loads except for an extra sign $\sigma=\pm1$ at 0
and opposing signs $\tau,-\tau$ at the ends of a path $A,B,C$.
A plus gives a double, a minus a vacancy. All links start blank.
Give $A,B$ reserve 3.5 and all other homes reserve 3. The four
cases each have a reflected version.

| Placement of work | Path | Reflection | Units beside 6 |
| --- | --- | --- | ---: |
| Away from the junction | 10–14–13 | 11–12–13 | 0 |
| Across one side | 6–15–10 | 6–16–11 | 1 |
| Across both sides | 15–6–16 | 16–6–15 | 2 |
| On one pentagon with the launch | 6–15–5 | 6–16–7 | 1 |

Move the sign from $A$ to $B$ and repair $B,C$ strictly.
The first passage uses the two spare halves. The second leaves
a new half at each of $B,C$. Pass them along shortest contact
paths to 6 and 0 respectively. Move the probe from 0 to 6.
Book only these operations, retrying after waits. All attempts,
work measurements and phase answers count. From arrival onward
let the unmodified lottery run until the next motion or face
release. This event includes 6 in every case below.

The two passages of the source and the incoming probe leave
three unit links. All reserves are now at the floor. All loads
are single except at 6. The total excess cost, counting the
remaining sign, is four units throughout. For a side with
reading $e$, a passage changes the squared cost by
$(e\pm1)^2-e^2$. Both ends must afford it. A blank side costs
one unit, which the floor forbids. On a written side only
the passage that clears it can occur. The return to 0 can
always clear the launch. The other possibilities follow by
reading the two signs on the source path.

* Away from 6 the only move is back.
* On one side only $\sigma=-\tau$ can refund the next passage.
* On both sides either sign can go forward. The sign $\sigma=\tau$
  can move to $A$ and the other to $C$.
* On a shared pentagon, $\sigma=\tau$ makes three aligned
  passages. Continuing in that direction costs three units.
  A five-home comparison can instead release one unit. The
  opposite sign can go forward and cannot trigger this release.

The last case tests whether a short wait is always evidence for
another path. The orientation matters. The [action check](test_fork.py)
applies every address and choice to the launch ledger for each
sign, route, orientation and law. Until a move or release there
is no other change of that ledger. Hand readings can continue.
At the reserve floor the common admission in Duet Shared always
succeeds. The two rules may still prepare different hands.

## 2a · Counting the possible moves from ticks

Write $k$ for the number of funded directions including back,
$f$ for the number of active pentagons and $m$ for the sum of
the squared readings on 6–15 and 6–16 at launch. Over these
preparations each written side admits exactly one probe sign.
Hence

$$m=k_-+k_+-2.$$

Do not count the arrival edge. The earlier [payment probe](../../openwave/REFUND_PROBE.md)
reads signed work by eliciting payments. Here observer 6 does
not need a price, destination, detector phase or simulated time.
The apparatus supplies the preparation group, probe sign and
boundaries of each record. The final mark is included.

### Upper hands

Start all hands on ray 4 and use energy analysers for receiving
singles during booking. Keep the actual outcomes. At launch all
hands occupy the upper block. Until the stop this block is
invariant, and every local question has the same tick
probability $p=\exp((\sqrt5-3)/32)$. The final measurements
use the usual instruments. One allowed move needs the right
load edge, orientation and two ticks. The face needs five ticks.
Their respective probabilities per ordinary proposal are

$$ j=\frac{13p^2}{1200},\qquad s=\frac{p^5}{48}. $$

Home 6 is questioned with probability $11/80$ per proposal.
Set $H=k+25fp^3/13$. Summing all proposals without a tick at
6 gives a geometric count $T$ of ticks through the stop.
At each such tick the stop probability is $13pH/165$.
The chances of return, forward motion and release are

$$
\frac1H,\qquad \frac{k-1}{H},\qquad \frac{25fp^3}{13H}.
$$

These probabilities sum to one. The stopping label is
independent of the preceding number of ticks. No global
proposal count is supplied to the reader.

An observer who forces $f=0$ would read $H$ as the number of
directions. The active face gives about 2.79 even though
there is just one possible move. Over these routes, **four
times the forward fraction averaged equally over both signs**
is a second measure of $m$ in expectation. Each written side
gives one sign a forward chance of a half. An active face
only competes when there is no forward move.

### Forecast before the source is reversed

Generate 192 releases per sign, anonymous setting and law at
$\tau=+1$. Estimate $p$ from the first local answer of each
release. Given this estimate, select the largest geometric
likelihood of the two total tick counts among the six allowed
combinations of directions and release. Reflections have
identical tick laws. The limited list and the preparations
are inputs. The calculation does not determine the route
or a source on an unknown graph.

The first answers gave 2,997 of 3,072 ticks on Duet and
2,998 of 3,072 on Duet Shared. Each clock identified all
eight settings up to reflection. The smallest log likelihood
lead was 6.17 on Duet and 1.52 on Duet Shared. Retain the
smaller margin. These leads have no assigned error probability.

Freeze the probabilities with the sign columns interchanged.
On fresh releases take $\tau=-1$ and 384 trials per sign,
group and law. Use the two-sided equal-tail binomial test
of the return count, maximizing its probability over the
transferred exact 99.5 percent interval for $p$ per law.
Count any impossible outcome as a failure. The threshold is
$.04/32$ at each comparison. The two calibration risks and
the sum of the 32 test risks give a bound of .05 under
correct settings. This does not bound the risk of picking
a wrong setting in calibration. Audit those separately.

| Held result | Duet | Duet Shared |
| --- | ---: | ---: |
| Returns | 4,080 | 4,182 |
| Forward | 1,555 | 1,494 |
| Released | 509 | 468 |
| Failed comparisons out of 16 | 0 | 0 |
| Smallest test probability | .240 | .074 |
| Sum of squared standardized return errors on variable cells | 4.37 | 10.79 |
| Log likelihood gain in nats | 1,886.38 | 1,739.13 |

The comparator for the gain fits the three outcome frequencies
per sign to the held panel itself, omitting the group. Keeping
the original source orientation would make 1,298 and 1,207
observations impossible. Suppressing the competing repair
would miss all releases.

| Stored units from four times the forward fraction | Duet | Duet Shared |
| --- | ---: | ---: |
| Away | 0 | 0 |
| One side | 1.018 | .982 |
| Both sides | 1.995 | 1.966 |
| One side with pentagon | 1.036 | .943 |

Each entry uses 1,536 releases including both signs.
The standard error is at most .052 units by the Bernoulli
variance bound. These work estimates use observed destinations
and provide a check on the earlier timing inference.

## 2b · Do the two clocks run at different rates?

Match the launch from 0 to 6 and the immediate return to 0.
Exclude the launch and include the return. Keep other outcomes
in the first test. The following comparison concerns just the
matched trips. Both homes count their ready answers. As a second
clock, 0 counts its own ready answers on the face 0–4, and 6
counts its own on the disjoint face 6, 10, 11, 15, 16.

In the upper preparation set $\lambda=kj+fs$. Before a stop,
each home ticks with probability $11p/80$ per proposal.
All terminal events include a tick at 6. Only a return
or an active face includes a tick at 0. For a mark with
nonterminal probability $v$ per proposal, the mean count
before the terminal event is $v/\lambda$ even conditional
on a return. Indeed each nonterminal prefix gets the same
factor $j/\lambda$ for an eventual first stop by return.
The endpoints themselves contribute one tick each. Therefore

$$
\mathbb E[T_0-T_6\mid\mathrm{return}]
=\frac{(k-1)j}{\lambda}=\frac{k-1}{H}.
$$

Neither selected face can stop the run. Each face clock
therefore has conditional mean $p/(48\lambda)=25/(13pH)$.
On the very same trips **the ordinary clocks can differ in
mean by half a tick while the two face clocks agree in mean**.

| Law | $(k,f)$ | Returns | All ticks at 0 minus 6 | Face ticks at 0 minus 6 |
| --- | --- | ---: | ---: | ---: |
| Duet | 1, 0 | 2,304 | +.055 ± .079 | +.067 ± .043 |
| Duet | 2, 0 | 1,517 | +.543 ± .067 | −.024 ± .038 |
| Duet | 1, 1 | 259 | +.162 ± .142 | +.116 ± .065 |
| Duet Shared | 1, 0 | 2,304 | +.004 ± .077 | −.064 ± .040 |
| Duet Shared | 2, 0 | 1,578 | +.482 ± .065 | −.042 ± .036 |
| Duet Shared | 1, 1 | 300 | +.040 ± .123 | +.040 ± .068 |

Errors use the sample standard deviation of matched differences
divided by the square root of the number of returns. Including
all stops, the pooled tick fractions at 6 ranged from .9740 to
.9773 across the six groups. All have the same theoretical rate
per question. When $k=2$ the ratio of the two expected ordinary
counts is $1+13p/165$, while the ratio on faces is one. A single
relative clock multiplier calibrated on the $k=1$ returns cannot
account for both by itself. Selecting returns changes the sample
of questions. The difference follows without any change of lapse.

## 2a · Will the reading survive a different hand?

The transfer panel uses the laws' ordinary opening hands and
unaltered receiving detectors **including during booking**.
The addresses, payment plan and supplied start and stop remain.
The calibration forecast stays frozen. Now let 6 keep the kind
of each tick, including the last. This additional information
distinguishes a terminal load from a terminal face. No partner
identity, answer, move, destination or price enters the test.

With all reserves at the floor, any local tick probability lies
between $q=\exp(-3/16)$ and $p$. The incoming hands factor after
each comparison. In particular a strict repair measures both
hands sharply at the end. On a given history the chance of a
tick at 6 is independent of which incident address is offered.
Thus given a load tick at 6, the three neighbours are uniform,
the motion ballot is fair and each funded partner ticks with
probability in $[q,p]$. For one exit the chance of ending at
that mark is at most $a=p/6$. For two exits it is at least
$b=q/3>a$. This argument allows the probabilities to change
after every question.

On a load tick multiply by $b/a$ if the run ends there and by
$(1-b)/(1-a)$ otherwise. Other marks multiply by one. Under
one exit each factor has conditional mean at most one before
the mark. Under two exits the reciprocal has that property.
Reset the apparatus for each release and keep multiplying.
For a face tick, an active face ends the run with probability
at least $q^4/3$. A terminal face proves activity. To test
against activity multiply by $1/(1-q^4/3)$ per nonterminal
face tick and by zero on a terminal face.

Each nonnegative product has expectation at most one under
its null, including at the stated stop by truncation and
Fatou's lemma. The lower readiness bound makes the return
possible with a positive lower bound at every proposal, so
the stop is almost surely finite. Use 6,400 for either
decision and retain a tie if neither side wins. At most one
direction of each test is false. A union bound over the two
tests in 32 groups gives at most .01 probability of **any**
false decision in this experiment.

### Predicting the return without a fixed tick rate

Cancel the instantaneous probability that 6 ticks between
the competing events. For the other participant use $[q,p]$,
and for the four others on an active face use $[q^4,p^4]$.
Each history's conditional return fraction among stops lies in

$$
\left[
\frac{q}{q+(k-1)p+25 f p^4/13},
\frac{p}{p+(k-1)q+25 f q^4/13}
\right].
$$

Weighting by first-stop probabilities preserves the bounds.
Use $k,f$ from the earlier clock forecast and the same exact
test maximized over this interval, now at $.05/32$. The risk
for this separate comparison assumes correct settings.

With 320 new releases per sign, group and law, observer 6
identified both $k$ and $f$ for every sign in all eight
groups on each law. No ties or contradictions. The smallest
absolute log likelihood ratio between the direction counts
was 35.03 on Duet and 34.54 on Duet Shared against the
threshold $\log 6400=8.76$.

| $(k,f)$ from the earlier clock | Predicted return interval | Duet | Duet Shared |
| --- | ---: | ---: | ---: |
| 1, 0 | 1 | 1,920 / 1,920 | 1,920 / 1,920 |
| 2, 0 | [.4591, .5409] | 1,258 / 2,560 | 1,256 / 2,560 |
| 1, 1 | [.3217, .5181] | 236 / 640 | 270 / 640 |

The tests apply to the individual groups before pooling.
The smallest probabilities were .131 and .962. In contrast,
applying the original upper point probabilities to these
default hands gave individual probabilities as low as .0030
and .0089. These are exploratory comparisons. Neither passes
the threshold for 32 tests.

### Can an idle offer predict an actual return?

[Repeat](fork_repeat.py) the largest point discrepancy per law.
Duet E− returned 187 times in 320 launches against an upper
forecast of .5. Duet Shared C− returned 138 times in 320
against .35875. E runs across both sides and C has the
competing pentagon. Both send a vacancy from 0 to 6.

Before any stop, count every load question at 0–6 where
both answer ready but the ballot leaves the vacancy at 6.
On that same prior history the other ballot returns it to
0. Readiness does not depend on the ballot. The departure
link is refundable throughout. Hence the conditional chance
of a hold equals that of a return at every still-live question.
Sum over questions and all live histories. At most one
return is possible. The **mean number of holds** is therefore
the return probability, even when the hands evolve after
a hold. Count every hold even when a trial has several.
No terminal outcome enters the prediction.

Use 3,072 fresh releases per case to count holds. Freeze
their means before another 4,096 releases per case.
Keep the original observations outside both samples. Compare
the two original point forecasts by two-sided equal-tail
tests at .025 each on the repeat. Check the intervals as a
separate family. Report the difference from the hold estimate
with both standard errors in quadrature, flagging differences
above three combined errors.

| Repeated case | Upper point | Hold prediction | Return count | Measured probability |
| --- | ---: | ---: | ---: | ---: |
| Duet E− | .50000 | .51790 ± .01603 | 2,068 / 4,096 | .50488 ± .00781 |
| Duet Shared C− | .35875 | .41406 ± .01399 | 1,689 / 4,096 | .41235 ± .00769 |

The E− discrepancy did not repeat (test probability .542).
**The upper calibration failed on C−** with test probability
$1.57\times10^{-12}$. Both repeats were inside the bounds
for changing hands. Measured minus the hold prediction was
−.01302 ± .01783 and −.00171 ± .01596 respectively. The
default-hand readings resolve a change in the competition
between return and release. This comparison selects two
different routes on different laws. It does not isolate a
difference between the laws.

## What survives the controls?

There is a quantitative obstruction to reading every turn as
a sign-independent change of path. On the route across both
sides, the two signs have identical upper clock laws and the
same chance of continuing. Yet if one sign can continue to
15, the other can only continue to 16. Even with the usual
hands, for one sign the chance of continuing to 15 is at
least $q/(q+p)>.459$, and for the other it is zero. Any
common probability for those two outcomes must miss by at
least .229 on one sign. Averaging the signs conceals this
difference. Reversing the source exchanges the directions.

This excludes a common steering probability **alone**.
The signed prices already predict the direction and the
difference between the selected clocks. Neither the clock
count nor the probe distinguishes a common gravitational
contribution on top of that explanation. This comparison
has no independently measured radius. Testing such a
claim requires a source-dependent residual after
matching the allowed moves, the payment response, the
signal and the two clock calibrations at the same events.

## Reproduction and limits

These are fresh executions of the Python laws on the full
twenty homes. The Collider at b07fd7d1 had no Duet runner.
The booked opening, sign reversal, launch and end markers
are supplied apparatus. A bound on attempts aborts a study
on failure. No limit was reached. Records from different
laws and detector settings remain separate.

The [upper replay](fork_replay.py) shares the mesh, port turns
and booking list. It reconstructs the lottery, prices, hand
rays, measurements and stop without the law's comparison
method. The [native replay](fork_audit.py) uses the law's
integer action, initial ray, port turns and phase bases.
It checks the draws and propagates the two hands through the
work and phase measurements separately, without the law's
joint comparison or singular value decomposition. The
[clock checks](test_junction_reader.py) and [native checks](test_native_junction.py)
include redaction, ties, likelihood bounds and corruption.

Run at the OPH root with one BLAS thread, Python 3.12 and
NumPy 2.3.5. The three plan files supply provenance hashes
only. For a fresh experiment the first command copies the
designs on this page into a new directory. Its hashes will
differ from those of the original plans written before each
panel. Source bytes and library versions can also change the
manifests.

~~~sh
python -c "from pathlib import Path; p=Path('trial'); p.mkdir(); src=Path('model/candidate_laws/duet/experiments/duet_shared/JUNCTION.md').read_bytes(); [(p/n).write_bytes(src) for n in ('PLAN.md','NATIVE.md','REPEAT.md')]"
python -m model.candidate_laws.duet.experiments.duet_shared.fork_trial trial calibration
python -m model.candidate_laws.duet.experiments.duet_shared.fork_clock trial
python -m model.candidate_laws.duet.experiments.duet_shared.fork_trial trial held
python -m model.candidate_laws.duet.experiments.duet_shared.fork_replay trial/calibration
python -m model.candidate_laws.duet.experiments.duet_shared.fork_replay trial/held
python -m model.candidate_laws.duet.experiments.duet_shared.fork_read trial
python -m model.candidate_laws.duet.experiments.duet_shared.fork_native trial
python -m model.candidate_laws.duet.experiments.duet_shared.fork_bounds trial
python -m model.candidate_laws.duet.experiments.duet_shared.fork_audit trial
python -m model.candidate_laws.duet.experiments.duet_shared.fork_repeat trial holds
python -m model.candidate_laws.duet.experiments.duet_shared.fork_repeat trial seal
python -m model.candidate_laws.duet.experiments.duet_shared.fork_repeat trial repeat
python -m model.candidate_laws.duet.experiments.duet_shared.fork_repeat trial score
python -m model.candidate_laws.duet.experiments.duet_shared.fork_repeat trial verify
~~~

The five panels contain 43,008 independent releases
and 3,058,048 booked and free comparisons. The table
gives the SHA-256 of each manifest and of the two frozen
forecasts, in order of use. There are 192, 384 and 320
releases per setting, sign and law in the first three panels,
then 3,072 and 4,096 per selected case.

| Record | SHA-256 |
| --- | --- |
| Upper calibration | `066bfd9ea08522b961b8e2140596e7782748886f84e7ce58b6770a5e164b910a` |
| Upper forecast | `94427597194e11a5927cc7ff5fa17c0f490567a38b153b12621c3788fc1ea9d0` |
| Held reversal | `c0b08230b83dff4683e55adc3b72b10411bf9972f1fd7a5daef673ae22293701` |
| Default hands | `964bc076d5103519731d503e4d647473b5097847ebc6d14b4364158a13d14123` |
| Hold counts | `b5e4e999006db894a6e6b5d5d3a83072bea4c6ed7c9147fa8559263903f621a0` |
| Hold forecast | `abfdae2a2537c029c0246425c2c8773c07c546a437df71d642f47450b8b2b10b` |
| Fresh repeat | `b9dc454ae7e9a357047f5a0686f0c6590f2d069214539a9a5e8107f46025b978` |

The first seeds are 261130000, 261140000, 261160000,
261180000 and 261190000. Each preparation and its later
free comparisons use distinct streams.
