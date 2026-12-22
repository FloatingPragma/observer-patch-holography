# Can the ring predict where two halves meet?

Ten observers on a ring receive no reports from either cap. They
count how often two halves reunite on the ring. That change predicts
a different measurement by observer 13 in a fresh release panel.
The two preparations have the same individual mean clock rates
at **all twenty** homes. They can differ in where the halves meet.

The laws here are [Duet](../../README.md) and its experimental
[Duet Shared](README.md) control. The final law remains open.
The prediction uses the paid reunion and the calibrated preparation.
It is separate from the [bound for a reader of clock bits alone](OUTSIDE.md).

[Preparation](face_trial.py) · [Reader](face_read.py) ·
[Independent replay](face_replay.py) · [Rate check](face_balance.py) ·
[Regional comparison](face_source.py)

## 1 · What is released

Use the complete Level 0 sphere. Call 10 through 14 the front cap,
0 through 4 the back cap, and 5 through 9 and 15 through 19 the ring.
Ten edges lie on the two caps, ten on the ring, and ten spokes join
the ring to the caps.

Start with a double and a vacancy at opposite ends of one edge,
choosing their orientation with equal chances. The remaining loads
are single. Give each home reserve 3 and upper ray 4, with blank
links. Book that edge for a load comparison until strict repair.
Use an energy basis for both receiving analysers. Keep the failed
attempts and every work and phase outcome. The five-level rule
and the booked comparison are separate inputs.

Strict repair leaves single loads, a signed unit on the repaired
edge and an extra half at each end. The upper block is invariant.
A face has five edges, so a single nonzero edge cannot fund a
release by a face. Load comparisons remain quiet. Every subsequent
proposal is free. Stop at the first transfer onto the other half,
identified at both ends by the incoming pair of reserve labels
$(7,7)$ and the outgoing label 8 at the receiver. This settles
the load and face repairs. The transfer stop ends the experiment.
The rule can continue to move reserve.

### How to change the source while matching single clocks

In the spoke preparation choose a uniform spoke. In the belt
preparation choose a uniform cap edge with probability $a$ and
a uniform ring edge otherwise. Set $a$ once for each law, using
the [occupation calculation](outside.py) before drawing releases.

Let $u_C,u_R,u_S$ be the expected numbers of holders in the front
cap at a pooled question after a cap, ring or spoke launch.
Choose $a=(u_S-u_R)/(u_C-u_R)$. This gives .5220552875 for
Duet and .5225032147 for Duet Shared. The choice is a calibration.
Rotation around the cap axis and exchange of the caps act
transitively on the ten cap homes and on the ten ring homes.
Thus the cap total fixes all twenty one-home means, since the
two groups together hold two halves. These means determine the
marginal ready rates by the [upper-block rule](ECHO.md). The
claim concerns rates pooled over questions. It leaves entire
one-home histories, correlations and single-run counts free.

The [residual check](face_balance.py) accounts for rounded launch
weights. In the notation of the [outside calculation](OUTSIDE.md),
$H_r x=(6r/19)b$ for the change $b$ in launch probabilities and
the occupation contrast $x$. To bound the inverse norm, take
$h=(19,27,32,34,35)$ from the [contact distance walk](RANGES.md).
Either half has the same neighbour counts relative to the other.
At distance $j$, the solution of $H_r v=\mathbf1$ is

$$v_j=h_j/6+(1/r-1)19/6.$$

This follows by substitution in the five first-step equations.
The inverse is symmetric and nonnegative. Every column sum is less
than 6 for $r\ge31/32$. Treat each computed component of $x$ as an
exact rational, enclose $\exp(-1/32)$ by consecutive Taylor sums
and evaluate the residual at both ends. Convexity bounds the sum
of absolute residuals throughout. Six times that sum bounds the
total absolute occupation error. The same calculation checks each
marginal and both transfers of the measured contrast below.

## 2a · What the outside observers can predict

At the end of each run, the apparatus publishes the internal
contact reports of each group over its calibrated links. Each
party can distinguish successive occurrences on the same contact.
No question involving a cap enters the ring reader. A release
without a ring reunion contributes zero. The run boundaries and
preparation arm are supplied. There is no common physical duration
assigned to the run or to publication.

Write $R$ for the pooled occupation probability of the ten ring
edges, $B$ for that of the five front edges and $D$ for that
of the five front diagonals. Write $\Delta$ for belts minus
spokes. The corresponding reunion probabilities on the ring
and front edges are $P_R$ and $P_B$. Every occupied edge has
the same hazard of reunion under a given law. Its share among
all reunions is therefore its share of total adjacent occupation,
which is $3/19$. Thus $P_R=19R/3$ and $P_B=19B/3$.

The [rational inverse](OUTSIDE.md) with the marginal means
fixed gives $2059\Delta D=724\Delta R$. On the same domain the
[Duet identity](../../geometry/SOURCE.md) gives
$4095\Delta D=1448(\Delta B+\Delta D)$. Both use the same
nonadjacent equations on Duet Shared. The [tests](test_face_trial.py)
also check the edge sum directly against all columns of the
inverse. Hence

$$
\boxed{\Delta P_B=\frac{2647}{4118}\Delta P_R,\qquad
\Delta D=\frac3{19}\frac{724}{2059}\Delta P_R.}
$$

The hidden-face coefficients are properties of the contact graph.
No observations from the held launches are used to set them.
The first experiment supplies the measured $\Delta P_R$. Separate
releases test the two predictions. In particular, the first is
not the complement of the ring count on the same releases.
Reunion on a spoke or on the back cap is also possible.

### Which rule supplied the answers?

Use a ring load question with both incoming reserve labels 7.
Let $p$ be the empty ready probability and $z=\exp(-1/32)$.
The conditional probabilities of a joint wait under the two
rules are

$$w_D=(1-pz)^2,\qquad w_S=1-z+z(1-p)^2.$$

Count all such questions and their joint waits. A likelihood
ratio for these binary outcomes multiplies $w_S/w_D$ on each
joint wait and $(1-w_S)/(1-w_D)$ otherwise. All other questions
contribute factor one. Under Duet, each factor has conditional
mean one given the history and the current question before the
answers. The inverse ratio has this property under Duet Shared.
Thus the nonnegative product has expectation at most one under
its null at the declared stop, by truncation and Fatou's lemma.
The probability of falsely choosing the other rule at odds of
100 or more is at most .01 under either rule. Leave the comparison
open at smaller odds. This bound allows the number of eligible
questions to vary. It assumes the two choices, the specified
instrument and honest prices. With both labels 6, both rules
give $(1-p)^2$.

### What the ring saw

Each law supplied 512 independent releases per arm. The ring
saw 207 reunions on belts and 113 on spokes under Duet. Under
Duet Shared it saw 197 and 103. By coincidence the two measured
contrasts are equal. Keep their errors separate.

| Law | Ring contrast | Front forecast | Diagonal forecast |
| --- | ---: | ---: | ---: |
| Duet | .18359 ± .02842 | .11801 ± .01827 | .01019 ± .00158 |
| Duet Shared | .18359 ± .02789 | .11801 ± .01793 | .01019 ± .00155 |

Each error is one standard error across independent releases.
Under each law the [calculation from the launch alone](face_balance.py)
also predicts the response. It gives front contrasts .09929 and
.10130 respectively. This is a known preparation with a predicted
effect. The ring provides a second way to estimate it.

| Law | Joint waits at 7,7 | Log odds for Shared | Joint waits at 6,6 | Expected empty count |
| --- | ---: | ---: | ---: | ---: |
| Duet | 7 / 2,310 | −49.91 | 200 / 390,010 | 217.04 |
| Duet Shared | 75 / 2,395 | +111.94 | 196 / 360,260 | 200.48 |

The priced answers selected the right law twice. The earlier
[ring score](OUTSIDE.md) from clock answers alone gave −.01677
± .01659 and +.07052 ± .01916. Both decisions agree with the
priced test. Its error bound of .845 at 1,024 releases per law
gives little assurance on its own.

### What follows for a region

Write $Y_i=1-X_i/p$ for the centred ready bit on a front question.
The sum of the five diagonal products $Y_iY_j$ has expectation
$cD$, with $c=(1-z)^2$ for Duet and $c=1-z$ for Duet Shared.
This follows by conditioning on which homes hold halves, as
in the [outside calculation](OUTSIDE.md). Rotation gives equal
weight to all five diagonals. When individual rates stay fixed,
the chance that **both** homes of one specified diagonal tick
changes by $p^2c\Delta D/5$.

For the six outcomes of [observer 13's reader](../../geometry/SOURCE.md),
report which diagonal holds the pair, or report outside.
Its Shannon entropy is $S=-D\log(D/5)-(1-D)\log(1-D)$.
On each arm $D\le3/19$. Indeed, away from contact the occupation
of a placement averages its six neighbours, so the maximum occurs
at an edge. Rotation places each edge in an orbit of at least five,
whose total mass cannot exceed $3/19$. Each diagonal is thus
bounded by $3/95$. Let $t$ be the fraction of launches drawn
from the belt preparation. Equal expected exposure makes $D(t)$
linear. Hence if $\Delta D>0$,

$$
\frac{dS}{dt}=\log\frac{5(1-D)}{D}\,\Delta D
\ \ge\ \log(80/3)\,\Delta D .
$$

Treating the two arms as independent Bernoulli panels, the
two-sided Hoeffding tail for their difference is at most
$2\exp(-512u^2)$ at error $u$. Use $u=\sqrt{\log(80)/512}$
and sum the two laws' risks. The [transferred bounds](face_source.py)
cover both laws simultaneously with probability at least .95
under the calibrated preparations. They use the ideal probabilities
of the rules. The recorded cap weights give marginal occupation
errors below $10^{-13}$ and absolute errors below $10^{-10}$
in the two transfer equations. The displayed limits include
rounding outwards.

| Implication of the ring data | Duet | Duet Shared |
| --- | ---: | ---: |
| Front reunion contrast | [.05854, .17749] | [.05854, .17749] |
| Five diagonals together | [.00505, .01534] | [.00505, .01534] |
| Sum of centred products | [.00000478, .00001452] | [.0001555, .0004717] |
| Both tick on one diagonal | [.00000091, .00000277] | [.00002966, .00008994] |
| Entropy derivative in nats per unit $t$ | above .0166 | above .0166 |

A common multiplicative change of all rates with the rest of the
clock process fixed would have to leave the multiplier at one.
It cannot by itself explain the changing coincidences. A change
in correlations between the holders suffices.

## 2a · What 13 can learn with prices hidden

A supplementary test uses **only** the ordered five answers on
each question of the front face. Observer 13 needs the supplied
release boundaries. It receives no timing information between
these questions. The test was added during generation of the
held panel, before reading its answers.

Write $s=1/48$ for a front question and $j=p^2z/600$ for an
individual directed transfer to an empty home per proposal.
A front question cannot change the pair. Sum over the unseen
questions before the next front question, using the loss matrix
$H_r$ from the [outside calculation](OUTSIDE.md). The matrix
of reaching the next front reading and its incoming placement is

$$
K=\sum_{m\ge0}[(1-s)I-jH_r]^m sI=(I+jH_r/s)^{-1}.
$$

The missing row probability $b=\mathbf1-K\mathbf1$ gives reunion
before another front reading. For one five-bit answer $w$, let
$E_w$ be the diagonal matrix of its probabilities by placement.
Use independent answers under Duet. Under Duet Shared, with
probability $z$ all five answer independently at rate $p$.
Otherwise the holders wait and the empty homes still answer
independently at rate $p$. For a launch row $a$, the probability
of the observed sequence given its length $n$ is

$$
L_a(w_1,\ldots,w_n)=
\frac{a K E_{w_1}\cdots K E_{w_n} b}{a K^n b}.
$$

The denominator is the same on both arms by edge symmetry.
It can differ between laws. Dividing by it prevents the number
of reports alone from deciding either test. An empty record
gives likelihood one. The [reader](face_clock.py) sums over all
190 placements. It never uses the realized placement.

### The sign changes on one clock

Conditional on seeing question $n$, take the probability that
13 answers ready there. Weight each placement by $a K^n$,
normalize and read the appropriate marginal of the five bits.

| Law | Question | Belts | Spokes |
| --- | ---: | ---: | ---: |
| Duet | 1 | .97329030 | .97340548 |
| Duet | 20 | .97341505 | .97337900 |
| Duet Shared | 1 | .97328796 | .97340548 |
| Duet Shared | 20 | .97341541 | .97337831 |

These are predictions of the calibrated laws. Matching the pooled
mean conceals a **reversal** at specified readings of one home.
Each row compares releases reaching that question. The table
does not describe one clock slowing down and then speeding up
on a single trip.

An [independent integer calculation](face_count.py) races the
face against six directed attempts. Each attempt succeeds on an
empty target and reunites on an occupied target with probability
$r$, leaving the pair unchanged on failure. Given either a face
or an attempt, the chance of a face is $f=s/(s+6j)$. In the
race continued formally after absorption, $m$ attempts precede
the $n$th face with probability
$\binom{m+n-1}{m} f^n(1-f)^m$. Keep absorption as a separate
outcome. Bound the square root by integer roots and exponentials
by alternating sums through orders 11 and 12. Round the two
race probabilities, move probabilities and live and absorbed
masses down in units of $10^{-20}$. Sum through $m=119$.
The unassigned mass including the tail is below $10^{-13}$.
Assigning all of it to surviving holders or to surviving empty
homes bounds both conditional probabilities. The [checks](test_face_trial.py)
compare these intervals to the matrix prediction. The sign
holds under either rounding extreme.

### Can the ordered answers separate the preparations?

Pair the first belt release with the first spoke release, and
so on within a law. For each page form the log ratio of its
two conditional probabilities, belts over spokes. Call the
difference between these scores on the two pages $d$. For
each pair multiply the evidence by $2/(1+\exp(-d))$.
The input to each score omits the arm. The scorer uses the
arm to evaluate which order it predicted.

Under independent identical page distributions, reversing the
two pages has equal probability and reverses $d$. The factors
for the two orders sum to two. The product of the observed
factors over independent pairs has mean one. A threshold
of 200 bounds the chance of any false separation across
two laws by .01. This test remains
valid for any fixed score under that null. Separately, with
the arm supplied, compare the two rules by adding log ratios
of the conditional probabilities, Shared over Duet. Use odds
of 100 for either direction under those two simple hypotheses.

## 2a · What the held panel recorded

The ring forecast was frozen before drawing another 1,024
releases per arm per law. All releases count, including those
with no front question. The primary test was a two-sided
Fisher comparison of front reunions within each law at .025.
Each release can contribute at most one. The secondaries
below are diagnostics.

| Law | Belts | Spokes | Front change | Measured minus forecast | Fisher probability |
| --- | ---: | ---: | ---: | ---: | ---: |
| Duet | 194 | 114 | .07813 ± .01571 | −.03989 ± .02410 | $9.29\,10^{-7}$ |
| Duet Shared | 194 | 87 | .10449 ± .01504 | −.01352 ± .02340 | $5.99\,10^{-12}$ |

Both tests reject zero change. **The ring overpredicted both
increases.** The errors are 1.66 and .58 combined standard
errors. Agreement in direction does not validate the exact
coefficient by itself. The coefficient uses the contact graph
and the calibrated equality of the one-home rates.

| Diagnostic change | Duet | Duet Shared |
| --- | ---: | ---: |
| Either cap | .19922 ± .01977 | .21680 ± .01974 |
| Either cap minus twice the front forecast | −.03680 ± .04155 | −.01923 ± .04093 |
| Diagonal frequency | .00759 ± .00330 | .01081 ± .00304 |
| Diagonal frequency minus forecast | −.00260 ± .00366 | .00062 ± .00341 |
| 13 holds a half | −.00641 ± .00699 | .00339 ± .00686 |
| 13 answers ready | −.00010 ± .00106 | .00069 ± .00115 |
| Entropy of six outcomes in nats | .04027 ± .01745 | .05875 ± .01641 |
| Sum of centred products | .000015 ± .000410 | .000586 ± .000482 |

On Duet the diagonal counts were 1,298 of 46,211 and 925
of 45,122 questions. On Duet Shared they were 1,168 of
43,283 and 637 of 39,383. For any pooled ratio $y=\sum Y_i/\sum N_i$
the reported standard error is the sample standard deviation
of $Y_i-yN_i$ over releases times $\sqrt n/\sum N_i$. Scale it by
$|dS/dD|$ for each arm's symmetry-based entropy estimate. Add
variances for independent arms and independent forecast errors.
Keep the two caps of one release together. The measured products
alone leave zero plausible. The positive bounds above come from
the measured ring and the conditional probability calculation.

### Scoring the ordered clocks

| Actual rule | Pairs | Correct orders | Ties | Log evidence for preparation | Log odds for Shared |
| --- | ---: | ---: | ---: | ---: | ---: |
| Duet | 1,024 | 496 | 20 | −.145 | −24.91 |
| Duet Shared | 1,024 | 502 | 29 | +.366 | +35.26 |

This reader did **not** resolve the preparation. Both log
scores lie below $\log 200$. Given the arm, it distinguished
the rules on both panels, with absolute log odds above
$\log 100$. This uses the order of local answers and five
bits per question. It is a different instrument from the
ring product score. Neither comparison directly resolves
the small predicted reversal of one marginal tick rate.

As a further diagnostic, keep each page with at least $n$
front questions and count the ready answers at 13 on just
question $n$. The held contrasts are below. Both first
estimates have the opposite sign to the calculation and an
error much larger than the prediction. The twentieth
estimates also leave both signs plausible.

| Question | Duet | Duet Shared |
| --- | ---: | ---: |
| 1 | .00071 ± .00759 | .00123 ± .00766 |
| 20 | .00438 ± .00982 | .00121 ± .00826 |

The [replay](face_replay.py) checked 2,048 ring releases
with 2,158 booked and 4,299,406 free comparisons, then 4,096
held releases with 4,305 booked and 8,399,311 free comparisons.
The replay shares the mesh and the port turn with the law.
It constructs the launch classes, readiness, work and phase
answers, paid moves and stop separately from the law's
comparison method.

## 2b · What the observers agree on

The ring and observer 13 compare preparation contrasts. No
event on the ring is paired to a particular reunion in the
held releases. Within each release participants identify
shared contacts by their two ends or five homes and occurrence
number on that contact. Order is local. The supplied publication
and release boundaries do not furnish independent ranges.

There is an exact surface explanation of **all** the answers
used here. Start the two holdings at the repaired edge. Draw
a question on the graph. Use the holder positions to draw its
ready bits by the rule for that law. Move a half only on an
accepted reserve offer from a holder. Keep the signed repair
edge fixed. The upper block makes readiness independent of
the hand ray. No further work or phase analyser fires before
reunion. Conditional on the opening, the full rule therefore
gives exactly this next-report distribution and the same
update of holdings. Induction gives equality on every finite
history. Reunion occurs almost surely, so the equality also
holds for stopped pages and any reader of those pages. The
[replay](face_replay.py) checks this projection against the
executed law. It does not generate the experimental records.

The five diagonals count the same placements in the two
[round charts](../../geometry/SOURCE.md) for assigned radii
.22 and .27 about the mean of the face directions. The charts
can still give different proper distances. Suppose the fixed
areas and volumes apply and this reader alone saturates a
stationary area and entropy balance on an admitted two-sided
path at interior $t$. Its entropy derivative would vanish.
The positive bound tests that joint assignment. The experiment
does not identify the reader's entropy with modular energy,
fix proper volume by clock means or establish a change in
stress. It redistributes the same work. Testing gravity still
requires a separately calibrated signal or probe on the same
source comparison. Neither proper time nor a particle species
follows from these returns.

## Replay

The Python law made both panels on the complete Level 0
sphere. The [Collider](https://github.com/muellerberndt/large-defect-collider)
at b07fd7d1 had no Duet runner. These are fresh releases.
The launch, preparation and free proposals use separate
random streams within each seed. Seeds 261030000 through
261032047 supplied the ring. Seeds 261040000 through
261044095 supplied the held panel. Each manifest includes
the rule hashes and the digest of every uncompressed record.
The held inputs include the digest of the forecast. Source
bytes, numerical libraries and line endings can affect hashes.
Run from the repository root with a fresh directory, Python
3.12 and NumPy 2.3.5. Use one BLAS thread.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.face_trial trial ring
python -m model.candidate_laws.duet.experiments.duet_shared.face_replay trial/ring
python -m model.candidate_laws.duet.experiments.duet_shared.face_balance trial/ring/inputs.json
python -m model.candidate_laws.duet.experiments.duet_shared.face_read trial seal
python -m model.candidate_laws.duet.experiments.duet_shared.face_source trial infer
python -m model.candidate_laws.duet.experiments.duet_shared.face_trial trial face
python -m model.candidate_laws.duet.experiments.duet_shared.face_replay trial/face
python -m model.candidate_laws.duet.experiments.duet_shared.face_read trial score
python -m model.candidate_laws.duet.experiments.duet_shared.face_source trial compare
python -m model.candidate_laws.duet.experiments.duet_shared.face_clock trial/face
python -m model.candidate_laws.duet.experiments.duet_shared.face_count
~~~

SHA-256 of the ring manifest, the frozen forecast and the held
manifest, in that order

~~~
a9c7f37838e0915b6012ebd351295a3eb27f31d0a81bc8736e5494337e821fa3
cc01cfe3da883214662df86c30458286c0c5a035a177bef7afac6ec7359bdacb
03f36d6c96253ba001292847a07c9adadd042692d92fef09064a5178579021e8
~~~
