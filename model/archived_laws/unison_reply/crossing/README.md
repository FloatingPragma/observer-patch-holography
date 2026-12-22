# How much does the last sign tell an observer?

**Three cases matter to the next contact.** In one ordinary settlement
of Unison Reply, observer 0 can distinguish a minus sign, no reading
and a plus sign by the appointment orders they predict. The simplest
three prices in the tested class predict all 800 next lists on six
reserved starts. Four of those starts give a different transfer when
the feedback is removed. The [repair law](../law.py) is unchanged.

**A clock can answer through that same rule.** In a separate controlled
experiment on 20 homes, observer 12 can distinguish two preparations
of a moving vacancy using its own sign. Observer 11 can read the
answer back in its next appointments. These comparisons establish
a return on the record clock. Physical travel time remains open.

[Ordinary tests](RESERVE.md) · [Clock test](PLAN.md) · [Paired control](CONTROL.md)
· [Tests](test_crossing.py) · [Finite proofs](Return.lean)

## 1 · Infer the smallest memory in one class

Use the delivered active reports at 0 on ordinary L0-1990003, checked
against 19. Compare two contacts at one home. An equal-load edge gets
score zero. An edge with a unit load difference gets the signed meter
$d c$ less a price determined by the previous sign on the single.
A visit before the zero edge gives an upper bound on the price.
A visit after it gives a lower bound. Allow ties in both directions
for this test.

| Previous report | Necessary lower bound | Necessary upper bound | Simplest choice |
|---|---:|---:|---:|
| Minus | −0.00725 | 0.32320 | 0 |
| No read | 0.47877 | 0.58113 | 1/2 |
| Plus | 0.89435 | 2.11822 | 1 |

[Exact bounds and witness contacts](memory.json) · [Reader](memory.py).
Even the outward-rounded intervals are disjoint. The Lean theorem
`no_bit` checks that no binary summary followed by a single price
function can work. The record already contains these three values.
The argument requires no extra register. It supplies no bound on the
rest of the memory, including storage for the journals.

The smallest equally spaced grid spanning [0,1] that meets all three
intervals gives the last column. The grid and score class are choices.
For the other edges use $d c-|d|b_h$ with blank price on a vacancy
opposite a double. Keep ballot ties. Freeze the choice before six
ordinary starts, 2010001 through 2010006. Predict appointments using
only measurements through the preceding close, then score every
next list, including unchanged lists.

| Executed law | Next lists | Three prices wrong | Constant 1/2 wrong |
|---|---:|---:|---:|
| Reply | 800 | 0 | 42 |
| Thread | 920 | 34 | 0 |

[Full results](reserve_results.json) · [Deliveries](reserve.npz) ·
[Receipts](reserve_receipts.json). On 2010003 both settle at the
first write. On 2010006 both next orders agree. On the other four
pairs the first differing transfers also predict each change of the
closing meter within $10^{-10}$. On 2010002, for example, write 2
gives −1 on 13–14 and +1 on 13–18, Reply minus Thread.

The [coefficient check](audit.json) allows $b_h=1/2+\beta h$ for
β between 0.45130 and 0.50362 on the new Reply records, rounded
outwards. Reversing the sign response on vacancies leaves no value.
Thread permits 0 up to an upper bound of 0.01156. These distinguish
the two algorithms. They leave multiple prices and supply no
empirical choice of law for our Universe.

## 2a · A controlled clock comparison

An incoming vacancy from 10 reaches 11 and meets the opposite charge.
On write 2, observer 11 reads its hand and resets it. On write 3 a
different vacancy comes from 12. The fresh hand passes from 11 to
12 on that same exchange. Depending on the preceding sign, 11 meets
16 and 10 before or after the exchange. That changes which rotations
travel with the fresh hand. The original phase affects the outcome
through a classical sign.

The [protocol](PLAN.md) and [forecasts](predictions.json) were fixed
at `e802fc2cc` after studying the [earlier comparison](../PREFIX_PLAN.md).
Each trial reuses the selected L0-1990003 opening. We supplied the
phase at 10, four offer contrasts and two exchanges of offers.
Only the measurement draws at 11 on 2, 12 on 3 and all active hands
on 12 are fresh. We compare the same preparation repeatedly.
Each origin counts π/(6 ln 3) per active write on its reference.

| Preparation | Forecast plus at 12 | Measured plus out of 96 |
|---|---:|---:|
| Signal, phase zero | 0.64556 | 63 |
| Signal, phase π | 0.18477 | 16 |
| Quiet, phase zero | 0.18326 | 12 |
| Quiet, phase π | 0.18326 | 24 |
| Clock | 0.78553 | 74 |

**Observer 12 alone.** Guess phase zero on plus and π on minus.
That gives 143 correct in 192 signal trials, a count difference of 47
against a required 24. Within each pair the other local active
readings at 12 agree. Imports can reveal additional information.
The forecast uses calibrated earlier reports delivered at seal.
Only the phase classifier uses a single local sign.

**A control needs caution.** Turning the two early pulses through
whole revolutions predicts equal rates. The quiet counts differ in
the opposite direction by 12. The retrospective two-sided Fisher
probability is 0.041. Keep this discrepancy. In the [matched
test](matched_results.json) the original common draws give plus
and minus for the two signal settings and minus for both quiet
settings on Reply. That paired check cannot establish population
equality.

**Can extra elapsed time explain the effect?** In signal0 after
plus at 11, the model predicts 0.91781 at 12. We see **55 of 62**.
Drop the two early rotations. Keep the same reset, crossing, link
and analyser. Allow arbitrary free duration before crossing. The
three frequency sectors contribute amplitudes of magnitudes below
0.1933, 0.2409 and 0.2691. Even perfect alignment gives a probability
below 0.495 by [the triangle inequality](Return.lean). The one-sided
binomial tail is $7.48\times10^{-11}$ or smaller. This rules out
that particular explanation by elapsed time. The spectral magnitudes
depend on the [calibrated link calculation](predict.py).

The separate clock setting favors one free turn over zero, two,
Loom's turn or lost relative phase, with log likelihood ratios
24.71, 39.72, 14.99 and 18.17 against a threshold of ln 400.
These are fixed alternatives on the same measured path. The experiment
does not resolve arbitrary clock rates or identify proper seconds.

## 2b · What comes back

Observer 11 closes vacant. Homes 12 and 16 close single, with a
change only at 12. Their outward meter difference at 11 is
$c_{16}-c_{12}=0.37814$. Because it is between 0 and 1/2, the
[priority rule](Return.lean) puts 16 before 12 on write 4 exactly
when 12 read plus. The return agrees in 480 of 480 cases. The
eligibility check uses the two partners' preceding contact words.
Their previous reports are also imported at write 4. This checks
agreement across two reference intervals at 11. It establishes
neither a faster signal nor a radar range.

**The cross-law draw match fails.** Under [Thread](../../unison_thread/README.md)
a transfer on 1–5 differs on 3. The read at 5 drops out and the
uniform used for 12 changes position. The same random stream gives
different draws there. The two laws cannot be compared as a paired
detector trial. Within Thread, switching the incoming phase gives
identical active histories after 2 for each pulse setting. The
[original receipts](matched_receipts.json) preserve all eight full
settlements. Only the input law and controlled preparation enter the
[driver](matched.py). It reports the failed match separately.

**The other hand.** The vacancy that started at 17 passes from 12
to 11 in the opposite direction. In all trials it reaches 7 for
its first read on write 12, with no like encounter. The
[conditional reader](carrier.py) follows its recorded path without
any hand answers. Against stopping turn 3, turn 4, both turns or
erasing relative phase it gives exploratory log likelihood ratios
9.89, 10.37, 65.57 and 47.97. The vacancy ends at an opposite
encounter. This supplies a moving clock comparison and leaves
persistence and physical mass open.

## What this decides for gravity

Every trial has identical edge gains, closing loads, loop readings
and closing meters through settlement. Eight distinct appointment
histories survive. An area or volume obtained from just those four
unchanged channels is blind to the phase mixture.

For a finite example, mix the signal rows equally and transfer
weight t from phase π to phase zero. For the recorded proportion
$p=79/192$ of plus at 12 the empirical binary entropy has slope
$(47/96)\log((1-p)/p)=0.17524$ nats. This is an [audit of the
finite sample](audit.json). Sampling affects the slope, as the
quiet control also shows. The [stationarity theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
excludes exact saturation for this empirical mixture, this entropy
and any area and volume blind to that change, if the variation is
admitted. [Jacobson’s equilibrium argument](https://arxiv.org/abs/1505.04753)
concerns variations of entanglement entropy on small geodesic balls.
Identifying the physical entropy, a proper volume and a separate
transverse area measurement remains open. A clock response alone
cannot close them.

## Reproduce the comparisons

[Full clock receipts](manifest.json) · [Delivered packets](delivered.npz)
· [Scores](results.json) · [Independent checks](test_crossing.py)

All 480 trials ran the actual repair until consent after 12 active
writes. Seven observers verified the same active reports in each
trial. The [driver](run.py) supplies draws, runs every forward pass on
the pinned Collider, repeats under a second legal order and checks
the commits. Equal deliveries share storage after verification.
The manifest lists all trials, including repeated outcomes.

From the repository root, the first command reads the archived
records. The last three require Node and the Collider checkout
containing the pinned revision. They verify every regenerated array.

~~~sh
python -m pytest -q model/candidate_laws/unison_reply
(cd Lean && lake env lean ../model/candidate_laws/unison_reply/crossing/Return.lean)
python -m model.candidate_laws.unison_reply.crossing.run ../large-defect-collider
python -m model.candidate_laws.unison_reply.crossing.matched ../large-defect-collider
python -m model.candidate_laws.unison_reply.crossing.reserve ../large-defect-collider
~~~
