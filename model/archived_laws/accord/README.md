# Accord

21 December 2026 · Experimental law · [Criteria](../REQUIREMENTS.md) · [Clock and gravity calculation](GRAVITY.md)

[Scorecard](SCORECARD.md) · [Shared history](HISTORY.md) · [Particle and field tests](openwave/README.md)

**What observer 0 can predict.** When a load changes, follow the memory
across that contact. On the next visit it helps predict whether the
new holder records a tick. On a complete 20-home run, this predicts
the shared answers better than leaving memory in place or resetting it.
For the 171 answers at 0 alone, resetting is slightly ahead.

**What remains open.** Only the loads settle. The final law has not
been found. The elementary clock response has the frequency dependence
required for one curved, static gravity calculation in a weak limit.
A second clock built from the same exchanges can shift the other way.
A local resonance still explains these readings. No spatial distance,
common gravitational slowing, expanding universe or particle follows.

## Rule and memory

[Executable rule](runner.py) · [Port directions](../common/cell.py) · [Instrument](memory.py)

At each end of an offered seam, ask one fresh exchange question.
A positive answer advances that home's tick even if the other end
waits. If both answer positively, balance the loads, giving an odd
unit to a uniformly random end. Exchange the complete updated
memories exactly when the loads change. Keep the updated memories
through every refusal. A home records both signs, both selected axes,
both local versions and tick counts, the addressed seam, and both
loads before and after.

Each memory has a central two-level hand C and four targets. For a
pair of hands the disagreement cost is $D=I-\mathrm{SWAP}$. The
stored cost is $H=\sum_i D_{Ci}$. Choose one of the twelve unit
port directions u uniformly, independently of the gateway address.
Take a fresh two-hand probe with one excitation, initialized in
$|\uparrow\downarrow\rangle$ along that axis. Its two alternatives
are the two positions of the excitation. Apply the finite unitary

$$
U_u=\exp\{-2\pi i[H+(I-X)+g(I-\sigma_C(u)Z)/2]\},
\qquad g=1/2.
$$

X exchanges the two alternatives, and Z distinguishes them. The
bridge is the same disagreement operator compressed **before**
evolution to conserve the probe charge. This restriction, the initial
hand, the pulse area and the strength are choices. Measure Y on the
probe. Store the exact conditional memory after the answer. The
program evaluates both Kraus operators for each direction. It samples
the joint probabilities by independent endpoint draws because the
preparation factors and successful contacts only permute the
conditioned memories. It never samples a fitted tick rate.

The finite quantum store is five hands per home and a fresh pair per
question. Reset, analysis and journal storage have no energy budget
in this proposal. The spin j of all four targets together is
conserved through a question. The cost can change. The two possible
costs are 1 and 4 at j=1, and 0 and 5 at j=2. A calibration uses the
cost of flipping C by π about one port, averaged over ports. Its mean
is $-4(H-2)/3$ in operator form, since the twelve axes have second
moment $I/3$. This comparison requires separate copies. It did not
supply an independent paid work measurement on this run.

## 1 · What settled

Use the registered L0 federation with 20 homes and 30 external seams.
Independently shuffle ten vacancies and ten doubles, and five copies
of each of the four uniform spin and cost preparations. The opening
labels are shared preparation records. Offer every external seam once
per shuffled sweep. A supplied test stops at the first sweep boundary
with all loads equal to one. A safety limit raises an error instead of
reporting a partial run as complete. Then read j and cost sharply and
flood the immutable journals by neighbour union to agreement.

In the [recorded run](observer0.json.gz) at seed 1990003, all homes
reached load one in 57 sweeps. Of 1,710 contacts, 1,292 had a wait,
10 balanced a vacancy and a double, and 122 accepted an odd total.
There were 69 load changes. All 20 journals reached 0 within five
delivery versions. Every final j matched the transferred preparation.
Leaving the memories at home would give ten wrong terminal labels.
The initial sectors are supplied and the rule swaps memories explicitly.
This checks transfer and retention. It does not establish free motion.

The [smallest numerical probabilities](emission.json) over all directions
and input rays exceed .31 for each sign. Given those positive bounds,
the unlimited process settles its loads almost surely. Pick a closest
vacancy and double. All intermediate homes on a shortest path are
single. Move the vacancy through them and repair the final pair, one
favourable contact per sweep with all others refused. Each such finite
sequence has a state-independent positive probability. Repeating
reduces the number of vacancies to zero. Further contacts would still
alter the memories. The simulation uses a global load test and a
prescribed delivery protocol. The proof assumes the sign bounds.
This is independent of the physical interpretation of a tick.

## 2a · Readings on actual records

[Replay](audit.py) · [Scores](audit.json) · [Reader without port directions](prices.py) · [Reduced scores](prices.json)

Reconstruct the next enabled contact by matching both local versions,
using the delivered records in two opposite priority orders. Predict
each answer from the declared opening and already read predecessors.
Recompute the gates independently from Pauli matrices by direct matrix
exponentiation. Withhold terminal measurements. The two orders give
identical scores. Changing the order of conflicting contacts would be
a different experiment.

The table gives log likelihood of the moving-memory predictions minus
that of each alternative in nats. Positive favours moving memory.
Each endpoint contributes once. The subset at 0 uses causal
predecessors delivered by peers, so this is a retrospective comparison
available to 0 after delivery.

| Answers | Ticks | Predicted sum | Fair independent signs | Leave memory at home | Reset transferred memory to its initial preparation before every question |
|---|---:|---:|---:|---:|---:|
| At 0 | 72 of 171 | 77.56 | +3.40 | +8.36 | −0.30 |
| All homes | 1,694 of 3,420 | 1,754.72 | +23.16 | +46.22 | +16.70 |

The full count falls 2.09 conditional fluctuation scales below the
prediction. The scale is the square root of the sum of conditional
Bernoulli variances. These are one stopped history and overlapping
comparisons. No independent replication or discovery threshold.

Ignoring port directions gives a simpler classical reader. For each j
keep just the probability of high cost. Apply the two-by-two matrix
for the sign actually seen and normalize. The probability of the next
positive sign varies linearly with expected cost. The delivered
comparison gives the following retrospective slopes per unit cost.

| Spin | Finite gate prediction | All homes, estimate ± fluctuation scale | Answers at 0 |
|---|---:|---:|---:|
| 1 | −.04624 | −.04262 ± .01200 | −.08766 ± .04264 |
| 2 | −.01158 | −.01937 ± .00485 | −.06605 ± .03453 |

The estimate regresses the answer minus the predicted midpoint on
the prior expected price minus its midpoint, through the origin.
The denominator is the observed sum of squared price deviations.
The priors and intercept come from the law. This checks prediction,
without independently measuring the energy at each offer. This
reader beats fair signs by 13.13 nats overall and 3.55 at 0. The
additional information in the axes helps overall and gives no
advantage at 0 alone. A larger classical memory remains a competitor.

## 2b · Agreement and geometry

The [direction test](axes.py) uses only previously received answers
on the same moving register. Starting at j=1, cost 1, after one
positive answer, a parallel direction gives the next mark with
probability .57960. A distinct nonopposite port gives .53650.
The cost distribution just before this test is identical. Discarding
older directions except the previous one loses 10.01 nats overall
against the full conditional predictions. These are [retrospective
checks](axes.json) on the same starts.

Inserting a fixed proper 120° turn of the carried chart at every
transfer costs 6.82 nats overall. By contrast an independent
constant proper turn of each register's **entire** direction
history preserves every prediction, checked within $4\times10^{-14}$
for the tested turns. This follows from isotropic opening, covariant
local coupling and pure permutation on transfer. The two ends
meet through scalar signs. No recorded comparison tests a relative
phase of two distinct memories.

Matched receipts give the local precedence relations and transfers
all readers can agree on. Sweep, delivery and pulse indices supply
no physical travel time. The [conditional gravity result](GRAVITY.md)
identifies the next tests. No OpenWave mark or change of reference.

## Reproduce

From the repository root with its Python dependencies installed, run

~~~sh
python -m model run accord --seed 1990003 --observer 0
python -m model.candidate_laws.accord.audit
python -m pytest -q model/candidate_laws/accord model/executable_model/test_experiment.py
~~~

The [archive](observer0.json.gz) is the complete CLI payload as compact
sorted JSON, gzip time zero. The audit pins its uncompressed digest,
recomputes both orders and regenerates the run from scratch. To
recompute the other calculations use the modules in order.

~~~sh
for f in encounter passive unit memory prices emission axes
do
  python -m model.candidate_laws.accord.$f || exit 1
done
(cd Lean && lake env lean ../model/candidate_laws/accord/Accord.lean)
~~~
