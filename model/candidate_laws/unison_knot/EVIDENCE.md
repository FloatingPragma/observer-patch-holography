# What the Knot records establish

The [law](law.py) ran on complete level-zero spheres with 20 homes.
Observer 0 receives the comparisons, meter readings, analyser rays
and signs of all homes after settlement. Each home has its own
ordered comparisons. The preparation and random streams belong
to the experimenter. A reader can score the delivered signs
without knowing those streams.

## 1 · Preparation and custody

| Series | Full settlements | Active writes | Data |
|---|---:|---:|---|
| Ordinary openings and two-detector comparisons | 2,464 | 4,979 | [Deliveries](deliveries.npz) · [Receipts](receipts.json.gz) |
| Three currents and clock probes | 1,200 | 2,400 | [Deliveries](cross.npz) · [Receipts](cross_receipts.json.gz) |
| Paired reversal at 8 | 768 | 1,536 | [Deliveries](payment.npz) · [Receipts](payment_receipts.json.gz) |

This counts each planned run once. It includes 256 controls with
the joint sign removed. Every active write uses the pinned Collider
repair kernel. Each run starts at initialization, reaches consent,
replays a second legal service order and checks the complete
delivery at every home. All 88,640 seals verified. These comparisons
test two orders on these inputs. A general confluence theorem
for the whole measurement protocol would be stronger.

The [ordinary series](read.json) contains 32 consecutive starts,
including three with consent at opening. All other trials use
the route chosen from 384 earlier Relay starts in the
[survival search](SURVIVAL.md). This is deliberate selection
on the earlier archive. It gives no frequency estimate for a
random Knot sphere. The earlier archive calibrates settings.
It supplies no Knot outcomes. The active clock interval is
$\pi/(6\ln3)$ per origin write. Delivery and seal have their own
records.

[Memory](memory.py) keeps the two transported block columns per
hand. A binary edge records an odd number of joint signs between
two labels. A sharp read records the plus ray or its orthogonal
complement as an effect on these columns. The sampler contracts
the earlier effects in that component to compute each conditional
probability. It resets the read hand. The representation uses
block preservation, including during the clock turn. A reset
hand rides a single load, which stays single along its exchanges.
It cannot enter an equal-defect encounter. The contraction can
grow exponentially with component size. This experiment gives
no large-sphere memory bound.

## Two detectors

**2a · At 12 and 3.** The [plan](PLAN.md) fixes two paths,
6→16→11→12 and 15→5→1→2→3. Both meet before moving and
give their first active signs at write two. With the ordinary
instruments 128 repeats gave counts 10, 21, 16 and 81 for
++, +−, −+ and −−. The [forecast](predict.py) gave probabilities
0.05576, 0.18986, 0.12767 and 0.62671. The log likelihood
advantage in nats is 44.65 over separate pure hands and just
1.09 over independently dephased blocks. These ordinary readings
are weak evidence for coherence against the latter alternative.

**2b · Comparing the signs.** The second series supplies
phase-sensitive local instruments in two calibrated frames.
Their settings use independent pseudorandom streams after
transport. The [six-axis inequality](../unison_relay/bell/README.md)
scores $A B (I+3S)_{ij}$ where $S$ is the sign of each off-diagonal
port inner product and has zero diagonal. For independent uniform
settings and local responses to shared preparation, its expectation
is at most one. Keep all outcomes.

| Series | Trials | Score ± standard error | Expected at actual settings | Unequal signs on equal settings |
|---|---:|---:|---:|---:|
| Knot | 2,048 | 1.37891 ± 0.05299 | 1.28392 | 0/346 |
| Joint sign removed | 256 | −0.12500 ± 0.17096 | −0.09451 | 24/49 |

The one-sided Hoeffding bound under the specified local null is
$8.05\times10^{-8}$. The ideal Knot score for uniform settings is
1.28470. The observed score is a sample mean. The exact zeros at
matching settings make the 24 control disagreements impossible
under the ideal paired prediction. A finite log ratio there
would depend on roundoff.

**The simulator supplies joint Born sampling.** It samples 3
first and conditions the sign at 12 on that reading and analyser.
The two local effects commute and the joint distribution is
unchanged on sampling in reverse. With uniforms fixed by site,
reversing this draw order changes 752 of the 2,048 individual
pairs. The [sampler check](test_knot.py) distinguishes this
from changing the legal order of repairs. There is no demonstration
of spacelike separation, independent physical setting generators
or a derivation of the joint rule from local repair.

The [turn comparison](CLOCK_PLAN.md) uses the same measured settings.
Removing the second turn on the path from 6 or 15 loses 474.15
or 431.49 nats respectively. Omitting the first loop force loses
13.96. Each exceeds the planned $\ln400$ threshold. Omitting
the first current loses **zero**. Both links crossed in the
second write had zero first gain. The next experiment changes
this condition.

## Work and phase

**2a · An earlier gain at 2 predicts the later signs.** The
[three-source plan](CROSS_PLAN.md) changes the first gain $q$ at
2 on 2–3, holding all appointments and all other gains fixed.
The opening loads at 2 and 3 reveal the setting. The instrument
uses the same rays regardless of it. A full turn on one initial
offer and a common early closing bias keep the path fixed.
The first closing meter is excluded. The measurement uses the
mean $m$ of the two **second** opening offers. Their common
noise is refreshed independently of the difference that sets
the turn. The second gain is +1 throughout.

With 384 trials per setting, define $W=m/6+1/12$ by the
[calibrated action](../unison_loom/ACTION.md#work-and-stability)
applying the unit impulse before the loop force. Signs $A,B$
are measured at 12 and 3. The [reader](cross_read.py) checks
both endpoint words, both paths and every instrument.

| First gain | Mean work ± 0.01473 | Prediction | Mean AB ± standard error | Prediction |
|---|---:|---:|---:|---:|
| −1 | −0.15518 | −0.16199 | 0.19792 ± 0.05009 | 0.19390 |
| 0 | 0.02414 | 0.00468 | 0.08854 ± 0.05090 | 0 |
| +1 | 0.17646 | 0.17134 | −0.15104 ± 0.05051 | −0.19390 |

The half difference $b$ in work between positive and negative
current was $0.16582\pm0.01042$, with three-error band
[0.13457, 0.19707]. The predicted value is $1/6$.
The central generator and the step of one third give the two
column phases $q/9$ and $-q/6$ at 3. Using the calibrated
instrument and substituting the measured work contrast therefore
predicts $\sin(5b/3)/\sqrt2=0.19294$ for the mean of $-qAB$
on charged trials. The band maps to [0.15727, 0.22810].
The [recorded result](cross_read.json) is $0.17448\pm0.03557$.
The one-sided bound against nonpositive mean is $8.38\times10^{-6}$.

The transfer and the phase thus share a measurable scale under
the given charge and action normalization. A single setting per
site here also admits classical source-dependent correlations.
The field work convention leaves its [payment](PAYMENT.md) open.

## Clock

**2b · The marginal sign at 3.** The observer can count plus
signs without asking for A. For this instrument the central link
phase cancels. A shift $\delta$ of the second triplet turn
predicts $3/8-\sqrt{w(1-w)}\sin(\delta)/4$ with $w=0.41278526$
from the earlier calibration. Ordinary plus frequencies were
0.35677, 0.40885 and 0.36979 in order of increasing gain.

For a sharper instrument check the laboratory controls the
detector uniform in 16 further settlements per gain. It holds
the other draws fixed and halves the interval compatible with
each returned sign. This requires control of simulation inputs
unavailable to a passive observer. Each closed bracket is
[0.37498474, 0.37500000] rounded out. Exact equality at one probe
can be sensitive to floating point. The nominal value 0.375
is inside. Suppressing the second turn predicts 0.43654.

On the rate branch [0,2] times nominal, allow an additive
$10^{-9}$ per probability. The observed rate lies in
[0.99999998, 1.00023679] for every gain. The mean of the two
charged rates minus neutral lies within ±0.000237. An allowance
of 0.001 widens the latter interval to ±0.03128. These are bounds
on turn per write under the stated calibration. Proper time,
gravitational redshift and a changing separation require
additional comparisons.

## Reproduction

From the repository root, run the following modules with
**python -B -m model.candidate_laws.unison_knot.** followed
immediately by the module name.

| Module | Input or output |
|---|---|
| [read](read.py) | Two-detector results and clock alternatives |
| [cross_read](cross_read.py) | Work, correlation and rate bounds |
| [payment](payment.py) | Observer 9 and the paired reversal |
| [runs](runs.py) | Acquire the first series with the Collider checkout path as argument |
| [cross](cross.py) | Acquire the three currents with that path, then repeat with the additional argument **--reverse** for the reversal series |

The acquisition drivers check existing records on a repeat.
The [tests](test_knot.py) also compare four-hand effects against
direct evolution, check the opposite traveller and reject a changed
analyser. Run from the root with the repository dependencies.

~~~sh
python -B -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_knot
cd Lean
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_knot/Survival.lean
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_knot/Payment.lean
~~~
