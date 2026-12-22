# Predicting the signed clock from two reserve measurements

Observers 0 and 6 recover **two units of work per opposite pair**.
A separate neutral preparation gives a logarithmic ready response of
**1/16 per work unit**. With Duet’s declared conversion, the product of
that slope and half the release predicts **1/16 radian per ready tick**
for the [clock at 6](CYCLE.md). Neither estimate uses an observed phase
advance. The same work can also be recorded without a beat.

[Executable](pair_energy.py) · [Receipt](pair_energy.json) ·
[Law](../candidate.py). Run from reverse-engineering-reality with

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.pair_energy
~~~

## 1 · Weigh the fresh seam separately

Write \(s=a-1\) for the load deviation, positive for a double and
negative for a vacancy. Start on the complete L0 sphere with blank
seams, singles and reserve \(Q=3\) except where specified. Match the
first question of both 0 and 6 to a common load comparison, both
ready. Compare these openings for each sign \(s=\pm1\).

- Quiet leaves both homes single.
- Odd places \(s\) at 0 and \(-s\) at 13. Keep the setting moving
  \(s\) to 6, setting 0 for a double and 1 for a vacancy.
- Strict places \(s\) at 0 and \(-s\) at 6. Both settings give the
  same work readings.

These are conditional records of positive probability in the free
lottery. All hands start in \(e_4\). Repeat the equal opening with
\(e_0\) at 0 as in the clock experiment. The reserves agree exactly.
The comparison fixes the ledger before asking any work or phase
question. The code follows one positive detector branch to check the
later payments. No frequency is inferred from branch selection.

| Initial \(2Q\) at 0, 6 | Quiet | Odd | Strict |
|---|---|---|---|
| 7, 7 | 7, 7 | 6, 6 | 8, 8 |
| 7, 9 | 7, 9 | 8, 6 | 10, 8 |

The entries are **half units**. Both active contacts leave the same
seam reading \(-s\). The odd move preserves the sign and costs one
unit in total. Reversing it refunds one and restores the load, seam
and reserve records. The ticks and hand history remain. Strict adds
one reserve unit while paying that same seam cost, giving a release
of \(1-(-1)=2\).

### How much did each sign release?

A moving load carries its reserve to the opposite endpoint. The
unequal opening tests this convention. At strict contact the raw
changes at 0 and 6 are \(+1.5,-0.5\) units. Subtract the odd output
at each destination to remove carriage and the common seam debit.
Both differences are one. Under the [declared accounting](../SPEC.md)
each origin therefore contributes one unit.

The total alone permits \(m_+=1+c,\ m_-=1-c\). For the equal opening
with the double at 0, \(c=1/2\) would leave \((7,9)\) in half units.
A compensating half sent from 6 to 0 would hide the asymmetry. The
contact rule has no such extra transfer. Doubling both load costs
would give \((10,10)\), leaving the odd cost unchanged. These are
alternative bills on the same accepted contact. The quadratic load
price and equal seam split are inputs to Duet.

## 2a and 2b · Can the two homes pay the difference to other observers?

For the equal opening match two subsequent both-ready reserve offers
from 0 to 1 and two from 6 to 16. These are ticks 2 and 3 at each
donor and the first two ticks at its receiver. Keep empty answers.
Each receiver starts at the floor and records **zero halves after
odd, one after quiet and two after strict**. For odd the reverse
comparison follows those empty offers. The two pairs can compare
payments by matching their common questions. No common duration,
range or spacetime is inferred.

### Calibrate with singles only

Start 0 and 6 at \(2Q=(6,8)\). Match zero, one or two both-ready
reserve transfers from 6 to 0, then ask a common load question.
Average the two settings and retain all four readiness outcomes.
The table gives 0’s marginal ready probability on that next question,
computed by the native instrument.

| Sharp hands | \(Q_0=3\) | \(3.5\) | \(4\) |
|---|---:|---:|---:|
| \(e_0\) | .82902912 | .80352257 | .77880078 |
| \(e_4\) | .97640983 | .94636886 | .91725215 |

Both give \(\hat\beta=\log[p(3)/p(4)]=0.0625\) and predict the
middle reading by \(p(3.5)^2=p(3)p(4)\). Home 6 reads the reversed
sequence. Joint success alone gives zero slope. The log **odds**
shifts are .32007 and 1.31747. These are conditional probabilities
checked to \(10^{-12}\), with no sampling uncertainty.

## What the prediction tests

Duet assigns a ready amplitude \(\sqrt p\,e^{i\beta(Q-g)}\) at hand
score \(g\). If the participating score gap equals the measured unit
per sign, the higher score gains relative phase
\(-\hat\beta E_{\rm pair}/2=-1/16\) per ready tick. The rate and
release come from separate records. The choice of a unit gap and the
conversion from price slope to phase are supplied. The
[transport comparison](TRANSPORT_CLOCK.md) resolves the signed turn.
The [free clock](CYCLE.md) tests its cosine on the matched opening.

An upper-doublet sender \(e_4\) pays the same bill. Its carried
doublet has only one score, so readiness produces no relative beat.
Even dropping the phase from the ready amplitude would preserve both
calibrations. The neutral probes are sharp, and changing phase leaves
the conditional integer payments unchanged.

The [rest energy question](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
and [internal clock theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
still require identification of the mass and frame. [P4](../../../candidate_laws/REQUIREMENTS.md#ports-current-and-matter)
and [E1–E2](../../../candidate_laws/REQUIREMENTS.md#energy-and-entropy)
also require recoil, physical clock and speed calibration, and an
apparatus account. Spendable contact work alone cannot establish the
rest energy of the free sign.
