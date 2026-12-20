# Can home 12 answer from its own record?

**Yes, under local control.** Home 12 used its own second
commitment to answer home 1. The answer changed 1's third record
even with ordinary offers throughout the intervening network. The
initial panel found **no** paired returns. Repeating the experiment
from the opening with fresh noise after receipt gave **8 of 64**
returns on one prefix and **6 of 128** on its independent repeat.
A vacancy at 1 alone is an unreliable indication of a reply.

**Can one curved geometry explain the clock readings?** In a
separate experiment a [3+1D ball](BALL.md) fits the rotation
on three journeys by assigning different clock offsets to the
stations. A [fourth journey](LOOP.md) tests those offsets. The
trial fit predicts 0.0121 extra periods where the records allow
less than 0.0000046. The conflict depends on how the hand measures
proper time and where each journey begins and ends.

## 1 · Complete repairs

All six panels use the unchanged [Relay law](../law.py) on L0, with
1 vacant, 9 double and all others single. Each acquisition runs the
pinned Collider kernel to settlement, checks an opposite legal order,
audits the result and compares all twenty deliveries. The 1,372
settlements have 10,972 active writes and 27,440 delivery seals.
They share preparations and are not independent random spheres.

| Plan | Driver | Delivered histories | Receipts | Active writes |
|---|---|---:|---|---:|
| [Two switches](PLAN.md) | [Feedback](runs.py) | [512](local.npz) | [Seals](receipts.json) | 3,134 |
| [All received requests](RETURN_PLAN.md) | [Fresh noise](return_runs.py) | [384](return.npz) | [Seals](return_receipts.json) | 3,421 |
| [One repeat](REPEAT_PLAN.md) | [New noise](repeat.py) | [256](repeat.npz) | [Seals](repeat_receipts.json) | 2,437 |
| [Wait, 0 and 12](CLOCK_PLAN.md) | [Clock](clock_runs.py) | [132](clock.npz) | [Seals](clock_receipts.json) | 1,188 |
| [Visit 5](SECOND_ANGLE_PLAN.md) | [Second neighbour](second_angle.py) | [44](side.npz) | [Seals](side_receipts.json) | 396 |
| [Visit 5 from 0](LOOP_PLAN.md) | [Loop](loop_runs.py) | [44](loop.npz) | [Seals](loop_receipts.json) | 396 |

In the first three rows, homes 1 and 12 set only their own offer
errors on writes 1 to 3, to −12 input standard deviations except
for two possible releases.

* A enables +12 at 1 toward 0 on write 2.
* B enables +12 at 12 toward 11 on write 3 only if the last local
  code at 12 on write 2 already recorded a vacancy.

All peer draws, intermediate offers, priorities, closing errors and
detector draws use the ordinary process. The experimenter supplies
the preparation, switches and feedback circuit. [The journal
audit](JOURNAL.md) checks when its input existed. The last three
panels have stronger controls including routing and detector inputs.
They measure rotation separately from the reply counts.

## 2a · Can the receiver tell?

[Reader](read.py) · [Counts and intervals](read.json) ·
[Controls](test_read.py) · [Support proof](SUPPORT.md)

Read a vacancy from the outgoing load of the last local contact.
Score a missing write as zero. The controller at 12 reads on
write 2 and home 1 reads on write 3. Neither uses other observers'
records, trial labels, later imports, stopping time or a paired run.

Each of 64 streams has all four switch settings under each ballot.
Without A no request reaches 12. With A the results include early stops.

| Ballot | Requests | Positive at 1 with B off | Positive at 1 with B on | Paired changes at 1 |
|---|---:|---:|---:|---:|
| Fixed | 2 | 14 | 14 | 0 |
| Uniform | 1 | 24 | 24 | 0 |

Every positive here occurs without a request at 12. For each
ballot the exact 95% interval for the probability of a positive
paired change runs from 0 to 0.0561 rounded out. In the independent
Gaussian ensemble a [specific pair of paths](SUPPORT.md) proves a
strictly positive probability difference even for a uniform ballot.
The bound alone gives little prospect of a detection in 64 trials.

### Predict on new noise

Retain **all three** received prefixes. Generate every history from
its opening, replacing both noise streams after two writes. The
audit checks the prefixes, offer contrasts, local roots, visits and
feedback. No endpoint lost its intended comparison. No disabled
continuation produced a positive at either slot.

| Prefix | New pairs | Enabled after slot 2 | Enabled at close | Predicted mean at close |
|---|---:|---:|---:|---:|
| Fixed 11 | 64 | 0 | 0 | 0 |
| Random 38 | 64 | 0 | 0 | 0 |
| Fixed 38 | 64 | 8 | 8 | 3.75 |
| Fixed 38 repeat | 128 | 7 | 6 | 7.5 |

**Correction to the [plan](RETURN_PLAN.md).** On random 38 the
plan overstates the relative order of disjoint contacts. Follow
successive incident slots from 12–11 on write 3. Neither fixed 11
nor random 38 has a descendant touching 1. The [order check](test_read.py)
uses no common time for independent appointments. On fixed 38 the
descendants at 1 are 5–1 and then 1–2.

On fixed 38 write 2 ends with the vacancy at 12 and double at 8.
The [previous closes and signs](../../unison_reply/law.py) determine
the appointments. Given successful actuators, a return through
11, 10, 15 and 5 requires the higher offers to be 11 over 10,
10 over 15, 15 over 5 and 19 over 5. The last holds the vacancy
at 5 until it enters 1. To meet it on the final slot the double
must travel from 8 through 3 to 2, holding against 4 and 9. That
takes 3 over 8, 3 over 4, 2 over 3 and 2 over 9. Each comparison
has a common electric mean and independent symmetric errors. The
intermediate probability is $1/16$ and the final one $15/256$
up to the [actuator tail](SUPPORT.md). All individual predictions
agreed.

Eight replies in the first batch is high against that forecast.
The exact two-sided binomial probability by probability ordering
is 0.03294 rounded up. The [fixed repeat](REPEAT_PLAN.md) gives
0.708 rounded, with a 95% equal-tailed interval of 0.0173 to
0.0993 rounded out. Keep the tension in the first batch. Neither
estimates the rate of replies on an unselected start.

In repeat 71, 12 recorded (28,10,10) and 1 recorded (40,28,10).
In repeat 179, 1 instead recorded (40,28,22). Code 22 records
a vacancy meeting a double and both becoming single. Exactly one
of seven intermediate successes disappeared as predicted.

## 2b · Which events share a causal history?

Twenty receivers agree within each run. The matched controls and
contact words establish a response. In positive cases the outward
route is 1 → 0 → 4 → 7 → 17 → 12 and the return is 12 → 11 → 10 → 15 → 5 → 1.
The controller acts before import of the distant version. Each home
counts its own active records with reference interval $\pi/(6\ln 3)$.
Home 1 needs no offset to 12 to count two intervals between its
first and third closes.

If launch occurs locally after the first close, 12 answers locally
on receipt and the two intervals give two wall periods, this
reproduces the [timing conflict](../watch/ROUND.md) without routing
the middle offers. The old electric range calibration requires over
2.7753 periods even with common detector latency. Route-dependent
delay, different localization or a different clock remain possible.
The record count alone supplies no physical speed.

## Reproduce

From the repository root with model dependencies installed, run

~~~sh
python -m model.candidate_laws.unison_relay.local_reply.read
python -m model.candidate_laws.unison_relay.local_reply.clock
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/local_reply
~~~

To regenerate use a disposable checkout. Run the six driver modules
in table order with the local Large Defect Collider repository path
as the only argument to each. They replace the archives. Receipts
bind drivers and plans. Use [clock.py](clock.py) for angle readings.
The frozen second neighbour driver's auxiliary bracket function
aliases its parent receipt path too early. The reader verifies the
original parent and separate deliveries before selecting the route.
The acquisitions and receipts are unchanged.

From the Lean directory use Lake to check [Support.lean](Support.lean),
[Chord.lean](Chord.lean) and [Offset.lean](Offset.lean) individually.
They verify stated
inequalities. The full simulation and the physical interpretations
remain outside those files.
