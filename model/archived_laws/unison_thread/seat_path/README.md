# A forecast through the whole next write

**Receiver 0 can distinguish joint from additive steering
at the next close on each of two 1,280-home spheres.** The
smaller spheres leave this comparison unresolved. Keeping the
last certified home after several transfers recovers much of
the distinction that [retention at the first peer](../seat_wave/STAY.md)
loses. The test concerns a signed deviation during Thread
repair. The final repair law remains open.

[Plan](PLAN.md) · [Results](results.json) · [Reader](endpoints.py)
· [Independent calculations](test_endpoints.py)

The [two-interval test](RETURN.md) uses the preceding home as
a target. A fitted preference against returning there gives
no decisive improvement on later records.

## 1 · Which load reaches which close?

For example, receiver 0 on L3-1963001 reads a double at home
679 at close 9. On write 10 the paired records show it going
to 677, 698, 701, 693, 682 and finally 683. In another trial,
from 132 at close 6, a double goes to 176 and then 152.
The next contact admits another possible source from the
earlier readings. Stop before using that contact. Score this
as a separate outcome, called censored, even when the actual
contact could have settled the question.

Use every [eligible launch](../first_move/README.md) on the
five previous ordinary Thread histories. These measurements
come from complete settlements with agreement of both service
orders and of receivers 0 and 319 at level 2 or 0 and 1279 at
level 3. The two [portable archives](../seat_wave/REPLAY.md)
contain extracts of these deliveries. Each origin compares two
successive closes on its own modular reference, an interval
of $\pi/(6\ln3)$. Receiver 0 makes the comparison at seal.
A sequence of contacts within one write supplies no finer
time calibration.

| Start | Last launch close | Trials | Censored | No move | Ends at neighbour | Ends farther away | Certified paths with ≥2 moves |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1962001 | 63 | 171 | 11 | 19 | 81 | 60 | 60 |
| 1962002 | 77 | 218 | 20 | 29 | 91 | 78 | 79 |
| 1962003 | 70 | 186 | 18 | 18 | 91 | 59 | 59 |
| 1963001 | 65 | 631 | 60 | 72 | 295 | 204 | 204 |
| 1973001 | 63 | 602 | 55 | 74 | 298 | 175 | 176 |

Farther means beyond the three adjacent homes. No certified
path returns to its origin after a move in these records.
The prediction allows returns.

## 2a · A blind forecast from the shared reports

Re-use the [signed electric predictions](../seat_wave/LAUNCH.md)
of the earlier comparisons, including the numerical stops.
Withhold closing meters, all subsequent appointments and the
fresh comparisons. At the launch home A with sign q, the three
priorities are q times the outward closing readings minus 1/2.
Contacts joining initial singles all have priority zero and
follow ballot order. Thus each of six orders gives four
possible splits around these tied contacts.

**Isolation.** Mark each initial single by its initially
non-single neighbours. Before the tied contacts a deviation
can enter a single only from one of these neighbours. Merge
marks to both outputs at each tied single contact. This is a
conservative list of possible origins. If a tracked deviation
is about to enter a contact whose union contains another
origin, censor it before using either outcome. Otherwise it
faces a single, since its own origin supplies only one
deviation. The eligibility test requires A's three neighbours
to have only A in their final sets. Their later contacts with
A are safe. A foreign non-single cannot reach any exclusive
site by a negative priority edge because its initial mark
would be there. Distinct eligible tracks never use the same
offer to decide a movement. A shared uncertain contact reads
no offer.

**Movement.** Give A probability one. In each order, process
the positive contacts of A, the tied single contacts, then
its negative contacts. A safe contact puts the average of
its two incoming probabilities on each end, by fair fresh
offers. A contested one transfers both probabilities to the
censored outcome. The [mean load argument](../../unison_spindle/free_signal/METHOD.md)
applies to these tagged probabilities because the moving
identity is exclusive up to this stopping rule.

**Order.** Assume independent Gaussian closing errors of
variance three. For each descending order $(i,j,k)$ integrate
over the middle signed reading z. If z is below 1/2, k lies
below z while i can lie between z and 1/2 or above 1/2.
If z is above 1/2, i lies above z while k can lie below 1/2
or between 1/2 and z. Multiply the two corresponding Gaussian
probabilities by the density at z. These 24 weights average
the destination predictions. A second integral reproduces
the weights to $10^{-11}$. Enumerating all deciding fair
branches gives exactly the same conditional predictions.
An independent check reads the route from the other ends of
the contacts in their measured order.

## 2b · What can the receivers distinguish?

For each origin add the natural log of joint probability over
the rival probability for the recorded endpoint or censoring.
The rivals use additive electric means, the equally weighted
mixture of the two signs at the same field, or the joint
field with threshold zero. Each predicts the same type of
reading. Neither the rival calculations nor the probability
branches count as simulations.

| Start | Against addition | Against sign average | Against zero threshold | Against addition given certification |
|---|---:|---:|---:|---:|
| 1962001 | 7.55 | 2.58 | 1.61 | 6.64 |
| 1962002 | 5.51 | 9.36 | −0.15 | 4.72 |
| 1962003 | 7.25 | 2.87 | 2.25 | 6.46 |
| 1963001 | 33.20 | 20.15 | 6.17 | 31.30 |
| 1973001 | 12.11 | 15.25 | 11.84 | 13.36 |

Use the original $\log(3000)=8.0064$ as a descriptive
threshold on each history separately. This is retrospective.
The last column is a follow-up. Split the log ratio into
the score for the binary certification event and the score
for the actual endpoint conditional on certification under
each prediction. On both larger histories the destinations
carry the distinction. The readout supplies no physical
distance, inertial mass or gravitational acceleration.

## Replay

Run in the [Thread environment](../REPLAY.md) from the repository
root. The reader checks the two archive digests. The
[full regeneration](../seat_wave/REPLAY.md#first-departures)
checks the complete settlements behind the extracts.

~~~sh
p=model.candidate_laws.unison_thread.seat_path
d=model/candidate_laws/unison_thread/seat_path
python -m "$p.endpoints" | cmp - "$d/results.json"
python -m pytest -q "$d"
~~~
