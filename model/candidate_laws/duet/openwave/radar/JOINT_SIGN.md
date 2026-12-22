# Two detectors that give the same separate answers

**On the balanced preparation, each terminal detector reports tag 4
with probability .514487 under both models.** They disagree with
probability .731454 on Duet and .271416 with a common response.
This comparison tests the relative sign on a specified sequence.
The [free comparison](CONJUGATES.md) uses no booked routes.

[Native calculation](joint_sign.py) · [Incident turns](INCIDENCES.md)
· [Detector calibration](../frames/FREE.md)

## 2a · Carry both responses to one meeting

On blank L0 give every home reserve 8.5 and upper hand $e_4$.
Open a double at 6 and vacancy at 2, then reverse on a second
copy. All other homes start single. Balance the two openings.
Use the following ordered opportunities for each traveller.

| Action | Traveller from 6 | Traveller from 2 | Calibrated type |
|---|---|---|---|
| Move once | 6 to 0 | 2 to 1 | C |
| Hold six times | 0 with 4 | 1 with 5 | B |
| Hold twice | 0 with 6 | 1 with 2 | C |
| Hold once | 0 with 4 | 1 with 5 | B |
| Cancel | 0 with 1 | Same meeting | A |

Choose the settings for the prescribed moves and holds. Choose the
last setting by a fair coin. Count each holder's ready replies,
including those when its partner waits. Retry through joint approval
and keep every answer. Transfer the count to the next holder at the
shared move. Each list includes eleven approved events through the
meeting. Home 1 reads the sign carried to 0 and home 0 reads the
sign carried to 1. Each reports whether its phase answer was 4.

## 1 · Why these are unconditional detector probabilities for the schedule

Both motions take the two participants from reserve 8.5 to 8.
Holds preserve the price. The final blank contact cancels the
two signs at reserve 8 each. All loads finish single and the faces
are stable. All retries have a uniformly positive approval chance
at these bounded prices. Along either journey the sign remains
in the upper doublet. Readiness, waiting and the link thus act by
scalars on its polarization. A new single left behind may later
answer differently. Its next contact with the sign is a hold.
No branch on that single changes the carried polarization or the
planned turn on approval. The reader uses one positive history
for the first ten steps and sums all 225 approved work and phase
branches for each final setting. The executable checks both
marginals, the price ledger and face stability.

For the control keep the loads, exchanges, prices, retries,
readouts and strict turn rule. Change the approved odd turn on
the carried hand alone. Use response $s$ for a hold and $-s$
for a move. In Duet $s=+1$ on the double and $-1$ on the vacancy.
The common control uses one response on both, either positive
or negative with equal weights. The program also checks both
controls on each opening separately. This comparison supplies
the openings, approved route, shared calibration and analyser.

## 2b · Which alternatives survive comparison?

Combine the two home records. These are probabilities calculated
on the law, with agreement between the native calculation and
the independent four-table prediction within $3\,10^{-10}$.

| Response | Neither 4 | Only at 0 | Only at 1 | Both 4 |
|---|---:|---:|---:|---:|
| Opposite, balanced | .119786 | .365727 | .365727 | .148760 |
| Common, balanced | .349805 | .135708 | .135708 | .378779 |

Write $a=.2627850$, $b=.2800461$ for the two common disagreement
rates and $c=.7314537$ for either opposite assignment. Even two
independent persistent choices with the same unknown bias $r$ have

$$
D=r^2 a+(1-r)^2 b+2r(1-r)c \le .501516 .
$$

The quadratic peaks at $r=(c-b)/(2c-a-b)$. Any mixture over the
bias obeys the same bound. More generally if $w$ is the fraction
of opposite assignments, $D\le wc+(1-w)\max(a,b)$. A reading within
.01 of $c$ would require $w>.9778$ under these four response laws.
Choosing a fresh fair turn independently at every odd approval
instead gives .363855.

This identifies a relative turn response. Different fixed senses
assigned to the two routes could imitate it. Neither the joint
comparison nor the disappearance of the two load signs supplies a
radiation spectrum, a charge unit or an identification as an
electron and positron.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.joint_sign
~~~
