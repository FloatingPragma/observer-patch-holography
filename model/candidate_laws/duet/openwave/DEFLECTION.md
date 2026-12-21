# Can one moving sign steer another?

## Prediction before the branch calculation

Place the source sign $s$ at 0, the probe sign $t$ at 4. Use blank
edges on L0, all other loads single and every hand $e_4$. The source
route is 0–1–2–3–8. It does not touch the probe or either probe edge.
On the first face comparison of 0–1–2–3–4, a release pays 1. It should
write opposite readings on the two edges incident to 4. Predict these
from the source before reading any subsequent probe outcome.

Use the incoming reserve $q$ at each of 0, 3 and 4 immediately after
this comparison. At $q=3$ the prediction is a possible step to 0 for
like signs and to 3 for unlike signs. The other direction is forbidden.
Compare to a face wait at 1, a source already at 8 and an absent
source. Check the same rule at $q=3.5$ and $q=4.5$. At the highest
price both directions should be equally available while the work and
next clock answers still distinguish them.

Count a hit when 4's next question and the target's next question
are the same accepted moving offer. Keep all other cases as misses,
including a wait, a hold, different next questions and insufficient
reserve. On a hit use the new holder's very next ready bit for the
independent price test. Sum its unused work and phase branches.

## 2a · Recorded response

**Both reversals work.** At low reserve the successful face repair
permits exactly one of the two tested directions. If 1 waits during the
face comparison, the directional difference vanishes. Observer 4 can
observe this effect without receiving a payment at the face and without
an earlier load comparison with the travelling source.

[Native calculation](deflection.py) · [Receipt](deflection.json).
Run `python -m model.candidate_laws.duet.openwave.deflection`.
The results are conditional probabilities on the full 20-home law.
The signs label a vacancy and a double by $a-1$. Distances count
contacts to the source's last reported home, 8. From 4 the distance
is two, from 0 three and from 3 one.

| Local reserve | Hit toward 0, like | Hit toward 3, like | Hit toward 0, unlike | Hit toward 3, unlike | Either individual hit, no release |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | .049576 | 0 | 0 | .049576 | 0 |
| 3.5 | .046572 | 0 | 0 | .046572 | .046572 |
| 4.5 | .041100 | .041100 | .041100 | .041100 | .041100 |

On the last line, the moves differ in work even though the hit
probabilities agree. On a hit the new holder's next ready probability
is **.861679** after receiving work, **.976410** after paying three
units across both ends and **.917252** on an unwritten edge.
This test uses neither a phase reply from the probe nor a price fitted
to its later motion.

## 1 · Preparation and the intervening face

In homes 0, 1, 2, 3 and 8 set opening reserves
$(5,q+1/2,3.5,3.5,q+1/2)$. Give 4 reserve $q$, the rest 3. Match four
accepted source exchanges along the stated route. At each departure
retain work answer 3 and phase answer 4 on the new single. The source
keeps its doublet. Each step costs one unit divided between the
participants. On the next matched question of the five face homes use
the ordinary payee setting selecting 1. Contrast everyone ready with
a wait by 1 alone. The ticks at 0, 3 and 4 are $(2,3,1)$ on both
records. The prices, loads and incoming hands at these three homes
also agree. Compare two separate controls with the source present
from the start at 8 or absent. There are no earlier source moves.
Start 0, 3 and 4 at $q$, all others at 3 and match the same first
face success. Its contrast is then zero. These last controls match
the probe conditions, without matching the full opening budget.

Immediately before the active face the signed records in increasing
address order on 0–1, 1–2 and 2–3 are all $-s$. Those on 0–4 and
3–4 are zero. A face contrast of magnitude three frees one unit,
all paid to 1, and changes the last two records to $(-s,s)$. The
update has zero divergence. Thus the same load readings on the
whole face allow two different results at the probe.

A probe move from 4 to either target gains $t$ at the lower address.
Its total work cost on the two new edges is

$$
 C_0=1-2st,\qquad C_3=1+2st.
$$

A wait or blank control instead gives $C=1$ on both. The moving
and holding settings must both clear the floor. This requires
$C\le2q-6$. A negative cost is a refund. At $q=3$ the exclusion
of the other direction holds even without fixing the next question
at the peer. No change of its budget can fund the probe's own share
before 4 has another question, and no repair can change an incident
edge without 4. This observation concerns a displacement to a single.
Cancellation on contact with a different sign is a distinct answer.

## 2b · Probability and timing

Match the listed initial questions at each participating home through
its last required action. Consecutive events have a common participant.
During the four source steps the proposal probability of touching a
home with pending questions is $107/240$, then $3/8$ on the face step.
Divide each setting probability by that weight and multiply by the
detector probabilities. The tagged successful histories have probability
$4.397,3.761,2.752$ times $10^{-10}$ per opening respectively. This
is a rare branch calculation. In the floor comparison the signed hit
difference including all unmatched openings as zeros is only
$\pm2.18\,10^{-11}$. The record contains each selection weight.

For a specified target the chance that the next proposal touching
either endpoint is the moving setting is $(0.65/60)/(5/24)=13/250$.
The two hits are mutually exclusive. Put
$d(x)=\exp[(\gamma-x)/16]$. The probability of a hit is
$(13/250)d(q)^2$ times the affordability indicator. Both detector
outcomes on the single are summed over their full joint distribution.
The probe obtains reserve $q-C/2$ and carries the unmeasured doublet.
Its next tick therefore has conditional probability $d(q-C/2)$.
The matched records require no simultaneous distant location for the
source and no observer-independent time.

## Implication for X2, E4 and OW-20

One source current changes another sign's free motion through a
face update. This is a signed response to deposited work. The
[route control](EQUAL_RANGE.md) changes the preferred direction at
equal contact separation. A coupling to the phase on the moving hand
is unnecessary for the effect, as the [phase controls](BACKREACTION.md)
show. A radial electric force needs calibrated ranges, momentum and
a charge standard. None follows from the sign test alone.
