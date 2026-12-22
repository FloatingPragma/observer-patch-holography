# A later exit distinguishes two trails with the same stored work

**After its 32nd ready answer, home 18 can see a sign leave for
8 in one preparation and cannot see it leave for 8 in the other.**
The permitted exit changes to 9. The two preparations agree on all
twenty prices, loads and tick counts and on the square of every
edge reading. Earlier directions remain in the observers' records.

[Calculation](ring_gate.py) · [Receipt](ring_gate.json) ·
[Closed trails](COPY_WORK.md) · [Two gates](SPLIT.md).
The [stationary single](QUIET_PROBE.md) also responds on a hold.
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.ring_gate
~~~

## 2b · Match two preparations

Start the two doubles of the [work comparison](COPY_WORK.md) at
0 and 13 with $Q=19$, blank edges, $e_3$ on the doubles and $e_4$
on all singles. Repeat with two vacancies. Compare two directions
of the same circuit by the sign at 0. It enters through 6, goes
around the ten edges, then returns through 6 to 0. Call the
direction through 9, 18, 8 forward. The reverse goes through
8, 18, 9. The other sign has yet to move on this cut.

Follow the local question lists [by their common contacts](HISTORIES.md).
Keep each listed move with both ready, work reply 3 and phase
reply 4 on the receiving single. One correction matters. The
last neighbour on the circuit before returning to 6 has paid
twice. Thus one of 15 and 16 has reserve 18 and the other has
18.5. Match reserve offers from 6 to 15 then 16. In each
preparation 6 pays a half to the lower one and waits on the
other offer. Both receivers are ready on their respective offers.
Now 6, 15 and 16 each have 18.5 and count 5, 3 and 3 ticks.
The earlier imbalance and the different wait are kept in the record.

Match the second sign moving from 13 to 18 after 18's two ring
comparisons. It brings reserve 18.5. Match 29 half-unit payments
from 18 back to 13. At the cut formed by the ends of these lists,
18 has reserve 4 and has counted 32 ticks. Homes 8 and 9 have
18.5 and two ticks each. For the control take 28 payments, giving
18 reserve 4.5 at tick 31. Within each test the two orientations
give the [same scalar arrays](ring_gate.json). Equal counts at
each home across preparations require no common elapsed time
and no order for disjoint events.

## 2a · Predict the next transfer

Test a fresh load offer on 18–8 or 18–9 immediately following
both local lists. Keep both choices and all four readiness
patterns. Entries give probabilities of motion on that offer,
conditional on the named comparison and preparation, including
waits.

| Reserve at 18 | Direction of earlier circuit | Move to 8 | Move to 9 |
| --- | --- | ---: | ---: |
| 4 | Forward | 0 | .169968 |
| 4 | Reverse | .169968 | 0 |
| 4.5 | Either | .164739 | .164739 |

Motion with the trail costs three, as the edge magnitude grows
from one to two. The exchange requires 1.5 above the floor at
each participant. If either choice is unaffordable, Duet refuses
the comparison. Motion against the trail refunds one. Reversing
both load signs leaves the predictions unchanged. At 4.5 the
two possible directions have different costs even though their
movement probabilities agree.

At the chosen detector replies, the incoming hands are both
in D. Multiplying the two ready probabilities and the fair
moving choice gives $\frac12\exp[-(Q_{18}+18.5-2\gamma)/16]$
when affordable. The executable sums the joint branches. These
are finite predictions for rare records, without sampling errors.
A rule using only the matched scalar readings for its two exit
predictions cannot give both rows at reserve 4. Signed edge
memory or an equivalent directional history suffices. The result
does not identify a magnetic field, electric charge or physical range.

## 1 · Can the same pair supply more trials?

Yes for the **load, edge and price preparation**, even after
arbitrary earlier moves. The particular detector tags used for
the numerical probabilities are a separate selection.

1. With two like signs there is no strict comparison and both
   persist. In the [funding bound](CUT.md#1--why-every-standard-balanced-opening-settles)
   the squared change from the opening loads is at most four.
   Stabilizing every face gives $3\|e\|^2/4\le4+48$ and thus
   $\|e\|^2\le69$. At least 251 units remain free. An edge has
   magnitude at most eight, so an odd move costs at most 17.
   Reserve transfers can fund either choice. Repeat between
   sign moves. Moving one sign to a neighbouring single connects
   all 190 placements. The check finds at most five moves to
   the pair $\{0,13\}$. The signs need no individual names.
2. Stabilize again. Since the loads are back at the opening,
   the [closed-trail theorem](COPY_WORK.md) gives either blank
   edges or one of twelve oriented circuits. The checker constructs
   twelve distinct solutions from the twelve faces and their
   neighbours and verifies an erasure path on each. If both
   origins lie on the circuit, move the sign at 13 out by one
   step. The sign at 0 can erase the circuit in ten moves. Restore
   the sign at 13. If both origins lie outside, the sign at 0
   enters by a spoke and returns by that spoke after erasure.
   For vacancies use the double's walk for the opposite trail.
   The temporary cost never exceeds eleven. Fund each step by
   payments if needed. No face comparison is needed during
   these twelve moves.
3. Reassemble 19 units at every home by moving halves. There
   are finitely many integer ledgers. The probability of any
   specified ready answer is at least $\exp(-323/16)$ for any
   of the hands. The probability of waiting is bounded below
   by $1-\exp[-(3-\gamma)/16]>0$. Sum over sharp detector replies.
   Thus within some bounded number of proposals there is a
   uniform positive chance of restoring the ledger and following
   either preparation with any allowed next movement. Repeating
   the bound after each block gives arbitrarily late instances
   almost surely. Proposal counts here bound a probability.
   Each home has infinitely many ticks almost surely by the same
   readiness bound.

Observers can verify a restart by matching a cut with the opening
loads, zero edge readings and all prices 19. Count tick increments
from that cut. There is no practical deadline. For arbitrary hand
replies, the open exit at reserve 4 has probability at least
$\exp(-45/32)/2$ on its specified load offer, while the blocked
exit still has probability zero. Repetition of the exact tags or
of the entire clock histories is outside this proof.
