# Does the settled work prediction survive slower travel?

22 December 2026 · 1 and 2a · L0 Duet · OW-20

**Both nonzero mean contrasts reverse sign** if faces finish repairing
after every intermediate probe move. The source, the launch prices and
the lottery over probe routes are the same in the two experiments.
The reader compares the price at 8 before departure with the price
recorded by 18 immediately after strict cancellation. One path gives a
nonzero contrast even though its moving load never visits any home on
the writer's face. The intervening face comparisons do touch that face.

The [two-pair work measurement](../calorimeter/README.md) includes
release amounts and the remaining circulation. It recovers a common
directed contrast even when raw endpoint prices differ. A [phase
test](../calorimeter/PHASE_CREDIT.md) compares two such schedules
without using the final price.

[Verifier](interleaved.py) · [Full bounds and two traces](interleaved.json)
· [Earlier test with faces held](README.md) · [Contact and weight checks](../writer/README.md)

Run `python -m model.candidate_laws.duet.openwave.settled.interleaved`
from the repository root. These are finite predictions on
the agreed graph. The calculations retain all possible completed face
orders and sum the neutral pulse route weights exactly. No statistical
uncertainty is attached to the enumeration.

## What the observers compare

Start with the four-site opening and preparation in [the earlier
test](README.md#1--which-preparations-can-be-completed). The writer
$2\to3\to4\to0$ makes face 0 release once. This leaves the same signed
gain on each edge as the direct writer $2\to1\to0$. Compare with
$6\to15$ and with an omitted writer. Use the same neutral pulse, stopped
upon the first visit to 18 from 8 with loops erased, to select one of
561 simple paths. Make a fresh guided comparison at each probe sign
$t=\pm1$. Give home 8 load $1+t$ and 18 load $1-t$. Reverse the signs
alone. Repeat every booked question through waits.

In the slower experiment, after each move before the last, complete
face approvals until a full pass certifies stability. Use overlapping
faces linking the move to a final complete quiet pass and thence to
the next move. Local receipts identify this order. Every ready answer
counts on its home clock, including those when another participant
waits. The probe carrier keeps its address between moves. Avoid paying
an accepted release to that address. All face settings are native.
Holding loads during a pass and supplying probe routes are interventions.
No interpretation of the two schedules in physical speed units is assumed.

Each arm's debit $B_t$ in half units is the incoming price at 8 minus
the outgoing price at 18. Observe the latter immediately at the strict
contact, then let the faces finish and deliver the journals. The signed
contrast is $(B_+-B_-)/4$. With arbitrary face payees, add to $B_t$ all
half-unit credits the travelling sign received between arrival and
departure at intermediate homes. These are recorded on the matched
local tapes. The endpoints alone then need not predict the corrected
debit.

| Writer after initial repair | Held faces while travelling | Full repair between moves |
| --- | ---: | ---: |
| Same writing as 2→1→0 | −1/30 | [4087/259200, 41377/2592000] |
| 6→15 | +1/30 | −1487/103680 |
| Blank | 0 | 0 |

The first interval is approximately [.015768, .015963]. These bounds
even allow different schedules in the two arms. Any fixed admissible
schedule must lie inside them. The direct probe 8→18 gives zero on
all three writers. The other 560 paths matter to the mean.

## 1 · Exhausting the alternatives

Maintain a set of possible edge readings and cumulative carried debits
at each step. For a move across edge $i$ with actual signed gain $g_i$
at its lower home, the debit increment is

$$
1+2g_i e_i-2\,{\bf1}_{\rm strict}.
$$

Use the incoming $e_i$ at that contact and update by $g_i$.
On every intermediate arrival, for each accepted face $c$ with
$|d|=|c^T e|>2$ allow the successor $e-\operatorname{sign}(d)c$.
Recurse and keep every stable endpoint, remembering the debit.
Each release decreases the squared edge sum by $2|d|-5>0$.
Waits and stable acceptances cannot alter any of these debits or edge
readings. Hence this enumeration covers every order. On the last
arrival read the price before any further face comparison.

All probe moves remain feasible. Each fresh partner has at least 32
half units after writing and can only gain from intermediate face
questions before its first probe contact. The two contact partners
each pay at most three half units in one move. The largest running
debit of the sign that started with at least 38 is 18. Both reserves
therefore remain above the floor of six. The unused odd branch keeps
the prices fixed. The strict alternatives have identical prices.
Every prescribed question has positive approval chance bounded away
from zero on the finite priced opening, even after prior conditioning.
This proves completion almost surely under the specified interventions.

For each path let the two final debit sets be $S_+,S_-$. Weight the
differences $\min S_+-\max S_-$ and $\max S_+-\min S_-$ by the path's
tree multiplicity, then divide each total by $4\cdot5\,184\,000$.
Only 1,394 of the 5,184,000 tree tickets for the first writing have
any order dependence. None do for the other two writings. The bounds
concern price comparisons. Wait distributions and the elapsed ticks
can still depend on face order and payment.

## 2a · What actually transmits the difference?

**Seven moves.** Use $8,3,4,7,17,12,13,18$. The path avoids 2, 1 and
0. With the detour writer it still touches 3 and 4. Positive and
negative debits are respectively

$$
(1,1,1,-1,1,1,-3),\qquad (1,1,1,1,1,1,-3).
$$

The totals 1 and 3 give −1/2. In the positive arm face 10 releases
after arrival at 7, and face 6 after arrival at 13. In the negative
arm face 0 releases after 4, faces 10 then 0 after 17, and face 6
after 13. The first different bill is at 7→17. Both blank totals
are 1. Seven is the minimum path length with a forced contrast
avoiding the three homes of the direct writer.

**Nine moves.** Use $8,17,7,16,6,15,5,19,9,18$. This path avoids all
five homes of face 0, including both writer routes. On the first
writing, in the positive arm faces 5, 11 and 10 release in that order
after 5, then face 1 after 19. In the negative arm no face releases.
The first differing bill is at 19→9. Total debits 5 and 7 give −1/2.
On a blank both totals are 7. The second writer lies on this path
and gives 5 in both arms. The face releases in the first writing are
forced whenever full repair takes place. Among paths avoiding every
home of face 0 there are 35,110 tree tickets with a forced response
out of 3,980,798. None with fewer than nine moves has such a response.

Thus the travelling load need not pass through a writer home.
The first released face 5 contains 0 and 1, and the last released
face 1 contains 1 and 2. The probe itself triggers the intermediate
payments. This is a mediated response to that travelling probe.
A free local force, calibrated distance and an absolute strength
are separate questions.
