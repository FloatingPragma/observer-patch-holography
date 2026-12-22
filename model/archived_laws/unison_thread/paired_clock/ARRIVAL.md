# Which event does observer 247 actually see?

**Changing the electrical source changes the chance of an arrival
at a specified contact from 1/8 to zero.** The same double and
the same opening loads give different causal orders at 244.
A sign at 244 alone can misidentify the arrival. A second route
carries the very same double back to 164 within one active write.

[Free comparison](FREE_PLAN.md) · [All starts](free.json)
· [Three decisions](RELAY_PLAN.md) · [24 settlements](relay.json)
· [Longer routes](DETOUR_PLAN.md) · [144 settlements](detour.json)
· [Finite proof](Arrival.lean) · [Replay](REPLAY.md)

## 1 · Follow the released excess

Use the [paired experiment](README.md). Release all conditioning
after write 67. For each comparison use the same opening errors
across the two arms. All fresh winning endpoints match. Until the
first unequal gain, the current difference is the initial electrical
step. Only a changed edge with unequal opening loads can then
change its priority directly. The [reader](free.py) checks every
changed home against those edges and verifies both endpoint words.

| Pair | First different local order | First different gain |
|---|---:|---:|
| L2 pp and blank | 71 | 71 |
| L2 pm and blank | 70 | None through 72 |
| L2 pp and pm | 70 | 71 |
| L3 pp and blank | 70 | None through 70 |
| L3 pm and blank | 70 | None through 70 |
| L3 pp and pm | None through 70 | None through 70 |

The L2 site and write below were found by this search. The
subsequent predictions were fixed before the additional runs.
Each conditional run starts at initialization. It reuses the
preparation and conditions only the specified order bits on 71
after the initial 67 writes. Some orderings reproduce earlier
runs. These counts carry no independent sample size.

At 67 the double returns from 166 to 172. On 68 it passes from
172 through 166 to 167, on 69 to 164. It stays there through 70.
We verified transfers at both ends and encounters only with
singles between them. This identifies a continuous excess on
this path. It supplies neither a conserved label for matter in
collisions nor a fitted mass.

## 2a · An arrival predicted with the answers withheld

On 71, call the directed transfer 244 → 247 a hit. At seal,
247 can read its own second word and check the matching word
at 244. Code 52 at 247 means a single took the extra unit.
Code 68 at 244 confirms the same transfer. Observers use the
delivered prefix through 70 to reconstruct the conditional odds.
The comparison is retrospective. [A separate experiment](LOCAL.md) proves that the local
version at 247 through 70 leaves the remote priority ambiguous.

At the previous close, the priority of 164–244 is the outward
reading at 164 minus one half. Its values in pp, blank and pm
are about 0.436, −0.564 and −1.564. On the first arm that puts
244 after 232 (3.070) and before 167 (0.356) at 164. It puts
164 before both zero-priority partners at 244. In each of the
other arms the same contact comes last at both ends.

* In pp, the past of the hit consists of 164–232, 164–244,
  165–246, 246–247 and 244–247, including the test itself.
  Only 164 starts doubled. The two comparisons leading into
  247 from 165 cannot move a load. For a hit, 164 must retain
  against 232, then send to 244, which must send to 247.
  The three fresh independent fair choices give **1/8**.
* In pm and blank, remove the first two contacts from this
  past. All inputs are single. The arrival probability is
  **zero** for every setting of all other offers.

These implications use the recorded order, the balance rule
and the fresh offer distribution. The [reader](relay.py)
rebuilds each appointment from the earlier closing readings,
opening loads and ballot and checks the observed visits.
All 24 deliveries confirm the prediction. Only pp-011 gives
the hit. The active sign at 244 there is negative. Its value
was not predicted. In the original free comparison the same
contact was the only unequal gain on that first differing write.

## 2a · The false positive

Now extend the past to the final contact at 244. There are
12 contacts in pp and 13 in the other two arms. The extra
contact 164–167 in those arms can only remove a retained
double from the path to 244. We verified the ordered lists,
a single excess initially at 164 within this past and every
pair of words. On these inputs [the proof](Arrival.lean)
reduces the activation of the Thread hand to four choices
in pp or six in either other arm. Every remaining incoming
branch is quiet or cannot change that activation.

| Arm | Hit and read | Read without hit | No read | Hit without read |
|---|---:|---:|---:|---:|
| pp | 2/16 | 1/16 | 13/16 | 0 |
| pm | 0 | 1/64 | 63/64 | 0 |
| blank | 0 | 1/64 | 63/64 | 0 |

Each fraction is an exact conditional prediction under fresh
orders. The [longer enumeration](detour.py) checks every cell
on full repairs. At 244 the successful pp cells give 52, 68,
40. In pp-0100 they give 52, 70, 68. The double goes to 88
instead and 247 sees 50. All three cells give a negative
sign at 244 with these draws. Even knowing that sign fails
to disambiguate them. Among activated pp cases the chance of
a hit before looking at the sign is 2/3.

In pm-110010 and blank-110010 the path is
164 → 232 → 304 → 88 → 244 → 164. Home 244 sees 40, 52, 68
and reports positive. Observer 247 sees 40 at its second
contact. Do not assign probability one to the realized sign
on any of these paths. We also checked the visit to 307 at
which 304 must keep the double. Missing that decision would
overstate the detour probability by a factor of two.

## 2b · What is shared

Each of 0, 319, 3, 2, 172, 164, 244 and 247 verifies the same
active history within each run. At 244 the order of the two
identified encounters reverses across preparations. No legal
rescheduling of either tested replay changes its delivered
order. This comparison changes the preparation, so it is
compatible with consensus within each run.

The five transfers on the detour occur between closes 70 and
71 at 164. No subslot clock readings divide that interval.
A stationary signal model in which each hop requires at least
its directional travel time must fit the sum of the five times
inside one interval, with local offsets cancelling on return.
It can allow processing and waiting. The data give no positive
lower endpoint by that argument. See [two ordinary returns](../transverse_area/README.md).

The electrical ranking alone predicts the changed arrival.
There is no second, source-independent ruler or neutral test
body here. This result supplies a finite causal comparison for
any proposed geometry to predict. It leaves the coupling of
a measured source to physical curvature open.
