# When does cancellation trigger a face payment?

**Exactly one unit will be paid if the meeting contact is blank
and its two ends are the same number of contact steps from 0.**
Otherwise no face will pay. This prediction requires all faces
stable on the cut formed by the meeting's causal predecessors.

[Checker](trigger.py) · [Census and payees](trigger.json) ·
[Opening](launch.py) · [Settled paths](RESIDUE.md)

## 2a and 2b · What to compare

Start on [Duet L0](../../SPEC.md) with a vacancy at 0, a double at
13, singles elsewhere, blank edges and 17 halves at every home.
Follow the signs until the strict comparison that removes them both.
Each participant counts local ready answers. Match shared questions
including waits. Take **all** predecessors of that comparison in the
joint lists. Compute the twelve signed pentagon sums there and require
each magnitude at most two. This condition can be checked on delivered
records. The meeting homes alone need not know it yet.

The two homes read their incoming shared edge and compare distances
from 0 on the contact graph. A blank edge can also be identified by
the [bill](BILLS.md). Each crossing hand gains one reserve half at a
blank meeting and three at a written one on this domain. Count only
face payments after the meeting. A transfer of reserve is a different
question. Distance here is a contact count.

| Equal distances | Edge | Squared edge sum before | Change at meeting | Later face credit | Cases |
|---|---|---:|---:|---:|---:|
| No | Blank | 4 | +1 | 0 | 30 |
| Yes | Blank | 5 | +1 | 1 | 12 |
| No | Written | 6 | −1 | 0 | 180 |
| Yes | Written | 6 | −1 | 0 | 48 |

Both conditions matter. The distances alone would include 48 silent
cases. The bill alone would include 30. The counts classify possibilities
without assigning probabilities.

## 1 · Complete integer test at the meeting

Write $D$ for incidence positive at the lower label, $C$ for oriented
pentagon columns and $v$ for the unit path 0–1–2–9–18–13. For each
contact $k$ let $b_k$ be its unit edge vector. The lower end gains
$f=+1$ if vacant and $f=-1$ if double. Immediately after the meeting
the [cut identity](../CUT.md) gives $D(e+fb_k)=Dv$. Hence every integer
edge record before it has the form

$$
e=v-fb_k+Zx,\qquad x\in\mathbb Z^{11},
$$

with $Z$ the first eleven columns of $C$. The connected dual graph
and fixed twelfth height give the [complete integer lattice and
bounds](RESIDUE.md#1--why-the-list-is-complete). Apply the same verified
integer inverse to each of the 60 shifted bases. Of 8,623,584 tuples,
270 satisfy $\|C^Te\|_\infty\le2$. Reversing the opening signs negates
$e$ and $f$ together and preserves the classification.

After writing $g=e+fb_k$ the checker tests every face. In 258 cases
all stay stable. In the other twelve only the two faces incident to
$k$ can pay. Each has absolute contrast three. For either winning
column $c$, its credit is $2\cdot3-5=1$ and the remaining record
$g-\mathrm{sign}(c^Tg)c$ has all faces stable and cost five. The
checker replays all five payees of each winner on each witness.

Every earlier change of load lies in the meeting's past by following
one or both signs. An event incomparable with the meeting could be
ordered before it, outside this past. No first such event can change a
seam. The two signs cannot move there and every face is stable. This
excludes the [unordered payment](ORDER.md) on the stated domain.
Both candidate faces share the meeting endpoints. The winning face
is causally later on both lists.

All later loads stay single. Until one face pays, no other operation
changes the seams. Under free offers each eligible face has conditional
probability at least $(0.25/12)\exp(-172/16)$ of paying at the next
proposal, using the total budget and nonnegative hand scores. Thus
one pays almost surely. Its payee is uniform over its five participants
because the payee draw does not affect readiness. Each meeting home
has probability $1/5$ of receiving the unit. The other six possible
payees together have probability $3/5$. No equal odds for the two
faces or deadline on either clock is assumed.

## Reachability and the twelve paying cases

The checker replays one positive branch per case with the native
instrument, ray $(e_0+e_3)/\sqrt2$ at 0 and $e_4$ elsewhere. It takes
ready answers and one positive branch of each receiving detector.
Each finite prefix has positive probability under free proposals.

For 42 cases the two approaches and the meeting form one simple
path without prior releases. The 30 silent ones use five contacts
including the meeting. Here are the twelve longer witnesses. Cancel
across the two arrival homes. The last columns give the winning face
and the path of nonzero readings after its payment.

| Vacancy | Double | First possibility | Second possibility |
|---|---|---|---|
| 0→1→2 | 13→18→8→3 | 0 gives 0–4–3–8–18–13 | 7 gives 0–1–2–9–18–13 |
| 0→4→3 | 13→18→9→2 | 0 gives 0–1–2–9–18–13 | 7 gives 0–4–3–8–18–13 |
| 0→1→2→9 | 13→14→19 | 1 gives 0–1–5–19–14–13 | 8 gives 0–1–2–9–18–13 |
| 0→1→5→19 | 13→18→9 | 1 gives 0–1–2–9–18–13 | 8 gives 0–1–5–19–14–13 |
| 0→4→7 | 13→12→11→16 | 2 gives 0–4–7–17–12–13 | 11 gives 0–6–16–11–12–13 |
| 0→6→16 | 13→12→17→7 | 2 gives 0–6–16–11–12–13 | 11 gives 0–4–7–17–12–13 |
| 0→6→15→10 | 13→12→11 | 3 gives 0–6–15–10–14–13 | 4 gives 0–6–16–11–12–13 |
| 0→6→16→11 | 13→14→10 | 3 gives 0–6–16–11–12–13 | 4 gives 0–6–15–10–14–13 |
| 0→1→5 | 13→14→10→15 | 5 gives 0–6–15–10–14–13 | 9 gives 0–1–5–19–14–13 |
| 0→6→15 | 13→14→19→5 | 5 gives 0–1–5–19–14–13 | 9 gives 0–6–15–10–14–13 |
| 0→4→3→8 | 13→12→17 | 6 gives 0–4–3–8–18–13 | 10 gives 0–4–7–17–12–13 |
| 0→4→7→17 | 13→18→8 | 6 gives 0–4–7–17–12–13 | 10 gives 0–4–3–8–18–13 |

A written meeting requires a different approach, since a simple
path with no earlier release leaves the meeting edge blank. For each
of the other 228 cases the final path omits the meeting edge. Join
that path to one meeting home by a spur. Send the two signs along
the path from opposite ends and out along the same spur. The first
continues over the meeting edge. The second stops one home earlier.
The spur currents cancel. The meeting undoes the extra crossing.
When a starting sign blocks the route, the checker moves it to a
spare neighbour and back. The witnesses take 6 to 14 odd moves and
all pass the local funding test.

## A closer source changes the prediction

Move the opening double from 13 to 3. On the same price preparation
with upper hands, take 3→2→1 and cancel at 0–1 with both ready
throughout. Every face was stable just before the meeting. Its
edge was blank and the ends are at different distances from 0.
Yet face 0 pays one unit. The equal-distance test requires the
antipodal preparation. [Free records](RECORDS.md) also test the
need for the stability condition.

**Scope.** The released work can include energy stored on the approaches.
[Other openings](../face_signal/TRAIL.md) can give several payments.
This result identifies a conditional payment and its possible
recipients. Radiation, travel speed and photon multiplicities remain
open.

Run `python -B -m model.candidate_laws.duet.openwave.flight.trigger`
from the repository root.
