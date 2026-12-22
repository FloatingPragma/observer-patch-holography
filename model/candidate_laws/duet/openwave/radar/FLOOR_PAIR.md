# Can two distant observers receive the whole pair payment?

**Yes. On more than 4.21% of free releases the signs meet when
every reserve is empty above its floor. Two units then become
spendable. Observers 11 and 12 will eventually see one unit each
on a single shared question, almost surely.** The signed trail
costs two units both before the meeting and after settlement.
The comparison requires no deadline and gives no speed of travel.

[Checker](floor_pair.py) · [Meeting threshold](../ENCOUNTER.md) ·
[Stable approaches](../flight/TRIGGER.md) ·
[Remote comparison for one unit](../SPLIT_RELEASE.md)

## 2a · What to record

On [Duet L0](../../SPEC.md) start sign $s$ at 0 and $-s$ at 2.
Use both assignments of the double and vacancy. Start all other
loads single and all contacts blank. Give 0, 2, 3 and 4 reserve
3.5 each. All other homes have 3, the floor. The opening supply
above the floor is two units. The executable examples use the
upper ray $e_4$ everywhere. The bounds allow arbitrary opening
hands. Use the free lottery throughout, including after settlement.

Each home counts ready answers and records waits. Match the two
signs' local lists up to their common strict question. Read its
contact and the reserve change. A face credit is a separate
event. At the opposite pentagon, face 3, homes 10 through 14
compare incoming reserves on **every** shared face question,
including refusals. Each is at least three contacts from face 0.
Look for reserves $(3,4,4,3,3)$ in that order. The two units are
available together. Successive receipts of the same half cannot
give that reading. For a capture require the meeting and any
face credit in the question's causal past. Every contact is
proposed infinitely often almost surely. Along any fixed path
successive shared questions carry these predecessors to the
receivers, so this requirement costs only a finite prefix.

## 1 · Every possible meeting

Write $E$ for the sum of squared edge readings and $S$ for the
sum of reserves above the floor, both in whole units. Until the
meeting the load cost is two, so $E+S=2$. No earlier face can
pay. There are at most two unit edges, and payment needs at
least three aligned contributions.

| Meeting edge | $E$ before | $S$ before | $E$ just after | $S$ just after | Later face credit | Final $S$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0–1 or 1–2 | 1 | 1 | 2 | 2 | 0 | 2 |
| 0–4, 4–3 or 3–2 | 2 | 0 | 3 | 1 | 1 | 2 |

Use the [incidence identity](../CUT.md). Normalize the signed
edge record $e$ to $v=-s e$ and let $D$ be incidence with the
lower endpoint positive. The current load excess times $s$ is
$q=\delta_0-\delta_2-Dv$. The checker takes the blank vector,
both orientations of each of 30 edges and all choices of two
distinct edges with independent signs. This exhausts the
$1+60+4\binom{30}{2}=1801$ integer vectors costing at most two.
Keep $q\cdot q=2$. Since its entries sum to zero, exactly one
of each sign remains. The counts at costs 0, 1, 2 are 1, 6, 18.

Exactly five vectors put the two signs on adjacent homes. Their
meeting edge is blank. The strict comparison makes both loads
single, pays one unit into the reserves in total and completes
one of the two paths from 0 to 2 on face 0. The path 0–1–2 is
stable. The path 0–4–3–2 gives contrast of magnitude three there
and no unstable face elsewhere. Face 0 then pays one unit to
one of its participants, replacing the longer path by 0–1–2.
All further load and face questions leave that trail unchanged.
These are paths of the signed record. The actual journeys can
include reversals.

For every nonblank vector in the census a sign can refund one
written edge into a neighbouring single. The checker verifies
that removing the edge effects exactly this move. It pays each
end a half, so both the move and the alternative hold are funded.
Iterate to the blank start. Directed reserve transfers can restore
the opening distribution. The checker gives positive paths to
all five meetings from there, for both signs and both settings.
Thus every reachable ledger has a path to cancellation. The
ledgers are finite, every required address has positive weight
and every required ready answer has a uniform positive lower
bound at these prices. The [bounded path argument](../ENCOUNTER.md)
gives cancellation almost surely. Any required face payment
also occurs almost surely by repeated positive chances.

**Net accounting.** From immediately before cancellation to
settlement, $\Delta S=2+E_{\rm before}-E_{\rm final}$. The detour
leaves both units available with no previous spare. The face
payment draws on a trail that includes the earlier approaches.
The equality concerns the net cost of the field. It cannot
identify the origin of an individual half. On the shorter path
one unit was available before cancellation. Both cases give
the same final trail and transferable total. The remote balances
alone cannot establish which meeting occurred.

**Minimum.** Consider one initially separated pair with blank
edges. To gain both units in reserve, the initial spare supply
must cover $E_{\rm before}\ge E_{\rm final}\ge d$, where $d$ is
the initial contact distance. The last inequality follows from
the unit flow between the origins at single loads. If the supply
is below two, only adjacent starts could qualify. With at most
one unit edge before cancellation that edge can only record a
step away from an origin. The signs would then cease to be adjacent,
since L0 has no triangle. Thus an adjacent start can meet at this
budget only with $E_{\rm before}=0$. Two units are minimal for the
full net gain. The [minimum for a meeting](../ENCOUNTER.md) alone
is lower.

## 2a · A lower bound without steering

Count as sufficient the movements 0→4 and 2→3 in either order
followed by the strict meeting on 4–3, with no intervening
successful transfer of reserve or other movement. Keep all holds,
waits and detector outcomes. Let $x=13/1200$ be the proposal
probability for one load setting at a given contact. Write
$m=x e^{-7/16}$ and $h=x e^{-6/16}$. Readiness at reserve $Q$
has probability at least $e^{-Q/16}$.

* Initially the two specified departures are the only funded
  moves. Together they have probability at least $2m$ per
  proposal. At most twelve directed transfers compete.
* After either departure the other has probability at least $m$.
  The reversal competes with probability at most $x$. At most six
  directed transfers can move reserve.
* After both departures the two strict settings together have
  probability at least $2h$. Only two reversals compete.

Each directed transfer has proposal probability $1/600$.
At every stage the bounds hold after any history that has kept
the contest open. The chance of a desired outcome among the
decisive ones is at least its lower rate divided by that rate
plus the competing upper rate. Each contest ends almost surely.
Multiplying the three conditional bounds gives

$$
\frac{2m}{2m+12/600}\,
\frac{m}{m+x+6/600}\,
\frac{2h}{2h+2x}>.04213 .
$$

The calculation uses rational lower bounds from the degree-five
Taylor polynomial for the exponentials. Proposal order is used
to bound a subset of histories. The recorded meeting edge alone
identifies the row of the table.

## 2b · How often can the opposite face confirm the payment?

After settlement four spare halves circulate. The
[stationary placement proof](../CIRCULATION.md#3--stationary-reciprocity-for-all-settled-hands)
applies to every stationary family of hands at a fixed settled
ledger. The marginal on placements is uniform. The checker reuses
the [filter and reverse payment identities](../outside_work.py)
through six spare halves. They include empty donors and changing
hand scores.

Mark the questions on face 3. Let $R$ be the marked part of
the channel $C=R+U$. The next mark occurs at proposal probability
$1/48$, independent of the placement. The marked question leaves
the placement unchanged, including on refusal. For a stationary
family $Y$ of $K=R(I-U)^{-1}$ at marks, $X=(I-U)^{-1}Y$ satisfies
$CX=X$ and $RX=Y$. Thus $Y$ has the same uniform placement marginal
after normalization. Incoming and outgoing placements at this
mark coincide.

For an indicator at the next mark let $F$ be its mean effect
and $p$ its common stationary mean. The fixed-space proof in
[CIRCULATION](../CIRCULATION.md) supplies a faithful stationary
weight. Its marked image is faithful too. Stationary families
therefore span the fixed space and $(I-K^*)L=F-pI$ has a bounded
solution in finite dimension. The
[telescoping and martingale argument](../OUTSIDE_WORK.md#2a--why-one-history-gives-the-frequency)
gives frequency $p$ almost surely on one continuing history.
The finite prefix before settlement drops out.

| Reading at the shared question | Placements among $\binom{23}{4}=8855$ |
| --- | ---: |
| All four halves on face 3 | 70 |
| One unit each at any two different homes on face 3 | 10 |
| One unit each at 11 and 12 | 1 |

**One finite witness.** Move the double 0→4 and the vacancy 2→3.
Cancel at setting 0 and let face 0 pay 4. Send a half twice along
4→7→16→11, then one along 4→7→17→12 and one along 3→8→17→12.
Take the next question on face 3 with payee 10. The incoming
reading occurs at local ready counts $(1,3,3,1,1)$ with everyone
ready throughout this example. Each new single gives work 3 and
phase 4. The particular ordered prefix has probability about
$3.47\,10^{-46}$. On one continuation 11 pays 10 twice and 12
pays 13 twice. Both third attempts report empty. This example
checks the detector directly. The eventual prediction sums over
all orders and outcomes.

The settled reserve has no dissipative loss. Recirculation
permits a much later match. The result establishes transferable
work on a common record, leaving outgoing radiation, its timing
and the positronium channels open for OW-08.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.floor_pair
~~~
