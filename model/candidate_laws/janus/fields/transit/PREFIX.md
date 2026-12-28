# Can fixed one-way signals explain all the receipts?

**Janus v1 · 2b.** On the 80-home chart, observer 52 first finds the third answer from home 9 in collection four. Together with five other readings, this excludes every account in which each directed contact has a fixed transit time and every possible signal appears in the record. The two directions may have unrelated costs. Every home event may have its own time. There is no assumption of dimension, equal intervals, a common starting mark or simultaneous seals.

One change of speeds suffices for the entire order on both tested charts. Keeping the speeds fixed and restricting which messages may leave a home also works. The journal alone cannot select propagation over the rules of the apparatus. The final law remains open.

[Plan](PREFIX_PLAN.md) · [Walks](balance.py) · [Two sets of speeds](switch.py) · [Reader](prefix.py) · [Digests](prefix.jsonl) · [Independent checks](test_prefix.py)

## What is measured?

Use the three answers in their local order followed by the seal, called collection zero, and all later collections. Count an answer wherever its author or **any** recipient holding that page appears. A receiver gets the entire prefix through the answer to its own question. It can therefore pass along someone else's earlier answers too.

The [previous calibration](README.md) recovered the ordered contacts. For a fresh panel we forecast every first appearance from those contacts using the signal account below. Then we match each entry in every received prefix using the two signs and their product across 32 new openings. No address enters that match. Every signature is distinct within its panel. A listener reports the first collection containing each page. For an author's own page this test starts at its seal.

| Homes | First seed | First appearances | Ordered event pairs tested, including self | Strict dependencies |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 51000000 | 1200 | 32400 | 8400 |
| 80 | 51100000 | 19200 | 1440000 | 313620 |

All predictions agree. These are counts per chart. Each panel gives one set of page identities. The [Collider driver](journal.mjs) and [independent Python settlements](experiment.py) agree on the book digests, signed prefixes and additions. For the event pairs the check reconstructs the [least dependency order](../../CAUSAL.md) from the matching contacts and the rule. A reconstructed pair is not an independent detector trial.

## The signal hypothesis

Write $S_i$ for the time of home $i$'s seal in a proposed chart. Every directed neighbour link $ij$ takes a fixed time $d_{ij}$. A sender may launch at any event and an intermediate home can forward immediately. A signal arriving by the target event counts, including equality. A positive direct comparison must fit the delay. A missing comparison must miss even by the fastest route. A time-independent optical geometry with unrestricted paths is included by using the fastest one-way times between homes at rest. Extra routes cannot help with a missing comparison.

A quick test excludes reciprocal delays. Go around $0,4,12,16,8$ on 80 homes or $0,1,3,4,2$ on 20. Each sender's third answer is already in its predecessor's seal but missing in its successor's seal. Subtract the time inequalities at the two recipients for that same answer and sum around the ring. All seal times cancel. The total delay towards the successors must strictly exceed the reverse sum. Even a change of time origin at each home cancels.

## Six comparisons also exclude directed delays

Each row names a missing walk $P$ starting at $h$ and ending at $j$, the recipient $z$ of the answer in question, and a second walk $Q$ ending at $j$. For $m$ links in $Q$ the answer is absent at collection $m$ of home $j$. Each one first appears at $m+1$.

| $P$ | $z$ | $Q$ | Author, answer | Listener, missing at |
| --- | ---: | --- | --- | --- |
| 9 → 11 → 10 → 34 → 52 | 2 | 34 → 35 → 34 → 52 | 9, 3 | 52, 3 |
| 10 → 17 → 48 | 34 | 52 → 48 | 10, 3 | 48, 1 |
| 11 → 9 → 2 → 22 | 10 | 32 → 36 → 22 | 11, 2 | 22, 2 |
| 32 → 36 → 22 | 9 | 2 → 22 | 32, 3 | 22, 1 |
| 34 → 35 → 32 → 9 → 2 | 52 | 9 → 11 → 9 → 2 | 34, 3 | 2, 3 |
| 35 → 34 → 52 → 48 | 32 | 10 → 17 → 48 | 35, 3 | 48, 2 |

Let $t$ be the answer time, $b$ the start of $Q$, $u$ the time at collection $m$ and $D$ the summed directed cost of a walk. The recipient has the answer at its seal. Each successive collection includes the preceding ones at all neighbours. Thus

$$
 t+d_{hz}\le S_z,\qquad S_b+D(Q)\le u,\qquad t+D(P)>u.
$$

The last inequality uses absence. It follows that

$$
 D(P)>d_{hz}+D(Q)+S_b-S_z .
$$

Sum the rows. The lists of $b$ and $z$ coincide up to order. Each of the 18 directed steps on the left occurs with the same multiplicity on the right. This would give a strict inequality between identical sums. The [nine rows for 20 homes](balance.py) cancel 26 directed steps. We found the walks by searching for balanced combinations of inequalities. Exact counts verify the result without the search software. The [second check](test_prefix.py) cancels each individual event time and each directed edge in the unsimplified inequalities.

At least one comparison per list must therefore have an available but unrecorded path if the positive links have fixed delays. This is a joint prediction. It does not say which page an independent signal detector would see early.

## A construction with one change

Keep the same homes at rest on directed unit segments. Every signal can leave at once. Set $B\ge6$ integral. The following times and speeds are supplied to test compatibility. No clock in the book measures them.

* Put the three replies at $-B-5,-B-3,-B-1$, the seal at zero and the later collections at $r(B+1/(4L))$, where $L$ is the last collection number.
* Before zero a segment towards the recipient of slot $s=1,2,3$ takes $B+2(3-s)$ units at constant speed. From zero onwards every traversal takes $B$ units. A signal already on its way keeps its progress and continues at the new speed.

From reply $k$ a first hop to slot $s\ge k$ arrives at $2(k-s)-1$, between $-5$ and $-1$. This is after every reply and before the seal. A second hop cannot finish before zero. A hop to $s<k$ has at least $1/(B+4)$ of the segment left at zero and arrives at least $B/(B+4)>1/4$ after it.

From a successful first hop a signal gets at most five units of advance on the next hop. The advance plus the entire collection slack of $1/4$ is less than $B$. Therefore by collection $r$ the signal can take at most $r$ further hops and can always take that many. From a late first hop it can take at most $r-1$ further hops. By waiting for the author's own seal it can cover any $r$ hops. This gives exactly the union of the recorded reach from the author and from its allowed prefix holders. A seal or later collection likewise reaches exactly one more contact per mark. The same-home replies are ordered and no reply reaches another home before that home's final reply.

The [arrival calculation](switch.py) uses rational times throughout. Each link preserves arrival order even during the speed change, so taking the earliest available arrival at a relay suffices. Both $B=6$ and $B=600$ give all the same comparisons. Keeping only the late speeds makes every third answer available at every neighbouring seal, which fails.

Under immediate forwarding and exact identification of reach with dependency, zero changes of the directed times are impossible and one suffices in this class. The fractional change can be arbitrarily small as $B$ grows. The two separations between replies also shrink relative to the collection interval. There is no lower bound on a measured speed change here.

## What if every mark represents one equal interval?

As a separate test, align the supplied [version marks](../../SPEC.md#observer-versions) across homes. Put replies at $-3,-2,-1$, seals at zero and the remaining collections at $1,2,\ldots$. Let each unit directed segment have its own positive speed, constant between common change times. A signal in flight keeps the fraction already travelled. All required direct links must work and every available route must appear.

**One change fails.** Suppose the change occurs at $s$. If $s\le-1$, the final reply can reach every neighbour by zero, because each seal can reach that neighbour by one at the same speed. This contradicts the shorter prefixes. If $s\ge0$, reaching the third questioner from $-1$ by zero also allows the first reply there by $-1$. Different homes' replies are incomparable. Hence $s=-1+x$ with $0<x<1$.

Every early speed must be below $1/2$ to keep the first reply from reaching another home by $-1$. Each late speed must be at least one for the seal. On every link to a third questioner the final reply travels less than $x/2$ before the change. To arrive by zero the late speed must exceed $(1-x/2)/(1-x)$. A fresh late traversal therefore takes less than $1-x/2$.

Now use $1\to3\to0\to8$ on 80 homes or $6\to1\to0\to2$ on 20. The final two links both go to third questioners. Hold the first home's third answer until the change. It can reach the last home before

$
 -1+x+1+2(1-x/2)=2 .
$

At that home the first collection containing this page is **three**. This contradicts the proposed timing.

## A sharp speed bound without synchronization

Keep the directed segments and allow arbitrary positive bounded speed profiles bounded away from zero. Suppose only that home $i$'s consecutive marks have equal separation $a_i>0$ in the proposed transit coordinate. Origins and rates may differ freely between homes. Let $U_{ij}$ and $L_{ij}$ be the length of segment $ij$ divided by its slowest and fastest speeds respectively. Use infima and suprema if necessary.

The first reply at $i$ cannot reach the last reply at a neighbour $j$. Yet the seal at $i$ reaches the next collection there. With $S_i$ the seal time,

$$
 U_{ij} > (S_j-a_j)-(S_i-3a_i),\qquad
 L_{ij}\le S_j+a_j-S_i.
$$

On any directed cycle the right sides sum to twice the sum of the local intervals and once that sum respectively. Thus at least one segment has $U_{ij}>2L_{ij}$. In particular **on every reciprocal pair at least one direction must vary by a factor greater than two**. This concerns the speed of passage on a fixed segment under unrestricted forwarding. It is not a measurement of a varying speed of light.

### Two changes suffice

Take aligned equal marks again. Until the last reply, cover one third of a link per mark. Between the last reply and the seal, cover $s/3$ towards the recipient of slot $s$. After sealing, cover a full link per mark. Thus by sealing the distance available to answer $k$ towards recipient $s$ is $(3-k+s)/3$. This reaches one exactly when $k\le s$. The numbers come from the three available slots. No direction or schedule of the numerical settlement enters.

More generally let the first speed be $v$ with $1/3\le v<1/2$. In the middle use $v,1-v,1$ towards the three recipients, then unit speed. Every first hop finishes after the last reply since $2v<1$. To the first recipient only the first answer makes the seal since $3v\ge1>2v$. To the second the last two launches have available distances one and $1-v$. The third gets all three. No second hop can finish by the seal, since less than a unit of time remains and no speed exceeds one. Subsequent contacts take exactly one unit. This gives the entire required order by the same prefix argument.

The ratio $1/v$ approaches two from above. Equality lets the first reply reach its neighbour's final reply. Thus two is the sharp infimum even allowing independent affine clocks. The [check](test_prefix.py) verifies both missing paths, the clock premises on all directed contacts and every event pair at $v=1/3$ and $499/1000$. The one-change exclusion needs aligned marks. The ratio bound does not. These are calculations on the law. Establishing an elapsed interval requires an independent reading.

## A competing explanation and the missing reading

Keep a constant transit time of one. Assign replies the labels $-3,-2,-1$ and the seal zero. Each author releases only the specified prefix to each recipient at the corresponding reply. Hold incoming pages out of that home's replies and expose them at its seal. Forward the merged books once per unit thereafter. This gives the same order with an ordinary gate. The [Janus rule](../../SPEC.md) specifies the prefixes and the gate. It supplies no transit times.

For instance, an independent tap on the link from 9 to 11 could test whether the third answer from 9 was even sent along that link before sealing. The unrestricted construction starts it immediately. The prefix gate sends only the first two answers there during the exchanges. Such a tap would require a separately checked test of transmission, with a record of launch distinct from receipt. The final book does not contain it. The comparison gives no clock rate, source of curvature or rest mass.

~~~sh
set -o pipefail
d=model/candidate_laws/janus/fields/transit
python -B -m model.candidate_laws.janus.fields.transit.prefix "$OPH_REPLAY_KERNEL" | diff "$d/prefix.jsonl" -
~~~
