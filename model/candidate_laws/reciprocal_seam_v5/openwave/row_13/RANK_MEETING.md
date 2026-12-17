# Can two ordered fragments stay apart?

**OW-13 · 2a.** After any delay on the released ten, a single terminal
charge report at a randomly chosen appointment in the next six sweeps
has a positive chance to find the middle two positive ranks meeting.
Even entanglement cannot keep a weak spacer between the two groups
forever. For the [N and P preparations](OUTWARD.md), ordinary colours
also test whether both groups retain their alternating triples.

[Exact weights and replay](rank_meeting.py) · [Rates in billionths](rank_meeting.json) ·
[Checks](test_rank_meeting.py)

## One stop, including misses

**2b.** Use the [ten registered homes](../baryons/GUIDE.md) in the
seven-receiver World, v5 job 20261216-v5-r13952-02, shot zero. The
receipt gives their names and manifest digest. These are simulated
follow-ups. Supply isolation, activation and matched local clocks
including waits. Keep faces, exterior and the 1–6 shortcut held.
Start with two singles of each letter 1…5, blank exterior and the
cumulative links in thirds retained coherently. All sharp terms give
one primary load tape. Release **all nine links**, repeating A (6,2),
B (7,1,5), C (4,8,0), D (3) by left seat. No intermediate readings.

Before a preselected visit or just after it, read all ten letters
once in a common chart. Sort the six positive reports in seat order.
Count **meeting** if ranks 3 and 4 occupy the two ends of a link on
that appointment. This event is preserved through that layer. Count
**repeat** if a colour repeats among the first three positives, which
also forces a repeat among the last three. Use the joint rate per
launch. These are present ranks, without permanent identity tags.

At any sweep boundary use the 21 ticket counts in the receipt, indexed
by **completed** writes 0…20 from there, and a fair choice of before or
after the selected visit. Draw independently of the motion on each
fresh copy. At an arbitrary start take the next A as origin.

* Meeting probability is at least $32/61703>.000518$ on **any**
  incoming mixture or superposition of the specified words and links.
* On the [signed colour span](README.md#the-exact-preparation-and-the-v5-record),
  the joint repeat rate is at least $(3-\sqrt5)/8$ of the meeting rate,
  hence **above .0000495**. This requires no energy selection. Testing
  this worst case against zero would require absolute errors below
  .000024 on both rates. No such sampling precision is assumed.

## An early check against disabled exchanges

Use the [two lines](../row_14/BRIDGE.md) with the companion initially
at 9. Also launch two independent alternating triples at 012 and 678
on the layouts $+++54w+++c$, with $(w,c)=(5,4)$ on N and $(4,5)$
on P. These controls have the same inventory. At the **first D**,
1557804864 and 1557804352 compare the two middle ranks. For the split
launch, links 2, 5, 4 must each move one positive inward at A, B, C
respectively. With $q_4=0,q_5=-3$ the squared cut changes are
$-8,1-q_w^2,1$ and the
unique transfers multiply. Internal colour turns only add phases.

| Split launch | Meeting | Also repeat before D | Also repeat after D | After D if 3 waits |
|---|---:|---:|---:|---:|
| N | .124880 | 0 | .041627 | 0 |
| P | .124938 | 0 | .041646 | 0 |

The meeting rates **agree** when 3 waits at its nominal appointment.
The enabled exchange gives repeat on one third of those meetings.
Absolute joint-rate errors below .01 distinguish the two. If links
3 and 4 both wait, seat 4 stays weak and the meetings vanish at every
appointment on these split starts. Retain all electric waits. Applied
from launch to the N and P lines the lottery gives meetings .05684
and .04088 and joint rates .04069 and .02972. These lines already
carry colour correlations. A repeat alone cannot date their formation.

## Why a meeting cannot stay dark

**1 → 2a.** In the [v5 turn](../../SPEC.md#release-and-detection),
only exchange on link $j$ changes its cut. Commute the three idle
electric phases onto the start of that link's next visit. They commute
with the incoming charge question and preserve the transfer modulus.
They remain in the evolution and can affect interference.
The pre-visit count for link $j$ in the reordered pair of layers $n$
is $4n+s_j$ with

    s = (2,5,4,7,6,9,8,9,6).

Each even link precedes each neighbouring odd one by one to three
counts. Thus regrouping as even then odd preserves every overlapping
order. Disjoint gates commute and preserve the meeting question on
the selected link, including the number of positives to its left.
This argument may extend the circuit backwards by inverse gates to
define an initial staggered cut. All reports below use nonnegative
actual counts. No reversal or new timing is required of a holder.

For ranks $r+1,r+2$ subtract $r$ from both positions. This leaves
$0\le a<b\le5$ for all $0\le r\le4$. Let $p_t(a,b)$ be their
probability just before alternating layer $t$, with local active edges
$k\equiv t\bmod 2$ (physical link $r+k$). If adjacent, it equals the
meeting rate there at the next or just completed layer on $k=a$.
Otherwise choose the right rank's inward edge $k=b-1$ when $a+b\le5$,
the left's $k=a$ otherwise. The seat just inside holds a weak single
since no positive separates consecutive ranks.
Take layer $u=t-((t-k)\bmod 2)$ toward the
opposite cut $t'=2u+1-t$, using the inverse when necessary.

Call the original placement far and the placement one step inward
near. Apply the chosen link first. For the [hop probability](OUTWARD.md#the-two-visits-establish)
$h$, the squared cut changes by at most 36 since every prefix charge
lies in $[-6,6]$. Using $\sin x/x\ge1-x^2/6$ gives $h>24/49$.
Each far word pairs with a unique near word. In that two-dimensional
block the sum of the near projectors before and after has smaller
eigenvalue $1-\sqrt{1-h}\ge2/7$. Unpaired near words already contribute
their full input weight. Thus

$$p_t(\mathrm{far})\le\tfrac52 p_t(\mathrm{near})
                 +\tfrac72 p_{\rm intermediate}(\mathrm{near}).$$

The remaining disjoint turns send the intermediate near space inside
the sum of at most two final placements at $t'$. The other rank stays
or takes its one active neighbour. Bound the last term by those final
probabilities. This uses subspace inclusion even when amplitudes
interfere. Each child decreases the gap or, at equal gap, decreases
$\min(a,5-b)$.

Sum over the 15 starting placements at $t=0$ and average this
elimination with its reflection $k\mapsto4-k$. The resulting upper
bound on one is a positive sum of meetings. Map each term to count
$4\lfloor(u+r)/2\rfloor+s_{r+k}$ and translate by whole sweeps.
For simultaneous sites use the largest coefficient since the events
are exclusive. The [exact recursion](rank_meeting.py) gives total
coefficient $61703/32$ at $r=2$. For every rank pair the span is
at most 21 counts and each coefficient at most $11167/32$. Thus even
a **uniform** appointment in any 24 consecutive visits gives each
pair probability at least $32/(24\cdot11167)$. The pairs need not
meet together.

## Why colours can distinguish contact

Let $d$ be the unit product of alternating triples on 123 and 456
in positive rank order. On the signed span the ordinary repeat
effect is $\tfrac34(I-dd^\dagger)$. The [integer check](test_rank_meeting.py)
verifies every matrix element on the ten spanning determinant products.
At a meeting all other simultaneous turns preserve the projector onto
$d$. The middle turn up to phase is $(I+iS_{34})/\sqrt2$ and
$\langle d,S_{34}d\rangle=1/3$, so the overlap modulus is $\sqrt5/3$.
The largest eigenvalue of the sum of the two product projectors is
$1+\sqrt5/3$. Their complementary effects, averaged over the two
stops and multiplied by $3/4$, give the claimed joint bound.

The integer-charge split of six positives with both sides carrying
positives requires three per side. This test excludes permanent
separation by a spacer in **path order**, and unbroken alternating
triples in that order. Interleaved groups, entangled outgoing
fragments and separation on larger guides remain possible. Finite
volume itself can force encounters. These are ensemble bounds,
without a first-passage history, binding threshold or rest mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -m "$p.rank_meeting"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rank_meeting"
~~~
