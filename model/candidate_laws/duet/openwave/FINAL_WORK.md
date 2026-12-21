# How much can an outside receiver collect after two cancellations?

**At the same opening energy, reversing the second pair changes the
number of spendable halves from six to four.** Observer 11 can tell
the two apart from its own late receipts. At this budget the result
holds almost surely with unrestricted first meetings, intervening
movements and face releases. With more reserve, even
identical openings can finish with different amounts.

[Check](final_work.py) · [Integer receipt](final_work.json) ·
[Duet](../SPEC.md) · [One pair](PAIR_ENERGY.md) · [Cut identity](CUT.md).
The [second meeting calculation](SECOND_MEETING.md) establishes
free access. A [clock test](OUTSIDE_WORK.md) hides every payment.
Run `python -B -m model.candidate_laws.duet.openwave.final_work` from
the repository root.

## 2a · A comparison at 16 and a separate count at 11

On the 20-home graph start vacant at 0 and double at 1, with one
more vacancy and double at 5 and 6 in either order. All other loads
are single. Start with blank edges, upper hands $e_4$ and reserve
$Q=3$ everywhere except $Q_5=Q_6=3.5$. Match a strict repair at
0–1 before any other load change. Use its two ready ticks and a
stable question on face 5 shared by 0, 1, 5, 6 and 15 to mark the
start of a short comparison. Choose setting 0 on strict questions.

1. A reserve payment 5 to 15 funds the single at 15. The sign at
   6 moves to 15, spending half a unit apiece. The two orientations
   require complementary odd settings to realize this same motion.
2. The second strict repair at 5–15 leaves all loads single. Both
   branches now have three units in signed edges. Ask face 5 again
   with recipient 6. The measured contrasts are $3$ and $-1$.
3. On its first two questions, 16 matches ready reserve offers
   from 6. A release paid to 6 funds both in the first orientation.
   Both offers report empty reserve in the second.

| Opening second vacancy, double | Final unit arrows | Final edge cost | Halves to 16 | Available halves read at 11 |
|---|---|---:|---:|---:|
| 5, 6 | $0\to6,\ 5\to1$ | 2 | 2 | 6 |
| 6, 5 | $0\to1,\ 6\to15,\ 15\to5$ | 3 | 0 | 4 |

Arrows specify the sign of a shared edge label, positive in the
low-to-high convention. They need not trace the original travellers.
The last column counts the entire spendable reserve above the floor.
Payments to 16 remain part of it. The short sequence proves support
and gives a local control. The final cost and last column also
follow without selecting any contact.

### A free test on the receiver's own questions

After the last release let $H$ be the total number of spare halves.
At each question observer 11 records the length of its current run
of consecutive successful reserve payments **from 12 to 11**.
Reset the count on any other question, including waits. Each success
increases the local reserve by a half. Runs starting after stabilization
are bounded by $H$, even with unrestricted activity elsewhere.

Every such stable history almost surely gives runs of length $H$
infinitely often. For $H>0$ a sequence of at most $5H$ directed
transfers can gather the spare halves at 12, whose largest graph
distance is five. Another $H$ payments from 12 to 11 achieve the
reading. For a proof bound put $B=6H$ and

$$
p=\frac{1}{600}\exp[-2(3+H/2)/16].
$$

Any required oriented reserve offer has proposal probability $1/600$.
Each participating hand is ready with probability at least
$\exp[-(3+H/2)/16]$ by the store rule. Thus, given any past, the
chance to see the run in the next $B$ proposals is at least $p^B$.
The chance to miss it in the first $n$ **local questions** after a
stable start is at most $(1-p^B)^{\lfloor n/B\rfloor}$, since at
most one such question occurs per proposal. The lower bound on
success is extremely small. It supplies no practical deadline.
For $H=0$ no payment can succeed.

Consequently the limsup of 11's run length equals $H$ almost surely.
The observer need not know when the last release happened. For
these two low-budget openings even [transient runs](OUTSIDE_WORK.md)
respect the bounds. Five consecutive receipts already exclude the
four-half case from launch. In general, a transient can spoil a
maximum taken from opening. A short run alone cannot establish the smaller total. The proof
uses a possible payment sequence to bound a free experiment, with
no commanded addresses and no selection on hand readings.

### 2b · A finite check with shared records

For each positive branch in the receipt, match one all-ready stable
question on each face, checking all edge labels and all single loads.
Then use the same rooted tree in every branch. In child-before-parent
order match all-ready directed payments to the parent until the first
empty offer on each edge. Finally match 12 to 11 through the first
empty offer. This counts the same $H$ in a finite selected comparison.
For the table's first branch, 11 records six successes and the empty
offer on its ready ticks 19 through 25. For the second, it records
four and the empty offer on ticks 15 through 19.

The executable runs the native instrument on each question. The
receipt gives a linear extension of the local lists as kind, index,
choice and outcome through the listed route, followed by the common
face sweep in index order with setting 0. `collected` gives the
success counts on the tree edges in `sweep` order. Each home matches
its own consecutive questions and the shared events with its partners.
Disjoint contacts need no mutual order. A positive work and phase
branch is used for replay. The load and reserve conclusions hold for
every detector branch with these ready matches. These are exact
integer checks of possible readings, with no estimate of the frequency
of a whole match or identification of proposal order with elapsed time.

## 1 · Why the low-budget outcome is forced

Let $E$ be total work above the twenty reserve floors, initially
$4+\sum_i(Q_i-3)$, and $F=e^\mathsf T e$ the edge cost. Conservation
and the [signed cut identity](CUT.md) at all singles give

$$
H=2(E-F),\qquad De=\mathbf 1-a^{\rm opening}.
$$

A ready face of cycle $c$ releases $2|c^\mathsf T e|-5$ work when
positive. After the second strict repair, all loads stay single.
Releases strictly decrease integer $F$. Any remaining eligible face
has a uniformly positive chance of an all-ready question at finite
energy. Thus the edges almost surely settle with every absolute face
contrast at most two. Subsequent reserve transfers leave $F$ fixed.

### Why there is a second repair at $E=5$ in both orientations

Both have zero threshold in the [free census](SECOND_MEETING.md).
This proves almost-sure completion in either orientation for
$4\le E<8$ whatever the first repair. Here is a separate check
for the matched first meeting at $E=5$.

After the stipulated first repair the only written arrow is $0\to1$.
The remaining pair contributes two units of load cost. Until its
cancellation $F\le3$. Directed reserve transfers can redistribute
all spare halves arbitrarily on this connected graph. From the
initial post-repair labels there is enough to make the move to 15
and cancel at 5–15 as above, whatever the current distribution.

Each odd motion is reversible at the level of loads and edges with
such redistribution. If it increases $F$, its reversal refunds the
cost. If it decreases $F$, the released amount can fund its reverse
in equal halves at the two ends. No reversal of hand evolution is
needed. Hence between face releases any reached labels have a path
back to the labels immediately after the previous release or first
repair.

At $F\le3$ a release requires three coherently oriented unit labels
of one face and zero elsewhere. Check all twelve faces, all triples
and both directions against $a=a^{\rm opening}+De$ with one vacancy
and one double remaining. Only face 5 qualifies. The receipt lists
all six possibilities across the two orientations. Four leave an
adjacent opposite pair on a blank contact, directly cancellable.
The other two occur for the second vacancy at 6. With remaining
vacancy and double $(0,5)$, move 0 to 6. With $(6,1)$, move 1 to 5.
Each step clears one written edge, restoring the post-first labels.
This proves a path to cancellation after every possible last release.

The classical labels and reserve distributions form a finite set.
The path lengths can therefore be bounded uniformly. Each required
address, setting and all-ready event has a uniform positive chance
over all possible hands at this budget. Iterating that bound proves
almost sure cancellation with unrestricted subsequent questions.

### Which stable costs are possible?

Interpret each signed integer in $e$ as directed unit arrows. At all
singles the divergence is $+1$ at the two initial vacancies and
$-1$ at the doubles. Splitting the arrows gives two simple paths
from vacancies to doubles and possibly directed cycles. For $F\le9$
there are at most nine arrows since $\sum |e_i|\le F$. Both paths
are nonempty, leaving at most seven arrows for cycles. Enumerating
simple cycles through length seven gives precisely the twelve
pentagons. Any directed one would give absolute face contrast at
least five. This contradicts stability.

The checker therefore enumerates both pairings, both simple paths
with total length within the cap, and retains the distinct ledgers
meeting the square-cost and face bounds. For the openings in the
first table, through cost nine there are exactly two stable ledgers
each. The lower-cost ones appear in the table. The other, in each
orientation, has nine unit arrows. It needs $E\ge10$. Indeed, for
$E<10$, a final cost of nine allows no release after the second
repair. Just before that repair $F\le E-2<8$, and the repair can
increase $F$ by at most one if the resulting entries have magnitude
at most one. This proves uniqueness **conditional on both repairs**
for $E<10$ on these openings, and gives the almost sure conclusion
above for $E=5$ after the matched first repair.

## Controls where the same opening gives different readings

At $E=10$ start with seven spare halves at 5 and five at 6. Keep
the other preparations and the first repair. The short routes still
work. Alternatively, after the shared face marker, pay one half each
from 1 to 5 and from 0 to 6. Along the chains $5,19,9,18,8$ and
$6,16,7,17$, send one half to each later home from the respective
start. The two travellers carry four and three remaining halves.
Move them to 8 and 17 and cancel there. The resulting arrows are
$0\to1$ and the eight-step path from 5 to 6 via these chains, or
its reverse. All faces are stable. Both outcomes have positive
probability at identical preparation within each orientation.

| Second vacancy, double | $E$ | First route cost, halves at 11 | Alternative cost, halves at 11 |
|---|---:|---:|---:|
| 5, 6 | 10 | 2, 16 | 9, 2 |
| 6, 5 | 10 | 3, 14 | 9, 2 |
| 2, 14 | 6 | 4, 4 | 5, 2 |

The last line gives the **lowest possible opening excess for a cost
split** among all 306 placements of a second ordered pair outside
0 and 1. For $E<6$, final $F\le5$. A doubled edge alone would cost
four and require at least one other unit incident at each end to
keep divergence within one, costing at least six in all. Thus every
nonzero label has unit magnitude. The same last-repair argument
excludes $F=5$. Through cost four the static enumeration gives

| List of costs, once per stable ledger | none | 2 | 3 | 4 | 4 and 4 |
|---|---:|---:|---:|---:|---:|
| Ordered openings | 48 | 54 | 106 | 90 | 8 |

This is an upper bound on possibilities. It does not establish
reachability of every ledger. No list contains two different costs.

To attain the split at six, give one spare half apiece to 2, 14,
9 and 19. After the same first strict repair, match stable faces
1 then 8. Move 2 to 9 and 14 to 19 and cancel at 9–19. Alternatively
move the vacancy 2 to 1 to 0, refunding the first seam. The receipt
redistributes the spare halves, moves the vacancy 0 to 6 to 15 and
the double 14 to 10, then cancels at 10–15. Both outcomes pass the
same stability and payment checks.

**Scope.** These counts separate irreversible expenditure on a stable
edge pattern under all-single continuation from work still transferable
to outside receivers. Equal total energy alone cannot fix the outgoing
amount. Some routes with the same initial signs also disagree. The
detector cannot assign the collected halves individually to a specific
cancellation. This comparison does not give an outgoing photon count,
a mass calibration or a dispersion law.
