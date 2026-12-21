# Where can the remaining pair go?

After one cancellation, **the two surviving signs can visit some
of the same homes in 42 of the 48 openings where a second cancellation
is impossible**. They visit those homes on different occasions.
On sixteen openings the signs also enable repeated work releases
on a pentagon, with both orientations occurring infinitely often
almost surely. On the other thirty-two there is no such release.

[Calculation](remaining_pair.py) · [Receipt](remaining_pair.json) ·
[Two-pair threshold](SECOND_MEETING.md) · [Duet](../SPEC.md).
Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.remaining_pair`.

## 2a · What two homes can compare

On L0 start vacant at 0 and $C$, double at 1 and $D$, with singles
elsewhere, blank edges and one spare unit total above the reserve
floors. The two extra homes are distinct and outside 0 and 1.
Allow arbitrary hands and any initial distribution of the two spare
halves. Use all free offers. Follow each sign after the first strict
repair by its load and the shared handoffs. Record the vacancy at
$a$ and double at $b$ on a common cut. The analysis concerns the
48 ordered placements of $C,D$ that leave this pair permanently.

For example, start the extra vacancy at 3 and double at 10.
Observer 6 can record either sign at different questions. The
signs can approach within two contacts and cannot come closer. The members of face 0 can match
two very different payments. At an all-ready face comparison record
the sum of oriented incoming edge labels and the payee's reserve
increase.

| Live vacancy, double | Face | Signed sum | Work released |
|---|---:|---:|---:|
| 0, 10 | 0 | $+3$ | 1 |
| 4, 10 | 0 | $-3$ | 1 |

These are the only releasing cases for this opening. The double's
address comes from the matched history outside the face. The signs
keep moving, and the two rows can recur with the other order as
well. Each work unit comes from a fall in squared edge cost from
three to two. A later move must spend work to reach three again.
The [interval and circulation test](REPEATED_RELEASE.md) uses
only the five local lists for the direction and net circuit.
Two [outside recipients](SPLIT_RELEASE.md) can compare the payment.

With $C=4,D=14$ the signs instead have no common home and can come
no closer than three contacts. At $C=6,D=2$ they can even become
neighbours on 0–1. The stored unit arrow there makes the required
strict operation unaffordable, as in the [direct test](SECOND_MEETING.md).
These two controls have no recurrent face payments.

## 2b · A common cut on local records

A home reads its load on its own questions, including waits. For
an explicit joint check, match a path of reserve questions from
$a$ to $b$ and back with both participants waiting on every edge.
Use consecutive local lists on the path between each home's first
and last participation in the check. In particular, $a$ has the
same load from departure to return. At the shared question that
reaches $b$, its load is comparable to this unchanged reading at
$a$. The path and return give a causal order for that comparison.
At more distant homes use the [matched lists](HISTORIES.md) to
compare the preceding strict event and the subsequent moves.
No elapsed time is inferred between distinct home clocks.

The waiting comparison has positive probability on every ledger
because the largest hand score is below the reserve floor. It
does not move a sign or credit a half. It provides a possible
record, without a programmed intervention. The recurrence proof
below also applies to each finite check. Contact distance here
means shortest path in the registered graph.

## 1 · Exact joint accessibility

Let $d'$ denote distance after deleting 0–1. Put
$L=d'(C,1)$ and $R=d'(0,D)$. On the 48 openings,

$$
\rho=\min\{d'(C,D), L-1+R\}\ge4 .
$$

The [threshold proof](SECOND_MEETING.md) ensures exactly one strict
repair almost surely, in any order of prior offers. To predict the
remaining signs' possible locations, define

$$
\begin{aligned}
A(a)&=\min\{d'(C,a),\ L-1+d'(0,a)\},\\
B(b)&=\min\{d'(b,D),\ d'(b,1)-1+R\}.
\end{aligned}
$$

Omit the second term of $A$ if $L>2$, and of $B$ if $R>2$.
Those terms use a refund on 0–1. The traveller must be able to
pay for its approach **before** the refund. At most one of the
two terms is allowed since $L+R\ge5$.

**The accessible pairs of addresses are exactly those with $A(a)+B(b)\le2$.**
Each allowed pair occurs infinitely often almost surely. The
individual sets are therefore $A\le2$ and $B\le2$, since
$A(C)=B(D)=0$ and both scores are nonnegative.

| Number of homes accessible to either sign on different visits | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Ordered openings | 6 | 8 | 22 | 8 | 4 |

Disjoint sets occur exactly when $\rho=5$. Then the minimum
separation is three. Of the 42 openings with $\rho=4$, forty
allow a minimum of two. The exceptions $(4,5)$ and $(6,2)$
allow one. Every integer separation from the minimum through
five occurs on each opening.

### Why the two scores suffice

For accessibility, take a first strict repair on 0–1 before any
motion. It leaves that unit arrow and two whole units free. If
both direct distances win, move over the two shortest paths
avoiding 0–1. They are disjoint since an intersection would give
$d'(C,D)\le2$.

When the second term of $A$ wins, send the vacancy from $C$ to 1,
using $L\le2$ units. Move it to 0 to clear the signed edge and
recover one unit. The remaining walks from 0 to $a$ and $D$ to
$b$ cost at most $3-L$ in total. They are disjoint since
$R\ge3$. Neither intersects the first path. Such an intersection
would yield a walk of length at most three from 0 to 1 or $C$
to $D$ avoiding 0–1. Both distances are at least four. Reversing
the roles of 0 and 1 and exchanging the two signs gives the
second term of $B$. Directed reserve offers can always fund
these motions when the total permits them.

### Why other histories give no more locations

After the first strict event the edge cost $F=\sum e_i^2$ is at
most three. Every nonzero label is a unit arrow and there is no
cycle since the shortest one has five edges. In the incidence
convention of the [cut identity](CUT.md), decompose the arrows
into paths from $0,C,b$ to $1,D,a$, allowing zero lengths.
A path from $b$ to $a$ would leave two completed paths matching
the opening signs. Their cost would be at least $1+\rho\ge5$
by the final-flow bound in the threshold proof.

* A unit 0→1 leaves at most two arrows. After its removal, $C$
  must connect to $a$ and $b$ to $D$, since $d'(C,D)\ge4$.
  The direct distances sum to at most two.
* A unit 1→0 would require one other outgoing arrow at 0 and
  another incoming at 1 just to make the divergence nonnegative
  at 0 and nonpositive at 1. With only three arrows this forces
  $a=0,b=1$ and a path $C$→1→0→$D$, violating $L+R\ge5$.
* With a blank 0–1 one opening vacancy must connect to one
  opening double. Only $C$→1 or 0→$D$ can fit. A path of
  length three would use all arrows and leave the live signs
  at the two unused origins. Neither could lie on that path,
  by the two distance bounds above. But immediately after the
  first strict repair $F\le2$. Before it $F\le1$, and an
  increase by three on an occupied edge would exceed the
  budget. Subsequently a ledger with $F=3$ is reached by a
  motion adding a unit arrow incident to the moving sign.
  Face releases lower cost, and other comparisons that leave
  positions and arrows fixed cannot remove that incidence.
  Hence the completed path has length at most two. For
  $C$→1 the remaining arrows give $d'(0,a)+d'(b,D)\le3-L$.
  The other case gives the symmetric bound.

## 1 · Recurrence and the release test

The [checker](remaining_pair.py) independently closes the directed
ledger graph from each opening, with the
[whole set of transitions](second_meeting.py) up to and after
the first strict repair. It compares the predicted joint locations
with every reachable one. It also starts from the direct 0–1
output and uses only motions with arbitrary funding, **omitting**
face releases on that search. The resulting ledger sets coincide.
Each reduced motion is checked to have a reverse. Thus every
post-first ledger communicates with every other on that opening.
This statement concerns loads, signed edges and the ability to
redistribute spare halves. It requires no reversal of a hand
measurement.

Across the 48 openings, retaining the opening identity, there are
1,504 post-first ledgers at 1,472 distinct pairs of addresses.
At every eligible face the code checks the rule for each possible
payee. There are 32 releasing transitions before choosing the
payee, two on each of 16 openings. On eight openings both occur
on face 0 and on eight both occur on face 5. In each case the
two contrasts are $-3$ and $+3$ at distinct pairs of addresses.
The finite check gives a short predictor. Use a face containing
0–1 if $C$ lies on it with $L\le2$, or $D$ lies on it with
$R\le2$. Only those faces can release. Each qualifying face
admits both signs. At any release the three aligned contact
labels change to two on the complementary part of the pentagon,
leaving the same pair of addresses with a different ledger.

For the almost-sure conclusion, each required finite motion and
release sequence has a positive chance under free proposals,
including the transfers needed to fund it. Prices are bounded
above by 6 while a pair remains, so joint ready answers have a
uniform positive lower bound over hands. A wait at a specified
home has probability at least $1-e^{-(3-\gamma)/16}>0$.
The number of ledgers and reserve distributions is finite.
For any target transition there is therefore a common finite
number of proposals and a common positive lower bound for
seeing that transition within that many proposals, from every
post-first history. Repeat the bound after every miss and after
every hit. Each allowed transition, each sign of a release and
each eligible choice of payee recurs infinitely often almost
surely. This proof does not predict equal rates or periodic
spacing on the observers' clocks.

## Scope for OW-08 and OW-22

This makes an observable distinction between signs that cannot
cancel, signs that cannot become neighbours, and signs that can
never even visit the same home. All three questions use the
same signed-load convention. The graph count and work refund
do not identify colour, set a physical separation scale or
yield a linear potential calibrated in physical units. Recurrent
reserve releases also do not establish radiative propagation.
