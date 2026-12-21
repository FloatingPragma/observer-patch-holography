# When can both pairs cancel?

**Two ready probes on the same edge can either release three units
of reserve or leave the second pair unable to cancel anywhere.**
On a blank opening with vacancies at 0 and 2 and doubles at 1 and
6, both pairs cancel almost surely with one spare unit. Reverse
just the probes at 2 and 6. The second cancellation is impossible
with that budget. Adding a half still fails. Adding a whole unit
makes both cancellations almost sure again.

[Calculation](second_meeting.py) · [Receipt](second_meeting.json) ·
[Duet](../SPEC.md) · [Single-pair result](ENCOUNTER.md) ·
[Detector comparison at the second meeting](SECOND_WITNESS.md).
Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.second_meeting`.

## 2a · Reading the difference

Give 0 a vacancy and 1 a double. The other vacancy and double
start at distinct homes $C,D$ outside this contact. All other
loads are single. Start every hand at $e_4$ for this comparison,
with blank signed edges and one spare half at each probe, all
other prices at 3. Use the free lottery. At 0 and 1 compare
records where their first question together cancels their
opposite loads. Each price rises to 3.5 and the signed label
of 0–1 rises from 0 to 1. Each next question admits a probe
from a neighbouring home, 6 into 0 and the other probe into 1.
These moves can occur in either order. Each costs one unit
shared between its endpoints. On these records all participants
answer ready. Try the second comparison at 0 and 1 on their
third ticks.

| Vacancy $C$ | Double $D$ | Opening spare halves | Result at 0 and 1 | Signed 0–1 after | Total spare halves after |
|---:|---:|---:|---|---:|---:|
| 2 | 6 | 2 | Both single, each at 4.5 | 0 | 6 |
| 6 | 2 | 2 | Refused | 1 | 0 |
| 6 | 2 | 3 | Refused | 1 | 1 |
| 6 | 2 | 4 | Both single, each at 3 | 2 | 0 |
| 6 | 5 | 2 | Refused | 1 | 0 |

The third half goes to 2 and the fourth to 6. These are immediate
reports, before any later face releases. Each observer sees both
the sign of the arriving load and the earlier signed edge. The
first row changes squared edge cost by $-1$, the fourth by $+3$,
and removing the two load deviations returns two units in either
successful comparison.

**Order control.** In the last row, allow the pentagon
0–1–5–15–6 to respond **before** trying the second comparison.
The three aligned edges give contrast of magnitude three.
The face releases one unit to 0 on the selected branch and
clears 0–1. Now the second comparison at the two homes' fourth
ticks succeeds. Its signed edge ends at 1, with four spare
halves in total. With the probe at 2 in place of 5, the same
spare reserve and incoming loads give no such escape, even
through other routes. Thus a refusal on a single contact can
have very different consequences.

The receipt checks actual instrument branches, including work
and phase replies, and records a positive probability for one
fully ordered proposal sequence per row. These probabilities
are lower bounds for the matched local lists. They do not
estimate frequencies. The all-history conclusion below keeps
every setting, wait and detector outcome.

## 1 · Sharp budget for all 306 probe placements

Let $S$ be total reserve above the floor in work units, allowing
halves. Let $d'$ count shortest contact paths with 0–1 deleted.
Compute

$$
\rho=\min\{d'(C,D),\ d'(C,1)-1+d'(0,D)\},\qquad
S_{\min}=\max(0,\rho-2).
$$

* Below $S_{\min}$, no order of moves or releases permits two
  cancellations.
* At or above $S_{\min}$, a positive path with 0–1 cancelling
  first exists from every opening placement of that reserve.
* For $0\le S<4$, every free run except a set of probability zero
  reaches the maximum possible count, one or two. This includes
  **all first contacts and prior trails**, even when 0 and 1
  do not meet first. The guarantee holds from each reachable
  ledger before either remaining cancellation.

The third statement is a finite L0 check on the indicated budgets.
For larger $S$ the path construction alone asserts accessibility.
The [standard high-budget result](CUT.md) treats a different range.

### Necessity

Write $E(e)=\sum e_i^2$. At the last cancellation the [incidence
identity](CUT.md) gives the final signed record $e$ with divergence
$\delta_0-\delta_1+\delta_C-\delta_D$. Subtract a single unit
$\ell$ directed from 0 to 1 and put $z=e-\ell$. This subtraction
is bookkeeping valid in **either** cancellation order. The integral
flow $z$ runs from $C$ to $D$ plus possible cycles. Then

$$
E(e)=1+\sum_i z_i^2+2z_{01}\ \ge\
1+\sum_i |z_i|+2z_{01}\ \ge\ 1+\rho.
$$

For the last step, each directed unit costs one except on 0–1,
where the forward price is three and the reverse price is $-1$.
Every cycle costs strictly more than zero. A simple path avoiding
the contact costs at least $d'(C,D)$. One using it in reverse
costs at least $d'(C,1)-1+d'(0,D)$. The code checks for every
ordered placement that the forward path lower bound
$d'(C,0)+3+d'(1,D)$ is strictly larger than $\rho$.
Equality in the displayed bound therefore forces all $|e_i|\le1$.
Indeed each residual has magnitude at most one, and no forward
unit can add to $\ell$.

Before the last cancellation the ceiling on edge cost is
$\lfloor S\rfloor+2$, afterwards $\lfloor S\rfloor+4$.
If $\lfloor S\rfloor+2<\rho$, the latter ceiling is at most
$\rho+1$, forcing equality above whenever both pairs cancel.
But a last step changing one edge by one and ending at magnitude
at most one can raise the cost by at most one. It cannot reach
$\rho+1$ from the earlier ceiling. This proves necessity without
assuming anything about the first trail.

### Sufficiency

First cancel on 0–1. The edge cost is one. If the first term of
$\rho$ wins, approach along a shortest path avoiding 0–1, leaving
one edge for the final strict event. Cost before that event never
exceeds $\rho$. If the reverse term is strictly smaller, join
the two shortest segments through 1→0. They cannot intersect,
as removing a positive-cost loop would give a cheaper avoiding
path. Write $l\le k$ for their lengths. Approach from the shorter
side, taking the segment of length $l$ and then clearing 0–1.
That costs at most $1+l$ in total stored edges before the refund,
and $l$ after it. Approach over the other segment with the last
edge left blank for cancellation. Cost before cancellation is
$l+k-1=\rho$. The earlier peak $1+l$ is at most $\rho$ unless
$k=l=1$, when the available ceiling is already at least two.

Both routes work with only $\lfloor S\rfloor+2$ units of edge
capacity. Every necessary allocation can be assembled by directed
half-unit payments before the next move. The final blank edge is
affordable even at the floor. The argument gives a positive
sequence of free offers, with no claim about its likelihood.

## 1 · Why earlier free histories do not trap the pair at threshold

Keep both sets of live sign addresses and the 30 signed edges.
All redistributions of spare halves communicate at fixed retained
data. The graph is connected and moving an available half on a
ready reserve offer changes nothing else in those data. The
filters and turns can change later probabilities, but readiness
is strictly positive for every hand. The reduced graph is used
only for accessibility.

With $p$ live pairs, write $H=\lfloor S\rfloor+4-2p$.
An odd move changing the edge by $f=\pm1$ costs
$w=1+2ef$ on that edge. Each endpoint supplies $w$ **halves**
when positive, or receives $-w$ halves when negative. The other
odd setting is a hold. Thus some allocation permits the move
exactly when $E+w\le H$. In a strict comparison both settings
agree and each end gains two extra halves from the loads,
giving the test $E+w\le H+2$. An odd spare half cannot alter
either inequality. Every face with absolute signed contrast
$k\ge3$ adds a directed step lowering cost by $2k-5$.
Offers leaving these data unchanged can be omitted for reachability.

Starting from each blank opening, the checker closes this graph
under every possible step until both pairs have cancelled. For
**each** pair count it searches backwards from all immediate
strict opportunities along the actual predecessor edges. In
particular, it never treats the reverse of a face release as an
allowed action. Two checked contact permutations, one accompanied
by global sign reversal, reduce 306 ordered placements to 85
representatives. They preserve the edges and all oriented face
boundaries up to reversal. No equality of detector distributions
under those permutations is needed.

| $\lfloor S\rfloor$ | Openings reaching both | Ledgers before first | Distinct first outputs | Ledgers with one pair |
|---:|---:|---:|---:|---:|
| 0 | 160 | 306 | 424 | 2,676 |
| 1 | 258 | 2,994 | 2,740 | 11,320 |
| 2 | 300 | 17,842 | 10,900 | 43,422 |
| 3 | 306 | 217,654 | 48,480 | 130,650 |

Counts include the opening identity. First outputs are a subset
of the last column. At every two-pair ledger a first cancellation
is reachable. At **every** one-pair ledger in the second column's
openings a further cancellation is reachable. The largest required
number of retained steps to the next reachable cancellation is
nine, including that event and excluding the payments that fund
the steps. The [receipt](second_meeting.json) lists $C,D$ by
minimum budget.

Finitely many reserve placements lift these paths to sequences of
bounded length. Each required offer and setting has positive
probability. Before the second strict event $Q\le3+S+2$, so
every required ready answer has conditional probability at least
$\exp[-(5+S)/16]$. Sum over all detector outcomes. There is
a common positive lower bound on reaching the next possible
cancellation in a bounded block of draws from any such history.
The chance of missing forever is zero by repeated conditioning.
There is no implied deadline on an observer clock.

## 2b · Scope for OW-08 and OW-22

All 20 homes can compare the [matched finite histories](HISTORIES.md).
Disjoint arrivals can occur in either order. The witnesses fix
the two meetings' order on both participating clocks. In general
two disjoint strict events need not have an order agreed on by
the observers. The count of two on a common cut is independent
of the order used to replay them. The proof assigns no extra
identity when two equal signs meet.

Reversing the probes changes the recoverable work on the same
contacts. For $(C,D)=(2,6)$ the minimum is zero, for $(6,2)$
it is two, despite identical contact separation. This adds a
directional work and cancellation comparison to the [signed
pair evidence](ENCOUNTER.md). It establishes neither a charge
species nor outgoing radiation. Physical distances, a colour
calibration, a linear potential at measured separations and
its strength in physical units remain open.
