# Reading many like signs from payments

**After any finite free delay, third-party payments locate every
higher and lower site. One additional bit identifies which set
carries the signs.** On the same ten-versus-ten comparison the
payments permit either +4 or −1 inside the five homes of face 0.
Where the work meter fires decides between them. No reserve scan
alone can separate these two preparations with certainty.

[Calculation](many_signs.py) · [Receipt](many_signs.json) ·
[One sign](LOCATOR.md). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.many_signs
~~~

## 1 · Preparation and intervention

Start [Duet](../SPEC.md) on L0 with blank edges and reserve 19
everywhere. The opening has only singles and doubles, or only
vacancies and singles. Permit all counts, including zero and twenty,
and arbitrary hands. There is no strict cancellation. A load can
only stay or exchange with a neighbour. The multiplicities persist.

At a supplied cut interrupt the lottery for a measurement. Use
ordinary comparisons, repeating each question on a wait until
all participants are ready. Keep waits on their own clocks. The
decoder gets the counts of payments on **completed** comparisons,
without the delays, load values, earlier transfers or seam readings.
In the extended test it gets one bit identifying whether a specified
home recorded a work answer. No work value enters.

The program evaluates the classical action at completions. All
required readiness probabilities have positive lower bounds on
this finite budget, even as hands change. Every finite protocol
finishes almost surely. It can take a long time. The intervention
preserves the loads at the cut once its moves are undone. Face
relaxation can erase earlier circulation. Nothing restores the
hands or their journals.

## 2a · A released example

Open doubles at 0, 4 and 6 with the usual opening hands. The
executable draws the full lottery with NumPy seed 21122026.
At 0's twelfth ready answer there had been no transfer. Continuing
to 0's 128th ready answer gives 234 waits there and 24 moves across
the network. The stop uses that realization of the proposal order.
Other homes need no simultaneous tick.

After a face payout of 18 halves the higher sites recovered by
payments are **1, 14 and 15**. On a test of 1 against 0 the meter
fires at 1. Thus those three higher sites carry doubles. The
edge scan recovers the original three homes independently of
their names in the preparation. On the region
$U=\{0,1,2,3,4\}$ the inferred signed count changes from +2 to +1.
The calculation checks the reconstructed arrays against the withheld
registers. This is a seeded follow-up calculation.

## 1 · The price bound

Use the [locator's stabilization](LOCATOR.md) by repeated face sweeps.
The integer edge cost initially cannot exceed 320 and every paying
face lowers it. At stability $|C^\top e|\le2$ componentwise. Write
$a,a_0$ for current and opening loads. The [continuity identity](CUT.md)
gives $De=a-a_0$. Since only two adjacent load levels occur, every
component has magnitude at most one, regardless of the number of
signs. The code checks integer matrices satisfying

$$
 AD+BC^\top=60I,\qquad
 \max_\ell\sum_i |A_{\ell i}|=100,\qquad
 \max_\ell\sum_f |B_{\ell f}|=36.
$$

Thus $60|e_\ell|\le100+72=172$ and every stabilized entry has
magnitude at most two. At least $320-30\cdot4=200$ work units
remain above the reserve floor. Pool the spare halves at 0 along a
tree, taking payments from leaves inward until empty. Redistribute
five halves to each other home, leaving at least 305 halves at 0.
Both this operation and its reversal use only reserve comparisons.

## 2a · The position and edge scans

On each of the 19 tree edges test both directions separately.
For $i\to j$ choose the setting giving the higher share to $j$.
It moves precisely when $a_i>a_j$. With gain $f=\pm1$ at the
lower numbered end, the edge debit is
$W=1+2fe\in\{-3,-1,1,3,5\}$. Each endpoint on a move receives the
other price less $W$ halves. Both alternatives clear the floor.

* Away from 0 request six payments from $i$ to a neighbour other
  than $j$. Five arrive if there was no movement. Otherwise the
  receiver gets the smaller of six and $5-W$, an even count.
* On an edge incident to 0, request nine payments from 0 to a third
  home. Nine arrive for no movement and at most eight for a move.

Repay the successful payments. Reverse the setting only if movement
was detected. This undoes the exchange and its debit. Subtracting
the two directed movement bits gives $a_i-a_j$. Integrate these
differences along the tree and set the smallest value to zero.
Call this relative pattern $b$. In a nonuniform opening its values
are 0 and 1.

**Recovering the opening.** For each edge $i<j$, find a shortest
path from $i$ avoiding $j$ to a home $k$ with $b_k\ne b_j$.
This includes $k=i$. The program checks connectivity after each
required deletion. Travel back from $k$ to $i$ and then to $j$,
at most six steps. Every home after $k$ has the other class by
minimality. Transport the class at $k$ along the path. Lend it
five extra halves per step from 0 beforehand, or use its bank if
$k=0$. The price travels with it. Every edge is fresh on this
route and all other incoming prices can meet one debit.

At the last step $j$ still has five spare halves since $j\ne0$.
Request eight payments from $i$ to a third home and let $n$ arrive.
Then $n=5-W$. The known gain at $i$ is $f=1-2b_k$, so

$$ e_{ij}=(4-n)/(2f). $$

Undo the payments, retrace the route and return the loan before
each new test. This recovers all thirty stabilized entries, including
on edges whose endpoints initially agreed. Hence $b_0=b-De$
recovers the opening relative pattern. The scan measures every
regional **change** by summing $De$ over that region.

## 2b · What fixes the offset?

Take any nonuniform binary opening $b_0$. The two alternatives
$a_0=b_0+1$ and $a_0=b_0$ have identical starting prices and edges.
For every chosen completed comparison, equal neighbours stay equal,
and unequal neighbours make exactly the same hold or swap with
the same signed gain. The affordability tests, price exchanges and
field changes coincide. Reserve and face payments therefore also
coincide. Induction covers every schedule chosen from completed
payments, including adaptive schedules with common random choices.

This equality concerns completed payment reports. Wait distributions
can differ. Even if a controller uses waits, every finite pattern of
ready and wait answers has positive probability under either opening.
Following the same finite decisions still gives identical payments.
Waiting statistics could support statistical discrimination. They
cannot give an error-free finite identification under this restriction.

Choose one unequal pair and move the higher share to the lower site.
Only the endpoint becoming single records a work answer. This is the
higher site for a double and the lower site for a vacancy. Write $h=1$
if the higher site recorded the work answer and 0 otherwise. The
[receiving instrument](../quantum/INSTRUMENT.md) fixes attendance
for every incoming hand. The code checks a wait then a completed
move on a copy of this ledger with upper reference rays. In an
ongoing test undo the move before continuing. The signed count is

$$ Q(U)=\sum_{i\in U}(b_i+h-1). $$

Use $b_0$ instead of $b$ for the opening. One independently known
opening value would also fix the offset.

### Controls

* **Ten signs each.** Begin with the higher class at
  0, 2, 3, 4, 6, 7, 8, 9, 10 and 18. Move higher shares along
  2–1–5–15, 9–2–1 and 18–9–19–5 in order. The two offset choices
  have the same scan, including eight payments at 1 on edge 1–2,
  resolving $e_{12}=2$. The meter fires at 1 for ten doubles and
  at 2 for ten vacancies. The regional change is zero in both.
  The present counts in face 0 are +4 and −1.
* **Two or eighteen.** Begin higher at 0 and 13. Go around
  0–1–2–3–4–0. Face relaxation pays ten halves on both openings,
  leaving blank edges. The attendance bit still separates them.
* **Uniform.** All vacancies, all singles and all doubles have
  identical payment scans and no eligible work meter. They remain
  uniform after every free delay. With identical hands, even the
  wait statistics agree. No absolute count follows on these cases
  without a supplied reference.

These regional totals use Duet's declared load unit and detector.
A fractional carrier, the electron charge scale and a physical
radius for a region are separate questions.
