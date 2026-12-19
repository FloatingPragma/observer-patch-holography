# A remote offer can affect a receiver on independent starts

**1 · 2a · 2b.** The [experiment](PLAN.md) puts B, M, A in
that order around a pentagon. A and B have no direct contact.
During one active write, let $z=1$ if the higher **reading** on
A–M belongs to M, $z=0$ otherwise. At B's slot with M, B records
a word $w$. Its reading of M's incoming load is
$L=\lfloor w/9\rfloor\bmod 3$. B needs only that local word
and the partner identity. The winner is checked later against the
agreed copies. The reverse comparison interchanges A and B.

**Changing the winner in M's favor can raise $L$ by one or leave it
unchanged. It cannot lower $L$.** This holds on each background with
the past and all other offer directions fixed. It gives positive
average sensitivity on ordinary random openings. It does not require
two observers to possess matched copies of different histories.

[Finite proof](Monotone.lean) · [Contact update](../../chime/sphere.py)
· [Priorities and fresh offers](../../unison_shuttle/law.py)

## Why compensation cannot reverse the response

The ballot or the previous close fixes the write's appointments
before any current offer. Each seam has one slot per end. For a
pair of total load $s$, the end with winner bit $b$ takes
$\lfloor(s+b)/2\rfloor$ and the other end takes the remainder.
The [hand and field](../../unison_loom/law.py) cannot change this
write's order or current split rule. Every legal linear extension gives
the same local words.

1. If M serves B before A, B has already recorded $L$. If A is
   first but its split with M is even, neither output changes.
2. Otherwise, changing $z$ from 0 to 1 increases M by one and
   decreases A by one. Until M's next slot, the other homes have
   exactly one missing unit somewhere. For any fixed winner both
   outputs increase weakly with the pair total. A contact away from
   the deficit leaves it alone. A contact involving it gives two weakly
   smaller loads whose sum is exactly one lower. Thus the missing
   unit remains at one endpoint. This includes any path through B
   itself. B's own load may change before it sees M.
3. If the next M slot is B, $L$ increases by one. Otherwise only
   one M slot can intervene, since each home has degree three.
   The intervening partner can carry the missing unit, or none.
   M's pair total therefore changes by zero or one. Its new load
   changes by zero or one. The next M slot must be B, whose word
   records this load **before** its own split.

In [Lean](Monotone.lean), `stays` and `path` prove the deficit
invariant for an arbitrary list of contacts outside M. The list
can include any number of visits to A or B. `ordered` proves the
bound for either remaining order and `direct` proves exact response
on the consecutive odd split. The extraction of these cases from
the cubic graph, the probability model and the statistics below
are separate arguments. To check the finite algebra from the
repository root run

~~~sh
(cd Lean && lake env lean ../model/candidate_laws/unison_thread/local_signal/Monotone.lean)
~~~

## A lower bound before seeing any history

Take the independent Gaussian offer model, with no ties. The two
opening errors on a seam have the same central shift. Their ranking
is a fresh fair bit conditional on the past and all other current
rankings. At write 1 its direction also enters link initialization,
which can affect later writes. The one-write argument never fixes
a post-launch schedule.

Define the signed prediction $x=L-1$ and the answer $y=2z-1$.
Conditional on the past and all other current directions,

$$
 E[xy]=\tfrac12\big(L(1)-L(0)\big)\in\{0,1/2\}.
$$

Here the brackets average over the one remaining bit. For the
first write, count no active opening as zero prediction. A
sufficient event for strict response is the following.

* The initial A–M total is odd. The loads 0, 1 and 2 have probabilities
  $1/7,5/7,1/7$, so this has probability $20/49$. The other defect
  type must also occur somewhere on the remaining $N-2$ homes for
  repair to start. Its probability conditional on that odd pair is
  $1-(6/7)^{N-2}$.
* M's ballot visits A then B then its third neighbor. A visits M
  first. The [ballot](../../unison/candidate.py) orders each home's
  partners by descending partner rank. The two neighbor triples
  are disjoint on this triangle-free mesh. The relative orders
  of disjoint triples in a uniform permutation are independent,
  so this event has probability $1/(6\cdot3)$.

Every other active first write has nonnegative response. Hence

$$
 E[L(1)-L(0)]\ge \frac{20}{882}\left[1-(6/7)^{N-2}\right]>0.02267
 \quad(N\ge80).
$$

With a fair guess on abstentions, first-write accuracy is at least
$1/2+E[L(1)-L(0)]/4$. This is a lower bound for the initial
opportunity. Later writes need not have any gain. No claim of
stationarity or guaranteed sample significance follows.

The sender in the test is the **A–M comparison**. There is a
one-sided variant at the first opening, whose center is zero.
Condition on the sign of A's own offer only. M wins with probability
$3/4$ when A's offer is negative and $1/4$ when positive, by sorting
the two iid symmetric offers. Thus the decrease in mean $L$ between
those two conditions is half the displayed response bound or larger.
This is a prediction for a different instrument. On later writes
the center is generally unknown. Merely exchanging two iid draws
blindly would preserve their distribution and send no such bit.

## Which evidence can be combined?

For each direction separately the statistical null gives the fresh
answer either sign with probability one half conditional on the
previous history, activation of this write and the receiver's
prediction. No effect on the measured word implies this null under
the specified randomized inputs. The factor $1+\lambda xy$ for
fixed $0\le\lambda\le1$ is nonnegative with conditional expectation
one. A single load makes $x=0$ and contributes one. The product is
a nonnegative martingale across the sequential tests. After consent
use factors of one. The stopped product has expectation at most
one, also for unbounded finite histories by truncation and Fatou's
lemma. Independent starts can follow in the specified order.

The [planned](PLAN.md) equal mixture averages six **products**.
Its probability of reaching 1,000 under the null is at most 0.001.
Across the four planned tests the union bound is 0.004 provided
each satisfies its own null calibration. No independence between
directions is needed. For a first-write field predictor assigning
probability $p$ to plus, twice the probability of the answer is
the same factor with signed prediction $2p-1$ and $\lambda=1$.
Joint use of a start's twelve ring answers requires their joint
conditional fair-bit null or the corresponding sequential condition.
Disjoint seams provide independent assignments. They alone would
not justify independence after arbitrary observation-based selection.

The previous prediction against the next bit is a timing control.
The next bit is still fair after conditioning on the past. The
consecutive odd encounters illustrate the mechanism but do not
replace the full sequence. Choosing successful routes, final
lifetimes, signs or favorable windows after seeing the response
would require another calibration.

## A possible return and its limit

There is a positive-probability two-leg opportunity even on the
ordinary opening distribution. This is an existence argument,
separate from the four scores.

* Take M vacant, its three neighbors A, B and C single, and B's
  other two neighbors single. Take a double D at least four hops
  from M with its three neighbors single. The remaining homes can
  have arbitrary loads. Such a D exists on the tested meshes.
* Choose the first ballot order A, B, C at M. At each contact
  with M or D, keep the vacancy or double there. Keep the specified
  surrounding singles unchanged at their exterior contacts. This
  is always feasible. Against another single nothing is required,
  and against a vacancy or double one fair direction preserves
  the single. The finitely many required directions have positive
  probability. M's first split is odd. B sees $L=0$. Had M won at
  A, B would instead have seen 1. Both defect types remain.
* For the next write require priorities
  $S_{MB}>S_{MA}>0>S_{MC}$. These are strict open conditions on
  three independent closing errors of full support since all three
  load differences are nonzero. B's other two priorities are zero.
  Thus B–M is first at both ends and M–A immediately follows at M.
  A sees exactly the fresh M-win bit on B–M as M's incoming load.

For a future reply experiment, B could enable an independent choice
after seeing $L=0$. A predicts this **new** direction from its own
word. In a test of natural directions, include a predictable gate
$G_t$ for the prior B reading and continued activity, using
$1+\lambda G_t x_t y_t$ on the return. The same null proof works
for that new bit. Selection on the earlier reading cannot be used
to retest the earlier bit as though still fair. A deliberate response
conditional on receipt needs its own preparation. Two consecutive
natural bits do not establish that response.

A's first comparison and return in this example are one local write
apart. B's receipt and reply are also one local write apart. The
reference increment is $\pi/(6\log 3)$ at each origin. Within-write
slots have order but no measured elapsed intervals. This leaves
no positive lower bound on propagation time or range from the
two spans alone.
