# How much of the message can a new payment reveal?

## 2a · A prediction from the weak pair

Use the [paper's weak block](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L540)
\(W=\mathbb C^2\). This is a supplied comparison. Neither the
[installed actuator](../../../../PORTS.md) nor a payer label says
that a released pattern carries W. In particular its antisymmetric
square is a different, one-dimensional test.

On W a half turn at gateway \(i\) gives
\(U_i=\exp(-i\pi Q_i)=-m_i\cdot\sigma\).
The twisted axes of neighbouring ports 0 and 1 satisfy
\(m_A\cdot m_B=\cos\beta=-1/\sqrt5\).
Both commands square to the identity, so any number of AABB
blocks leaves the probe unchanged. Prepare A up. In chronological
order AB gives \(S=U_BU_A\). Cancelling adjacent equal letters,
the [four words](PLAN.md) give \(S^k\) for \(k=-3,-1,1,3\) in
table order. The questions AABB and BABA give \(S^{-j}\) for
\(j=0,2\), respectively.

The Pauli product has scalar part \(\cos\beta\) and rotation
axis perpendicular to A. The final A reading thus has mean
\(c_{k-j}=\cos(2(k-j)\beta)\). For requested sign \(s\) the
probability of a correct answer is \((1+s c_{k-j})/2\).
Use \(c_0=1,\ c_1=-3/5,\ c_{n+1}=2c_1c_n-c_{n-1}\) and
\(c_{-n}=c_n\). In particular \(c_3=117/125\) and
\(c_5=237/3125\). Averaging the eight probabilities gives
**5189/6250**. [The calculation](questions.py) also multiplies
the two matrices directly. There is no fitted angle.

If the new reports distinguish at most two classes of message,
each class can decode to one pair of answers. At least two of
the four possible pairs differ from their decoded pair in at
least one place. At most six of eight answers can be right.
One class allows only four. Randomization independent of the
message and later question cannot improve either bound. Condition
on all shared randomness, apply the deterministic bound and average.
The gap to the two-class bound is **0.08024**.

## 1 · What ordinary clearance allows

**Claim.** On a fixed finite level-indexed repair v0.1 sphere let
A and B each be a fixed nonempty sequence of positive funding
batches, cleared after each batch. A batch may fund several
working registers on both lanes. Start at a common clearance
with one unit at each worker. Keep the same reciprocal contacts,
fixed priorities and ordinary service. Every worker must have a
path to the collector. No new labels, mounted devices, holds or
feedback from the old books are allowed.

There are finite common preparation and continuation lengths
\(r,s\) such that, after
\((\mathrm{AABB})^r\,w\,(\mathrm{AABB})^s\), the four choices
of \(w\) allow **at most two** distinguishable future responses.
If the first batch of A funds just one lane there is **one**.
The lengths may be increased. This is a finite mathematical
bound, subject to adequate arithmetic and journal space in a
machine run. The [measured lengths](README.md) use the actual
coverage tests instead of the worst-case bound.

**Coverage.** Work component by component on the working contacts.
Unfunded components never move. Clearance terminates because
infinitely many payments by one worker would force infinitely
many along a path to the collector by cyclic service, exceeding
the finite supply. A nonempty unsettled queue cannot persist
through two empty visits. At clearance all extra units have been
paid on. In a funded component of diameter \(D\), every block
supplies at least one unit at some fixed root. Over \(N\) blocks
a worker at distance \(d\) pays at least
\(\lfloor N/3^d\rfloor\) times. Each three consecutive debits
use every door. Thus every stretch of \(3^{D+1}\) blocks covers
every directed working contact. Call this a round.

**Fixed records.** After \(D\) rounds, label unions have spread
throughout that component. No new pair original can be written.
After another \(D\) rounds each occupied page key has reached
every worker there. The first copy at each worker is permanent,
even if two workers disagree on authorship. If the direct
reporters are active, sufficiently many further rounds give
both directions of direct payment, fix the first-door reports
and their echoes, settle offers and possible acknowledgements,
and pass Ada's credit 200 snapshot. Each reporter receives at
least once per round on their common contact. All this happens
in the common preparation. Inactive reporters stay unchanged.

**Equal counts.** Freeze that preparation and pool the message
grants at their respective sites. Each actual list of debits
remains legal with this earlier funding. The final lists have
the same number of debits at every worker. Otherwise stop one
list just before it first exceeds another final count at a
worker. That worker has received at most the other list's
incoming total, since each payer uses a prefix of its fixed
cyclic sequence. With its own debit count already at the
other final value it has at most one unit. It cannot pay.
Interchanging lists proves equality. Thus the ending doors,
per-door totals, credits and debits agree as well.

**Service and dates.** In [ordinary service](../../../../service.c)
and its [restart](../../../../continuation.py) the next lane can
still depend on the order. The restart clears the empty-visit
count. Split the four messages according to that one lane bit.
Within each class every subsequent common grant gives the same
payments and credit increments. If the first new batch funds
one lane only, the other lane can do at most one empty visit
before the same payment. This merges the two classes. No
observer reads an empty visit.

For each reporter separately, its end credit \(b\) bounds all
its old propagated dates and is held at the reporter itself.
Imagine flooring every such date at \(b\). These floored arrays
start identical. Taking a maximum commutes with flooring and
new reporter dates exceed \(b\), so the floored arrays remain
identical. After \(D\) further rounds the actual dates have
reached at least \(b\) everywhere in the reporter's component.
Elsewhere they were unaffected. Two further alternating direct
exchanges refresh the last direct dates and echoes. This proves
the claim by choosing common lengths sufficient for all components.

## 2b · Who can tell?

The comparison allows **all** workers to pool every new contact
and payload after the continuation. By induction the result holds
for arbitrary common ordinary probes, including a next probe
chosen from those new answers alone. The older append-only words,
clock histories, grant log and total number of visits do not enter
the payment rule. An observer allowed to consult the older words
can recover the message in the [actual runs](README.md). A
controller that passes on its own memory can do so as well.

The exclusion concerns a reversible, reusable A and B on one
retained probe, required to survive their own identity blocks.
It leaves transient signals, history-dependent readers, different
contact operations and other representations open. No step
identifies a particle or converts a receipt count to proper time.
