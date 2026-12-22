# How much separating work does the earliest neutral return predict?

**At home 18 the earliest round trip to 6 takes ten ticks on the
successive holders' clocks. The least work to separate the pair to
that range is four units.** Each move of the half takes at least
one tick at its donor. The same shortest paths set the lower bound
on the signed work. This gives a contact distance on Duet L0.

[Calculation](front.py) · [Funded pair and earlier clocks](../SEPARATION_WORK.md)
· [Work bound](../FIELD.md) · [Holder clocks](../HOLDER_RATE.md)

## 2a · Join the receipts before reading the bills

Start with opposite signs at 0 and 6, other loads single, blank
edges and upper hands $e_4$. For $k=0,\ldots,4$ take the first
$k$ moves along 0–1–2–9–18. Above the floor of six halves per home
supply $k+1$ halves at 0 and one at each of the next $k$ homes.
The opening budget varies. Use the [same launch match](../separation_work.py)
for both sign assignments, including the work and phase tags at
each single left behind. A miss scores zero per opening.

The travelling sign reaches $c$ with exactly one spare half in
the whole network. Start the clock after that arrival, or at the
opening for $k=0$. Let the offers continue freely. Follow the
unique half to its first visit to 6 and then its first return to
$c$. Earlier returns to $c$ before reaching 6 are allowed. A move
or cancellation of the travelling sign before completion scores
zero. Both possible stopping events touch $c$.

Each holder counts every ready answer from just after receipt
through departure, including a ready reply when a partner waits.
Count the departure once. The next holder excludes the same payment's
receipt mark. Sum these intervals to obtain $N$. The shared
payments order the intervals. Home 6 must confirm the visit.

Write $N_*$ for the smallest $n$ with positive probability of
success at $N=n$. The table gives this probability on the live pair
conditional on the launch match, and separately per opening. The
blank comparison starts at the same two addresses with a single
spare half at $c$ and blank edges. Use like signs, or opposite
signs when nonadjacent. Neither can move on this budget. The
blank column is per such preparation.

| $c$ | $N_*$ | Work | Shortest paths one way | Live | Live per opening | Blank |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 0 | 1 | 1.40074e−4 | 1.40074e−4 | 1.40074e−4 |
| 1 | 4 | 1 | 1 | 1.81778e−8 | 5.61414e−10 | 1.96206e−8 |
| 2 | 6 | 2 | 1 | 2.18553e−12 | 1.53779e−15 | 2.74833e−12 |
| 9 | 8 | 3 | 2 | 9.75200e−16 | 1.18501e−20 | 1.53988e−15 |
| 18 | 10 | 4 | 6 | 1.02856e−18 | 1.83033e−25 | 1.94126e−18 |

These are finite model predictions. The first possible arrival
can be far earlier than the first one seen in a sample.

## 1 · Support and reversible work

Let $d$ be contact distance between $c$ and 6. The two legs each
need at least $d$ transfers. Every transfer needs a ready donor.
A shortest path in each direction with only successful reserve
offers has positive probability, so $N_*=2d$ exactly. The checker
matches the contacts to a [separate reconstruction from visits](FORCED.md).
It also inserts a ready but empty offer to the first holder. This
costs one more tick at unchanged separation. Both explicit histories
admit a retrace refunding every charged step, then cancellation
at 0–6, stable faces and delivery of all journals.

Before cancellation, net separating work equals the integer
edge cost $\sum_e e^2$. Apply the [incidence bound](../FIELD.md)
with potential equal to distance from the current vacancy. The
potential changes by at most one per edge. The original adjacent
pair contributes at most one and the separated pair contributes
$d$. Interchanging both signs reverses the required potential sign
if we keep 6 as its origin. Thus $\sum_e e^2\ge\sum_e|e|\ge d-1$.
The paid route attains
this lower bound in each row. On these preparations,

$$W_{\min}=N_*/2-1.$$

A refund is a possible continuation. The probabilities above impose
no future refund condition. Other paths can [pay different bills at
the same separation](../FIELD.md).

## 2a · Probability at the first possible count

Use weights in 1,200 lottery slots. Empty and occupied upper hands
answer ready with probabilities $p=\exp[(\gamma-3)/16]$ and
$q=p\exp(-1/32)$. Quiet turns preserve this sector. Each outgoing
transfer has weight $2pq$ and the holder's ready mark has weight
$165q$. The checker exhausts the load settings at every possible
position $x$ of the spare. Only a reversal on the last charged edge
can interrupt, or either strict setting at 0–6 when $k=0$. Faces
are stable until interruption.

Let $b_x$ be the total interrupt weight and $b'_x$ the part on
questions omitting $x$. An interrupt involving $x$ requires its
ready answer and lies in the mark weight. Sum over all
questions giving neither a mark nor an interruption. With contact
matrix $A$, the surviving move weights per step are

$$J_{xy}=\frac{2pq\,A_{xy}}{165q+b'_x}.$$

A surviving stay has weight
$(165q+b'_x-b_x-6pq)/(165q+b'_x)$. At the first possible count
all steps must move. The live probability is therefore
$(J^d)_{c6}(J^d)_{6c}$. On the blank it reduces to
$[(A^d)_{c6}]^2(2p/165)^{2d}$. The checker separately advances
both visit flags with stays and losses, finds the first nonzero
coefficient and verifies the unrestricted hit probability against
the [previous calculation](../separation_work.json).

## 2b · Limits for OW-22

On the explicit shortest paths, $c$ itself sees just two ready
replies, departure and receipt, at every separation. Its own
load-ready count can be zero. The successive holders supply the
range comparison. Its support detects contact count because the
payment rule permits exactly one edge per transfer. The
[earlier mean return times](../SEPARATION_WORK.md) fail the
linear test. A physical length calibration, identifiable conjugate
colour responses, a quantitative tension and a screening test
remain open. Duet is a candidate.

Run from the repository root with

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.front
~~~
