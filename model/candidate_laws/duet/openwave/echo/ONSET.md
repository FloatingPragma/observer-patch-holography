# When can the first answer get back to 0?

**Four round trips via the opposite home 13 take only two questions
on 0's clock.** The observed distribution of incoming contacts already
predicts the shape of the round-trip distribution. Independent contact
selection accounts for this result without a propagation speed.

[Reader](boundary.py) · [Counts](boundary.json) · [Tests](test_boundary.py)
· [Preparation and archive](README.md) · [Field comparison](PAYMENT.md)

## 2a · Two readings of one clock

Use all 512 releases after the booked payment in the upper preparation.
Include every free question to 0 from its first, including waits. Each
home records its own participants and answers. After five neighbour
exchanges the observers can match all lists. Consecutive contacts of a
chain must share a participant who orders them. For each other home $j$
record two counts.

* $H_j$ ends at the first arrival at 0 of any chain starting at $j$.
  The first eligible meeting of $j$ can start it.
* $T_j$ ends at the first return to 0 of a chain starting at 0, reaching
  $j$, then using a **later** eligible meeting of $j$ for its reply.

Each admitted contact includes every participant. A newly received
origin can travel on the next contact. An immediate reflection during
the same meeting is excluded. For the full reading admit all questions.
For the retained reading require every participant's archived retention
mark. Both clocks count every question at 0 regardless of eligibility.
All 19 targets return in both readings on every release. The tests also
repeat the comparison after reordering disjoint events.

## 1 · Why the incoming law suffices

For either admission rule the sequence of groups and eligibility marks
is independent and identically distributed under free offers in this
preparation. In particular there are 134 reserve halves, so any one
home has at most 20. Its ready probability exceeds .6. Keeping a ready
answer with conditional probability .6 divided by its current ready
probability gives .6 after any past. The independent retention at a
contact of size $l$ admits it with probability $.6^l$.

For the calculation alone, stop the offer sequence when an outward
chain first reaches $j$. Let $F$ count questions to 0 through that
contact. $F\le n$ means reach occurs strictly before 0's $(n+1)$st
question. Before the first question to 0 nothing can carry its origin.
The rest up to the cutoff is $n$ independent blocks, each a question
to 0 followed by a geometric run of contacts missing 0. Reverse the
whole list. Each reversed block has the distribution of a run missing
0 followed by a question to 0. Reversing a chain exchanges source and
receiver. This gives exactly $P(F\le n)=P(H_j\le n)$.

After first reach, new offers are independent of that prefix. The return
leg from $j$ has the incoming law again. Thus on the continued process

$$
 P(T_j\le n)=\sum_{k=1}^n P(H_j=k)P(H_j\le n-k).
$$

The two copies on the right are independent in this calculation.
The measured $H_j$ and $T_j$ on one launch are dependent. $F$ can
depend on the order chosen for disjoint events and is only a proof
variable. The two reported times use 0's list alone for elapsed counts.

## 2a · Prediction at two questions

With $u_j=P(H_j=1)$ the earliest mass is $u_j^2$. To compute $u_j$
independently, grow the outward set from 0's first contact until the
next raw question to 0. In 240ths the weight of each pair is 6, each
pentagon 5 and all questions to 0 together 33. For retained paths
multiply propagation weights by $.6^l$. Initialize with the admitted
groups containing 0, each weighted by its propagation weight over 33.
Failure at that first contact contributes zero. For a reached set
take all groups missing 0 that meet both the set and its complement.
With total propagation weight $w$, stop with probability $33/(33+w)$
and otherwise add one group with its weight over $33+w$. This finite
recursion gives the following full predictions. The shells use
[neighbour contacts](../flight/COMPASS.md).

| Contacts from 0 | Targets | $u_j$ | Predicted count at two | Observed | SE of observed count |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | .496155 | 378.12 | 386 | 13.69 |
| 2 | 6 | .262468 | 211.63 | 205 | 19.28 |
| 3 | 6 | .134492 | 55.57 | 77 | 14.14 |
| 4 | 3 | .092625 | 13.18 | 18 | 5.95 |
| 5 | 1 | .074480 | 2.84 | 4 | 1.99 |

The descriptive standard error multiplies the sample deviation of the
per-release count by $\sqrt{512}$. The six targets in a shell share
one launch. The largest discrepancy in counts is at three contacts.
With retention the observed counts are 15, 3, 0, 0, 0. A zero count
at that precision is compatible with positive probability.

For a second check, use the first 64 replicates in each writer and
price cell to estimate the incoming distribution separately for each
target. Convolve the empirical distribution with itself. Average by
shell and compare the remaining 64 per cell. Across questions 1 to
24 the largest absolute cumulative frequency differences are .04074
or less for full and .04425 or less for retained. All runs cover this
window. These are retrospective checks on reused records. The empirical
convolution includes self-pairs, with a bias bounded by $1/256$ in
the independent identical case.

**Control.** Admit every contact for writer 1 and use retention for
writer 6. Hide the writer and mix both groups equally. The two legs
share a persistent choice. At two questions pooling underpredicts
by $(u_{\rm full}-u_{\rm kept})^2/4$, or .04143 in the nearest shell.
The largest observed difference through question 24 rises to .22890.
Unthinned unanimous approvals give .04986 or less. The independence
argument does not cover those price-dependent approvals.

## 2b · Interpretation

The earliest count is two for all destinations with positive probability.
Other homes can have arbitrarily many intervening meetings before 0's
next question. Six of the 9,728 full returns even precede 0's first
ready tick. These are opportunities in the shared order. They supply
no evidence that a coded disturbance can travel along every such chain.
OW-21 and OW-29 still require calibrated motion and an independently
detectable signal. A reference time and physical range remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.echo.boundary
python -B -m pytest -q model/candidate_laws/duet/openwave/echo/test_boundary.py
~~~
