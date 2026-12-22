# What can home 8 hear in five questions?

**One bit from a neighbour who took no part in the launch or meeting
distinguishes the two hold orders in probability.** Using its first
five questions, 8 reports a hit with probability below .03711 for
the grouped preparation and above .05514 for the interchanged one.
The [26 existing releases](ORDER_CLOCK.md) give two hits in each
group. They do not resolve the predicted difference.

[Calculation](outside_order.py) · [Same preparation](MATCHED_ORDER.md)
· [Clock at the meeting](ORDER_CLOCK.md)

## 2a · One local decision

Use the controlled positive opening and undo setting of
[the clock experiment](ORDER_CLOCK.md). Keep every retry, displaced
single and terminal outcome. The grouped word at 0 is $A^{13}B^{13}$,
the interchanged word $A^7 B^6 A^6 B^7$. After cancellation on 3–4
the ordinary lottery continues. **No preparation offer touches 8.**
Its list starts with its own first question. There is no trigger from
3 and no search for a cancellation record.

Look for the first two-home question between 8 and 3, either a load
or a reserve offer. Report one if it comes by question five, 8 itself
answers ready and the proposal is deferred because someone waits.
Report zero otherwise, including when 8 waits or no such pair occurs.
Stop at the first such question or the deadline. An approved comparison
with an empty donor counts as approved. This uses the ordinary joint
disposition. Hiding that disposition would change the detector.
The listener receives no list from another home, partner reply field,
price, phase answer, hold setting or elapsed time.

For independent copies of one unknown preparation, call it
interchanged when the hit count reaches the given threshold.

| Questions per copy, at most | Grouped upper bound | Interchanged lower bound | Copies | Threshold | False alarm below | Miss below |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | .00996 | .01676 | 6400 | 84 | .00835 | .00842 |
| 5 | .03711 | .05514 | 3000 | 137 | .00903 | .00891 |

These are sufficient counts from binomial tails evaluated with
160-bit interval arithmetic. The two rows are separate decision
rules. The longer one retains every opening, even those with no
encounter. A question can be a wait. Thus these deadlines use at
most one and five of 8's ready ticks respectively.

## 1 · Why the unseen history cannot erase the contrast

The [strict turn and sector calculation](ORDER_CLOCK.md#1--why-the-error-is-bounded)
gives 3 an upper doublet D with certainty in the grouped case.
In the interchanged case the lower triplet T occurs with probability
.30616727, initially on its score-zero ray. The checker recomputes
this weight directly from the two turn words. The sector mixture
reproduces all future passive records. No assumption about the
later sector at 2 or 4 is needed.

All loads stay single. Home 8 stays upper. Its opening price is 3,
and the price at 3 starts at 3.5. The only possible face release
is one unit on [face 0](TIMED_PAIR.md), which excludes 8.
Let $r=e^{-1/32}$ and $p=e^{(\gamma-3)/16}$. At price 3.5 the ready
probabilities on D, the highest T score and the ground ray are
$d=pr$, $t=e^{-5/32}$ and $g=e^{-7/32}$ respectively.

Let $J$ be the index of the first 3–8 pair on 8's list. Of 1200
proposal slots, 165 touch 8 and 30 are that pair. Thus

$$
 w_j=\Pr(J=j)=(135/165)^{j-1}(30/165).
$$

Conditional on $J=j$, there are $j$ gaps before successive
questions at 8. Each gap, including the initial one, has mean
$w/165$ proposals of any specified class of $w$ slots avoiding 8.
The intervening $j-1$ local questions are uniform among the 135
other slots. These are sums over the lottery. No observer counts
proposals elsewhere.

Write $p_8,p_3$ for the two conditional ready probabilities just
before the shared proposal. Their answers factor at fixed history
and sectors. A hit then has probability $p_8(1-p_3)$. The following
bounds keep the effects of changing prices without assuming
independence between the prices.

* **Grouped upper bound.** Before $J$, a rise at 3 can only come
  from a face-0 award to 3 (5 slots) or an incoming half from 2 or
  4 (4 slots). Ignore the affordability and approval restrictions
  to bound their counts from above. An extra whole or half unit
  reduces the ready factor by at most $1-r^2$ or $1-r$, relative
  to the starting rate when decreases are ignored. Also $p_8\le p$.
  Hence the conditional hit probability is at most

$$
 U_j=p\left[1-d+d\,j\{5(1-r^2)+4(1-r)\}/165\right].
$$

* **Interchanged lower bound.** Before the first 3–8 pair, the
  only turn that can move 3's ground ray is a 2–3 load. The 3–4
  port is axial on that ray. The ready and wait effects are
  diagonal there. The probability of **no** 2–3 load in all gaps
  is $(165/191)^j$, since that pair has 26 slots. This event
  concerns addresses alone and is independent of the initial
  sector. With the price held at its starting value for this
  estimate only, the mean readiness at 3 is bounded above by

$$
 f_j=d-.306\left[d-t+(165/191)^j(t-g)\right].
$$

Here the score distribution can evolve with the actual prices.
The estimate evaluates that distribution at the reference price.
The correction for a lower price at 3 is at most
$d(r^{-1}-1)$ per outgoing half, with 4 possible slots to 2 or 4
and a floor of 3. At 8 the loss in readiness is at most $p(1-r)$
per incoming half from 17 or 18, together 4 of the other 135
local slots. Using $p_8(1-p_3)\ge p(1-p_3)-(p-p_8)$ gives the
conditional lower bound

$$
 L_j=p\left[1-f_j-d(r^{-1}-1)4j/165-(1-r)4(j-1)/135\right].
$$

Sum $w_jU_j$ and $w_jL_j$ through the stated deadline. Every
unseen payment is allowed. Even the change of price at 3 caused
by the face release is included.

## 2b · Controls and limits

The first ready bit at 8 alone has the same probability $p$ in
both preparations. The extra information comes from the joint
comparison. For the first-question rule there cannot have been
any payment to 8 before the comparison. Replacing the interchanged
word by [the full-cycle control](MATCHED_ORDER.md) restores the
grouped prediction, since the extra turns give the identity.

The reader checks the [archive digest](order_clock.py), verifies
that the first five questions exist in all 26 lists and reads
each from the beginning. First-question hits were 1/13 and 0/13.
Five-question hits were 2/13 and 2/13. The table gives predictions
for fresh copies, with the controlled start and the ordinary free
continuation. The controlled start matters here. If 8 can be
addressed during the launch, starting its list at a later unseen
meeting would require a separate comparison.

Home 8 is adjacent to 3. This is a local consequence of the
pairing on a shared contact. It gives neither a speed nor a test
of a radiative mode at long range.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.outside_order
~~~
