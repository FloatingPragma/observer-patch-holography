# How much of the pairing can any later detector recover?

**After the controlled meeting, two clocks reach the best possible
single-run decision from the entire passive future.** In the
[balanced comparison](JOINT_SIGN.md) with the signed trail hidden
and the two displaced singles kept upper, no family of later observers
can distinguish opposite from common responses with more than
**55.75048%** success at equal priors. The limit rises to **67.63585%**
when the trail identifies the opening sign. Both bounds include
arbitrarily many later payments and changing prices.

[Calculation](signal_bound.py) · [Two-clock test](AFTER_PAIR.md) ·
[Timed release](TIMED_PAIR.md)

## 2a · What the readers see

Give either hypothesis equal probability. In each run keep the ordinary
sharp measurements at the meeting, hide their answers, then continue
the ordinary Duet lottery. The new records start just after the strict
comparison. They include any future offers and answers, even refusals,
price reports, transfers and face releases. Allow all twenty homes
to compare their lists. Exclude copies of earlier records, including
the strict setting. Each clock counts its own replies. There is no
comparison of two global times.

Use the following three preparations, with upper singles initially
in $e_4$ and a fair strict setting common to both hands.

* **Joint.** Use [the two ten-step routes](JOINT_SIGN.md), the first
  from 6 to 0 and the second from 2 to 1. For opening sign $s$ at 6,
  compare the odd turn responses $(s,-s)$ and $(s,s)$. Balance the
  two signs. The common control changes just the second travelling
  hand's odd turns. It keeps the physical loads opposite.
* **Detour.** Open $s$ at 0 and $-s$ at 2. Give 0, 2, 3, 4 reserve 3.5
  and every other home 3. Use blank seams. Move 0 to 4 and 2 to 3,
  then cancel at 4–3 without intervening holds. Use the same two
  response conventions as above. The moves consume the four spare
  halves. The strict contact leaves a fresh half each at 4 and 3.
  Face 0 alone can release one further unit. All five recipient
  choices leave the other contacts stable.
* **Prepared detour.** Keep the detour and the ordinary turns. Prepare
  each sign by the inverse of its first turn so that it arrives for
  cancellation in either $e_4$ or $e_3$. Compare a balanced pair of
  **different** inputs with a balanced pair of **equal** inputs,
  independently of the physical opening sign, as in
  [the timing experiment](TIMED_PAIR.md). This changes the preparation.
  It tests transmission of a supplied contrast.

Read the detours on the specified approved moves and meeting. Upper
readiness is independent of orientation. The [timing comparison](TIMED_PAIR.md)
accounts separately for the chance of the selected opening.
The numbers here concern the continuation from the meeting.

**Sign-blind records** erase all signed edge values and any report
identifying the opening sign. Keep initial transfers whose displaced
singles both gave 4, at 6 and 2 for Joint or at 0 and 2 for either
detour. The probabilities conditional on those moves are .905405
and .963313 respectively. Each factor is the squared modulus of the
$4,4$ entry of one turn on $e_4$, unchanged by inversion and by the
response control. These two tags precede the meeting. They leave
all exterior hands upper. The restriction avoids side information
in the former holders' later comparisons. Neither terminal tag is
used to select a run.

**Signed records** can read the written trail. On Joint the first
later report of edge 0–1 gives $-s$. On the detour the signed sum
out of 0 is $-s$ even after the face release, by the divergence
identity. The later reports can determine this sum on the stable
trail. Face 0 releases almost surely since its price is bounded,
it has positive proposal probability and all five approval chances
are bounded below. After that payment no seam changes. Joint is
already stable at the meeting.

## 1 · One bound for every passive continuation

With all loads single, every later load approval is quiet. Reserve
transfers leave hands in place. Faces may pay but cannot change
a load. Ready and wait filters preserve both the upper doublet D
and lower triplet T, as do quiet turns. There is no later sharp
phase reader. On D the ready probabilities are scalar at every price.
The complete future probability starting from D therefore ignores
its orientation. This applies to a whole word of local replies
by multiplying its successive branch operators. The reserve at
each question can depend on the entire preceding word.

A hidden 4 starts D. A hidden 0 or 3 gives, for **every** later
word, the same probability as a fair mixture of D and T started
in $e_0$ on its T branch. Cross terms disappear on tracing the
block-preserving product. Conditional on the two tags, the two
mixture choices factor. Write $X,Y$ for the resulting T or D labels,
in traveller order. Thus the probability of any later event $F$ is

$$
 \Pr_H(F)=\sum_{x,y}\Pr_H(X=x,Y=y)\,K(F\mid x,y)
$$

when the hidden exterior has the same conditional law on both
arms. In the sign-blind sample the exterior is upper, the prices
match and reversal of all seams leaves face work and its recipients
unchanged for every word. Hence the same $K$ works after pooling
the signs. In the signed sample keep $s$ in the mixture index.
Even without selecting the two displaced tags, Joint has the same
exterior law **given** $s$ under either hypothesis. Only the second
travelling hand changes. Retries at the displaced singles do not
affect the travelling upper rays. This proves the signed bound
for unselected displaced tags as well.

For any such $F$, $0\le K(F\mid x,y)\le1$. Its probability difference
is at most the sum of the positive differences of the mixture weights,
their total variation distance $V$. The same bound holds on infinite
records since the mixture gives the whole path law. With equal priors
the optimal success probability is bounded by $(1+V)/2$.

## 2b · The sharp decision and its clock error

Let $a_{s,t}$ and $b_{s,t}$ be the probabilities of tag 4 for the
first and second traveller, using response $s$ and shared terminal
setting $t$. The local angles at the two ends are opposite. The
travellers are upper and the strict sign is scalar. At fixed settings
the two outputs factor. In traveller order the **difference** of
sector tables for opposite minus common is

$$
 \Delta_{s,t} =
 \begin{pmatrix} 1-u \\ u \end{pmatrix}
 \begin{pmatrix} -v & v \end{pmatrix},
 \qquad
 u=\frac{1+a_{s,t}}2,\quad
 v=\frac{b_{-s,t}-b_{s,t}}2.
$$

Here T comes first. On the prepared detour $s$ in this formula
indexes the first input, $+$ for $e_4$ and $-$ for $e_3$.
Average over the unreported $t$ **before** taking the sum of
positive entries. Also average over $s$ first if it is hidden.
For a reported $s$ average the two resulting distances.

| Comparison | Sign-blind $V$ | Best success | Trail visible $V$ | Best success |
|---|---:|---:|---:|---:|
| Joint | .115009550 | .557504775 | .352716949 | .676358474 |
| Detour | 1/320 | .5015625 | 1/320 | .5015625 |
| Prepared detour, input independent of sign | 3/16 | .59375 | 3/16 | .59375 |

The positive cells select opposite responses as follows.

* Joint without the sign, and the prepared detour, select them
  on **different** sector labels.
* Joint with the sign selects them when the second traveller gives
  T for $s=+$ or D for $s=-$. Its detector is home 0 after the swap.
* The unprepared detour selects them on **equal** labels, even
  with the sign available.

To implement these rules apply the [price-corrected clock test](AFTER_PAIR.md#2a--a-stopping-rule-for-changing-prices)
at both receiving homes. Include every incoming question through
the 6144th local ready answer. Each error is below .000389. This
also holds through the detour release since the price is predictable
and the sector bounds hold at every question. The detour budget is
64, so a reserve never exceeds $64-19\cdot3=7$. Both clocks finish
almost surely. By a union bound success falls short of the table
by at most **.000778**, with no independence assumption. Increasing
the ready count drives the error to zero. The upper bounds are
therefore sharp for the complete future, without assuming access
to an internal label. They are calculated limits, not observed
long runs.

### Two checks on the available information

On the simple detour the two initial moves have native port 5
and the strict turn has port 1. If $m,n$ are their doublet axes,
$n_z=0$ and $n\cdot m=-1/\sqrt5$. The tag-4 difference on the first
arm is $a_{+,t}-a_{-,t}=t\sin^2(\pi/6)n\cdot m=-t/(4\sqrt5)$,
by rotating the launch axis about $m$ and then $n$. The second
difference has the opposite sign. Their product contributes
$1/320$ in absolute value after the two sector channels and
balanced averaging. Revealing both the strict setting and the
sign raises $V$ to $1/\sqrt{320}$. Retaining the setting has no
such effect on signed Joint.

On the prepared detour the two tag probabilities are
$(2\pm\sqrt3)/4$ for either setting. Squaring their separation
and dividing by four gives $3/16$. This is also the value for
the visible trail in `prepared.trail_tv`. If the first input label is
itself disclosed or fixed by the observed sign, $V=\sqrt3/4$.
The checker reports this stronger side information under
`prepared.signed_tv`. It is absent in the independent preparation.

[The checker](signal_bound.py) compares the turn probabilities to
native replays. It evaluates the decision tables by direct doublet
matrices in 160-bit interval arithmetic and checks the signs of
all decision cells. The tag sampling and charge convention are
those of [Duet](../../SPEC.md).

This bounds information on a single pairing in the named detector
family. Restricting readout to a few distant listeners can lose
more. A change of phase analyser, a second injected pair, a copy of
a terminal result or selection on a late payout changes the test.
Ordinary transfers and local memory suffice for the bound and its
saturation. Neither supplies a radiation spectrum or a calibrated
propagation speed.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.signal_bound
~~~
