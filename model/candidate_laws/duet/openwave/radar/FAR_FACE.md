# Two balance reports reveal a remote preparation

**Home 12 never shares a question with the meeting at 3–4. Yet it can
infer which of two responses survived at 3 from the changing price at
8. Home 13 can independently reach the same conclusion.** This works
on the two [controlled orders](MATCHED_ORDER.md) with every displaced
and terminal answer hidden. A single price histogram is identical for
both responses. Two successive readings suffice in frequency.

[Reproduce](far_face.py) · [Stationarity](SETTLED_WORDS.md) ·
[Only the receiver's own payments](FAR_PORTS.md) · [Nearby listener](OUTSIDE_ORDER.md)

## 2a · What the observers read

Take the positive sign at 0 and the undo setting. After the meeting,
leave every offer to the free lottery and continue after settlement.
The remote receivers are on face 3 opposite face 0. No launch message,
meeting report, forwarded journal or knowledge of a distant clock enters
their test. Use these questions on each receiver's own list, counting
every question of the specified face, even if someone waits.

| Receiver | Face | Visible home | Hidden home inferred |
|---|---:|---:|---:|
| 12 or 13 | 6 | 8 | 3 |
| 12 | 2 | 7 | 4 |
| 13 | 8 | 9 | 2 |

Write $n=2Q-6$ for the surplus in halves at the visible home. Among
questions with $n=1$, how often is $n=0$ at the **next** such face
question? Do not require the next reading to have any particular
surplus before scoring. Include overlapping windows.

| Hidden home | Limiting fraction if fast (D) | If slow (T) |
|---|---:|---:|
| 3 | [.1654792, .1656216] | [.1588340, .1618064] |
| 2 or 4 | [.1655234, .1655970] | [.1588669, .1617879] |

Thus the same threshold .1635 works for all three comparisons.
These are enclosures for limiting readings on individual histories,
allowing either response at the other two homes. Both listeners on
face 6 see the same questions, so their counts are correlated.
The difference is a dependence on how often a surplus moves.
A slower acceptance gate also explains the direction of the effect.

## 1 · Bounding every hidden history

After the [full payment](FLOOR_PAIR.md) four halves circulate among
single loads. No further phase measurement mixes T and D. The passive
law is a mixture over assignments at 2, 3, 4 with D everywhere else.
At a fixed placement $x$, a funded direction $i\to j$ has weight

$$
w=2\,E[\exp((g_i+g_j-Q_i-Q_j)/16)]
$$

out of 1200. Take the expectation over the conditional score distribution
before the offer. At a known D use $\gamma$, at a known T enclose the
score between 0 and 1. At the other hidden homes allow the whole range
from 0 to $\gamma$. Use fresh extrema at every step, even separately
for each direction. These bounds allow unknown history and correlations.

For a chosen terminal score $f(x)$ between zero and one, the designated
face stops the comparison with weight 25. Before that event at most four
donors have three directions apiece, with each transfer weight at most 2.
For upper and lower continuation bounds apply

$$
V_{\rm next}(x)=
\frac{25f(x)+24V(x)+\sum_{x\to y}w_{xy}[V(y)-V(x)]}{49}.
$$

For the upper bound choose the largest allowed weight on positive
differences and the smallest on negative ones. Reverse these choices
for the lower bound. This recursion bounds the real lottery even
though hidden hands can change on an offer leaving the placement
unchanged. Assign the 25 stopping slots and the 24 possible funded
slots, padding unused slots with non-moving proposals. The remaining
1151 slots cannot move stock or stop the test. Between retained slots
allow arbitrary hidden evolution consistent with the sectors.
Equivalently, the one-proposal extremal operator mixes this recursion
with the identity with weights 49 and 1151 out of 1200. Both have the
same fixed bounds. The displayed recursion is monotone and contracts
by at most $24/49$.

The checker enumerates all 8,855 placements and 92,400 funded steps.
Start with constant bounds zero and one. It encloses rates using
128-bit intervals and performs 32 iterations with outward-rounded
integers on a scale of $10^8$. The two bounds remain valid at each
iteration. For the table use $f=1[n=0]$. By the
[consecutive report proof](SETTLED_WORDS.md), the 1,330 placements
with $n=1$ have equal limiting weight. Average the bounds over these
placements. No such weighting is assumed for the first encounter.

## 2b · A finite decision without a stationarity assumption

Start when the face first shows at least three spare halves in total.
That record proves that the full payment already occurred, since before
it there were only two. Use subsequent pairs on this face. Each of
the following protocols terminates almost surely by recurrence. The
number of selected starts is fixed. The elapsed number of local
questions is random.

* **Use the full view.** Start whenever $n=1$ and the five homes
  together hold four halves. There are 20 possible tuples. All other
  homes are at their floor. In each case the lower D probability of
  $n'=0$ exceeds the upper T probability by more than .0036. Subtract
  their midpoint from the indicator. The code lists twice the midpoint
  in units of $10^{-8}$ in ascending home order. Call D if the sum is
  positive after 1,300,000 starts.
* **Use one balance after the start signal.** Keep every $n=1$ and
  score one for a fall, zero for unchanged, .3 for any rise. Counting
  rises partly compensates for unseen stock that could come back.
  Use this score as $f$ in the same calculation. Taking the worst
  of the 1,330 initial placements gives conditional mean above .16830
  on D and below .16814 on T. Call D above .16822 after 660,000,000
  starts. The weight .3 was chosen in the analysis and checked against
  every placement.

Each score has conditional range of length one. At the next start
the previous score is known. Thus even for consecutive starts the
one-sided bounded-difference tail is at most $\exp(-2Nm^2)$ for
margin $m=.0018$ or $.00008$. Each error is below $1/4096$.
The [13-copy rule](ORDER_CLOCK.md) therefore transfers to either
protocol for the fixed positive undo setting. The grouped preparation
has no T at 3. The interchanged one has T probability above .306.
Any T call in 13 independent copies selects interchanged, with both
errors below one percent. The counts above are conservative and large.

### Check against the actual archive

Across the [26 short continuations](order_clock.json.gz), the reader
finds 663 face-6 questions, 133 adjacent pairs beginning with one half
at 8 and 24 subsequent drops to zero. Only **nine** of those 133 pairs
had the local start signal by the first question. No full four-half
view was recorded there. These stopped histories cannot estimate the
limiting frequencies or verify the finite decision. The result is a
finite prediction from the calibrated law. It concerns a comparison
at several contacts' separation on the recovered graph. A calibrated
spatial distance, a transverse wave and a flight speed remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.far_face
~~~
