# The travelling label and the cost of a late phase reading

**After 5,407 ready ticks of a tracked sign, no later detector
comparison can distinguish opposite phases between its two blocks
by more than .001 in event probability per release.** This bound
includes all the earlier records and allows a destructive phase
detector at the end. On a persistent sign the same number of
readings, counted in ticks with every intervening wait retained,
suffices to identify a pure block with either error at most .001.

[Calculation](phase_limit.py) · [Numbers](phase_limit.json) ·
[Free mobile label](row_04/MOBILE.md) · [Late detector](LOOP.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.phase_limit
~~~

These are finite probability bounds. The two archived releases
stopped on earlier decisions and did not measure this late limit.

## 2a · Why count ready answers?

Compare the doublet D and triplet T on the same identified sign.
Follow it from holder to holder, switching on the question after a
move. A ready answer at the incoming holder counts even when another
participant waits. Include failed proposals and waits in the record.
Keep the other hands fixed at preparation. Follow the sign up to
the desired count before its first destructive reading. If the sign
is lost earlier, assign no late detection to that release.

At every holder question of price $Q$, the ready probabilities obey

$$
 d=e^{\beta(\gamma-Q)},\qquad
 p_T\le t=r d,\qquad r=e^{\beta(1-\gamma)}=.90381813.
$$

The bound holds on every common past, including arbitrary previous
turns and reserve changes. It follows from the highest triplet
score 1. Define

$$a=\frac{2\sqrt r}{1+r}=.99872302346.$$

For $p\le t$ the function
$\sqrt{pd}/a+\sqrt{(1-p)(1-d)}$ increases in $p$. At $p=t$ its
first term is $(t+d)/2$. The second is at most $1-(t+d)/2$ by the
arithmetic and geometric mean inequality. Hence

$$
 \frac{\sqrt{pd}}{a}+\sqrt{(1-p)(1-d)}\le 1.
$$

This is a bound for each question **before** the next answer is
known. We can charge the factor $a$ only to ready ticks, retaining
every wait. For a constant price and $p=t$ the overlap through
the first ready answer sums a geometric series,

$$
 \frac{\sqrt{td}}{1-\sqrt{(1-t)(1-d)}} .
$$

It tends to $a$ as both rates go to zero, even though the factor
per question tends to one. The executable checks the native
probabilities at seven prices and the two directions of the
likelihood test below. Equalizing the readiness rates gives
$a=1$ and removes the strict bound.

## 1 · From local clock answers to all later comparisons

Write $P_T(h),P_D(h)$ for the probabilities of a common fine prefix
for the two pure input blocks. At a branch, multiply their geometric
mean by $a^{-n}$ where $n$ is the accumulated holder count. The
sum of the weights of its children cannot exceed that weight.
This is the preceding inequality on a holder question. Refining
an answer into peer and detector records cannot increase the sum
by Cauchy–Schwarz. The same argument holds on questions of other
homes at no tick cost. Stop each prefix at the nth tick before
destruction. Truncate at any finite number of proposals and then
increase the truncation. Thus

$$\sum_h \sqrt{P_T(h)P_D(h)}\le a^n.$$

Take the two preparations $(u+v)/\sqrt2$ and $(u-v)/\sqrt2$ for
unit vectors $u$ in T and $v$ in D. Before destruction their
prefix probabilities agree. On each fixed prefix their two
transported components are orthogonal, by the [block argument](CARRIED_CURRENT.md).
The difference of the two unnormalized density operators is the
sum of the cross term and its adjoint. Its half trace norm equals
$\sqrt{P_T(h)P_D(h)}$. No subsequent detector event can change
probability by more than this amount on that branch, even with the
full prefix used to choose the test. Sum over the prefixes.
The same bound applies to arbitrary relative phases on the
travelling hand alone, with equal input weights. Unequal weights
can only lower the bound.

In particular a selected subensemble with common selection
probability $b$ can have conditional contrast $c$ only if
$b|c|\le a^n$ when selection precedes the final readout. This is
why exact phase comparisons on [rare matched histories](CENTRAL.md)
are compatible with declining sensitivity per release.

## 2b · The complementary prediction for the label

Use the [mobile panel](row_04/mobile.py) likelihood $L$ for D
against the upper envelope of T. Multiply it by $d/t$ on ready
and by $(1-d)/(1-t)$ on a wait. Under T the conditional mean
multiplier of $\sqrt L/a^n$ is largest at $p=t$, since the ready
multiplier exceeds the wait multiplier. Under D use
$1/(\sqrt L\,a^n)$. Both conditional means are at most one by
the same inequality. Use any panel whose membership is chosen
before its answer. Here $n$ counts the panel's own incoming ready
answers, with prior waits in $L$.

On a recurring preparation where that count is reached almost
surely, compare $L$ with one at fixed count $n$. Either error
probability is at most $a^n$. For the earlier stopping rule with
thresholds $1/1000$ and $1000$, the probability of still being
undecided by tick $n$ is at most $\sqrt{1000}\,a^n$. At 8,110
panel ticks this is below .001. The renewal of visits follows
from the [separate motion proof](row_04/MOBILE.md).

This result uses no maximum price or external time. It concerns
coherence between T and D on one tracked sign. A phase within T,
phase carried jointly by several hands or a newly generated
coherence after a terminal readout is outside the bound. It does
not exclude a massive mode in a different effective description.
