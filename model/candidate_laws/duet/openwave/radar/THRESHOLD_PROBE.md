# Can cancellation alone power a distant move?

**Yes. An initially immobile sign at home 13 spends the entire
transferable output of a pair at 0 and 1 on its first step. Its
first step back refunds the same amount. Both occur almost surely.**
No participant has spare reserve at launch. This distinguishes
usable work from a signal that only changes a clock reading.

On average the first step takes **between 3,228 and 3,233 questions
at 13**, including waits. Its chance of going to home 12 is between
.33109 and .33138. The bounds include every source outcome.
These are mathematical predictions on [ordinary Duet](../../SPEC.md).
The [checker](threshold_probe.py) also verifies 24 supported native
records, with no estimate of frequency from those examples.

[Receiving two halves](../OUTGOING.md) · [Earlier pre-funded motion](../POLARIZATION.md)
· [Independent price calibration](../PAIR_ENERGY.md)

## 1 · The energy threshold

On the complete 20-home sphere give 0 and 1 opposite signs. Give
13 either sign independently. A sign means a double or vacancy.
All other homes start single. Use blank edges, reserve 3 and hand
$e_4$ everywhere. Release to the ordinary lottery from the start.

1. Any odd move on a blank edge needs a spare half at each end.
   Even an odd hold is blocked when its alternative would cross the
   floor. Only 0–1 can change a load. This comparison succeeds
   almost surely. Both signs disappear. They give up two units,
   one retained on the edge and one available as a half at each end.
2. Until the first step at 13, only payments can move the halves.
   No face can pay from a single written edge. For the step to $j$,
   13 and $j$ must hold one half each. The two halves can reach
   every placement by transfers along the connected graph. Approval
   probabilities are uniformly positive at these bounded prices.
   From each placement a finite sequence of offers can fund and
   trigger the step. Finitely many placements give a common positive
   chance in a bounded block, hence a finite mean wait.
3. The two reserves drop from 3.5 to 3. The sign survives at $j$
   and its new edge costs one. No other reserve remains. Two written
   edges cannot pay a face. From $j$ only the edge back to 13 can
   fund a move, and the return refunds a half to each participant.
   The same argument applies again after that first refund, allowing
   arbitrary later hands. No sign goes farther than a single step
   from 13 on this opening.

Without the pair, a sign at 13 and zero or one spare half anywhere
never moves. A tag that merely changes approval rates cannot overcome
that threshold. Supplying two halves at 0 and 1 to a sphere with
the same probe **can** reproduce the paid motion. In particular,
start that control with upper hands and compare with the upper
history after cancellation below. The static 0–1 edge is irrelevant
to the payment process. A receipt at 13 alone need not identify its
source. Reversing the pair reverses the static writing and leaves
the first-step probabilities unchanged.

## 2a · Two clocks on one observer

Home 13 first counts **all** its own questions through its first
departure. For a second measurement it counts the following subsets
of its own ready ticks, including a ready tick if its partner waits.

* Outward, count load questions on which both incoming reserves
  are 3.5. Count either setting and include the move.
* From that move to $j$ through the refund, count every load question
  with $j$ on which 13 answers ready. Again include both settings.

Write $\gamma=(3+\sqrt5)/2$ and $p(Q)=\exp((\gamma-Q)/16)$.
At each outward mark the partner still has an upper hand. All of
12, 14 and 18 have only experienced readiness and quiet or holding
turns within that block. Upon the move $j$ receives the original
upper hand of the sign. It remains upper until refund. Even if
the displaced single at 13 has a different response, conditioning
on **13's** readiness leaves the partner's probability unchanged.
The setting is fair, independently of both replies. Thus the
two marked counts are geometric on $1,2,\ldots$ with parameters

$$
a=\tfrac12p(3.5)=.47318443\ldots,\qquad
b=\tfrac12p(3)=.48820491\ldots .
$$

The return count has this same law conditional on the whole
first departure record. No selection on the work or phase labels
is needed. Using the independent neutral price slope
$\beta=1/16$, the two hazards give $\log(b/a)/\beta=1/2$,
the partner's share in work units. Observer 13's own reserve
drops by the other half. Matching the two signatures checks
both changes at the same move. The different opportunities
for these ticks matter. A raw ratio of elapsed question counts
would not measure the price.

## 2b · The shared path and the earliest arrival

Every payment can be matched by both endpoints, with waits retained
in each endpoint's list. At the first departure the two spendable
halves can be traced back to the strict event. Even if halves
coincide, their joint flow decomposes into two paths and possible
cycles. The minimum number of paid transfers is

$$
\min_{s=0,1}\{d(s,13)+d(1-s,j)\}=8
$$

for each $j$ in 12, 14 and 18. Here $d$ is contact distance.
One possible route is 1→2→9→18→13 and 0→4→7→17→12.
Other choices for the second path are 0→6→15→10→14 and
0→4→3→8→18. The checker follows each pair of paths with a
move and refund for both source signs, both source settings and
both probe signs. It verifies positive detector branches.
On these records the incoming payment and departure are the
first two questions at 13. Earlier departure is impossible.
Eight paid transfers therefore do not impose eight ticks at the
receiver. No global proposal count is used as elapsed time.

## 2a · The first-step distribution

It is useful to compute a reference profile first. On the strict
event, the upper inputs receive a common joint phase and local
turns. Each home records phase 4 with probability $(2+\sqrt3)/4$,
independently of the other, the setting and the preceding wait.
When both do, every hand remains in the upper doublet D until
the step. The table gives the probability of having **already
stepped** at the indicated question of 13, starting at opening
even if 0 and 1 have yet to meet.

| Questions at 13 | Both strict tags 4 |
|---:|---:|
| 128 | .001244 |
| 512 | .084180 |
| 1,024 | .227413 |
| 2,048 | .452320 |
| 4,096 | .724790 |

These numerical values evaluate the following finite recurrence.
Use one row before cancellation and the 210 unordered placements
of two halves on 20 homes, allowing a common holder. Measure offer
weights in units of $1/1200$. A question touches 13 with weight
$\lambda=165$ from three edges and three faces. The pre-meeting
row moves to $\{0,1\}$ at rate $26p(3)^2$. A directed transfer
from a nonempty donor $u$ to a neighbour $v$ has rate

$$
2p(3+n_u/2)p(3+n_v/2),
$$

where $n_i$ counts spare halves. A donor with two halves still
sends only one. Split these transitions into row generators $L_0$
and $L_1$ for offers missing and touching 13, subtracting outgoing
rates on each diagonal. The strict comparison belongs to $L_0$.
The exit matrix $R$ has three columns. Only row $\{13,j\}$ can
exit to $j$, at rate $13p(3.5)^2$. Summing over the intervening
unobserved proposals gives, for one question at 13,

$$
K=(\lambda I-L_0)^{-1}
(\lambda I+L_1-\operatorname{diag}(R\mathbf1)),\qquad
H=(\lambda I-L_0)^{-1}R .
$$

Starting in the pre-meeting row, $K^m\mathbf1$ gives survival
through question $m$ and $(I-K)^{-1}H$ gives the final direction
probabilities. The mean in this reference is 3,229.8423 questions.

### Including the unobserved source answers

After averaging the native strict tags, each source home is in
the triplet T with weight $\tau=(2-\sqrt3)/8$. In fact the two
other possible tags give equal and opposite superpositions of a
triplet and a doublet vector. The off-diagonal parts cancel.
The joint branch weights factor because the incoming hands are
upper and the strict sign is global. Until the first step,
the subsequent record law is a mixture over these four sector
patterns. The reference calculation applies to the entire DD term.

For T the score lies between zero and one. On every eligible
transfer replace $p(Q)$ there by an unknown in
$[e^{-Q/16},e^{(1-Q)/16}]$. Allow this choice to vary arbitrarily
with prior records. The source rate before cancellation and the
exit rates remain exact. We bound the mean question count and
the probability of direction 12 separately. For a value vector
$V$ on the transient rows use the residual

$$
c+\sum_y r_{xy}(V_y-V_x)+\sum_j R_{xj}(g_j-V_x).
$$

Use $c=165,g=0$ for the count and $c=0,g_j=\mathbf1_{j=12}$
for the direction. For the upper bound maximize each transfer
term by choosing the larger rate when the difference is positive
and the smaller otherwise. Reverse the choices for the lower bound.
The checker finds trial values numerically and verifies the
extremal residual on **every** row with interval arithmetic at
128 bits. No assumption that a triplet keeps a fixed score is
used.

If the mean residual magnitude is below $\epsilon=10^{-8}$,
sum the conditional inequalities to exit. Each proposal adds
$165/1200$ questions in expectation while active. Thus the
upper initial value divided by $1-\epsilon/165$ is an upper
bound, and the lower initial value divided by $1+\epsilon/165$
a lower bound. This gives fewer than 4,000 questions in mean
in each pattern. The direction residual bound $10^{-11}$ therefore
costs at most $4000\times10^{-11}/165$ in probability.
Average these bounds over the four patterns.

| All releases | Mean questions at 13 | First step toward 12 |
|---|---:|---:|
| Duet | (3228, 3233) | (.33109, .33138) |
| One-half cap | (3306, 3311) | (.33185, .33211) |

The control changes just one transfer condition. A receiver
already holding a spare half refuses the next half. The two
halves remain distinct in location. This leaves the local move
threshold and both marked clock laws unchanged and gives a
disjoint prediction for the first-step wait. The direction in
Duet also differs from a uniform choice among the three neighbours.

**Scope.** Free neutral payments originating in a recorded cancellation
can lift a distant mobile sign over a measured threshold. They still
admit an account as ordinary transport of reserve. Neither a transverse
radiation mode nor its propagation speed, particle mass or electrical
charge follows from this comparison.

Run from the repository root with
<code>python -m model.candidate_laws.duet.openwave.radar.threshold_probe</code>.
