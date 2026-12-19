# A finite bound on a directed circulation

**1 · The condition to check.** Fix a simple path of $m>0$ primal edges
from corner $v_0$ to $v_m$. Each edge crosses one contact between homes.
Take its signed transfer from the two transaction words. Include every
transfer, including strict repairs. Use the same path and orientation
throughout. The theorem requires the actual signed total over each block.
It gives no guarantee that a block occurs, recurs or survives consent.

## 2a · What a receiver can predict

In the [central balance](../../unison_loom/BALANCE.md) the two incident
rings contribute their signed loop terms. Orient the corner rings
consistently on the sphere, reversing both the trace sign and its
incidence column wherever necessary. On each path edge choose the
sign of the electric signal and transfer so the loop term is the
forward difference. For degree $d_v$ and ideal loop $W_v$, put

$$
Z_v=\frac{2\Im\operatorname{tr}_3 W_v-3\Im\operatorname{tr}_2 W_v}{5},
\qquad q_v=\frac{2}{d_v}Z_v.
$$

Write $S_t$ for the sum of signed electric signals after $t$ active
writes from the chosen start, $J_t$ for the signed sum of transfers
on the next write. The interior differences cancel, giving

$$
S_{t+1}-S_t=J_t-(q_{v_m,t}-q_{v_0,t})\ge J_t-C,\qquad
C=\frac{24}{5d_{v_0}}+\frac{24}{5d_{v_m}}.
$$

Unitarity bounds the two imaginary traces by 3 and 2 in magnitude,
so $|Z_v|\le12/5$. Two degree-five ends give $C=48/25$. Two degree-six
ends give $C=8/5$. These bounds apply to the ideal signals. Individual
noisy loop readings can exceed them.

For $n>0$ suppose every successive complete block of $n$ writes has
total $J$ at least $ng$, with $\delta=g-C>0$. At $t=kn$,

$$
S_t\ge S_0+\delta t,\qquad K_t\ge\frac{S_t^2}{12m}.
$$

The [action convention](../../unison_loom/ACTION.md) gives central
kinetic cost $e^2/12$ per edge of signal $e$. Cauchy–Schwarz on the
distinct path edges gives the second inequality. Square the lower
bound for $S_t$ only once it is nonnegative. Between complete blocks
add the actual remaining transfer sum minus $C$ per remaining write.
For degree-six ends, $m=5$, $g=2$ and $S_0=0$, each complete block
boundary has **$S_t\ge2t/5$ and $K_t\ge t^2/375$**.

A receiver can compare the predicted signal with the
[following opening means](../cycles/METHOD.md), or the terminal close
at consent. Under the calibrated independent errors their signed sum
has variance $3m$ for a path and cut chosen independently of those
errors, conditional on the contrasts and feedback variables. An
intervention or selection using those meters requires its own error
analysis. Earlier closes can enter the schedule.

## 2b · A finite budget test

Suppose the central cost is payable energy in a fixed unit, all other
uses are nonnegative, at most $B\ge0$ is initially available and net
additional supply is at most $Pt$ through write $t$. This requires
$K_t\le B+Pt$. At any actual complete boundary with

$$
t\ge1,\qquad \delta t\ge -2S_0,\qquad
\delta^2t>48m(B+P)
$$

the inequality fails. Indeed $S_t\ge\delta t/2$ and
$K_t\ge\delta^2 t^2/(48m)>(B+P)t\ge B+Pt$.
A budget per unit proper time needs a bound on elapsed time per write.
A driven preparation must count the controller's supply. This test
does not identify a physical energy scale or imply typical growth.

[Growth.lean](Growth.lean) checks the trace arithmetic, path sum,
block induction, kinetic bound and finite budget contradiction.

## A possible completion with the bound still visible

For the [L1 route](route.py) let $n$ now count individual **forward
writes**, including a possible last half of a two-write rotation.
The opening signal is zero. The first 36 writes give total transfer
$+1$, then each of $n$ writes contributes $+2$. Both ends have
degree six. The stored ring convention gives two positive endpoint
coefficients in the path sum. Reversing the first endpoint's ring
expresses the same sum as a difference.

**A short tail exists for every such prefix.** In the home graph
choose a nearest opposite pair at distance $d\le11$. Interior homes
on a shortest path have unit load, since either sign would give a
closer pair. Hold every optional exchange except one step of the
positive sign along that path if $d>1$. A strict meeting anywhere
already removes a pair. Otherwise the selected step succeeds and the
minimum distance drops by at least one. At $d=2$ this forces a
meeting by the end of the following write. At $d=1$ holding optional
exchanges forces a meeting in the current write. This works in any
order fixed by past feedback.

Between one write with loss and the next, including the latter,
there are at most ten optional moves in at most eleven writes.
The same holds from the start until the first loss. There are at
most eleven such intervals and eleven strict transfers in total.
Thus a completion with $r\le121$ further writes and at most
$110+11=121$ transfers exists. Each transfer contributes at least
$-1$ to the path sum. The **whole tail** contributes at least
$-121$ even if a single write has multiple transfers.

At consent $T=36+n+r$. With $C=8/5$,

$$
S_T\ge1-36C+(2-C)n-121-Cr\ge\frac25(n-928),
\qquad K_T\ge\frac{\max(0,n-928)^2}{375}.
$$

The last active reading is available after sealing. Delivery adds no
further field update. For $B,P\ge0$, take $n\ge1856$ with
$n>1500(B+158P)$. Then $K_T\ge n^2/1500>B+PT$ since $T\le157+n$.
[Lean](Growth.lean) checks **completion**, **consent**, **terminal**
and **terminalExceeds** under the stated finite inequalities. The
[route check](route.py) and nearest-pair construction supply the
combinatorial hypotheses. A budget for every history counts the
approach and tail once at their actual lengths. A physical rate per
second requires a separate bound on elapsed time. Conditioning a
meter test on the stopping time requires the selection to leave the
scored errors free, or simultaneous bounds across possible times.

### Can the modified field cost absorb this effect?

The [action estimate](../../unison_loom/ACTION.md#work-and-stability)
gives $H_* \ge (1-1/\sqrt3)(K_{\rm full}+V)$ at the actual
step $1/3$. The potential is nonnegative and orthogonal projection
gives $K_{\rm full}\ge K$. A fixed positive factor leaves the
quadratic obstruction unchanged. This also covers a common lower
bound on additional sectors by increasing the opening allowance.
Finite quantum memory by itself places no bound on a
history-dependent Hamiltonian, an external source or the clock
conversion. The separate [dilution argument](VOLUME.md) gives
the extra conditions for a growing chart.

## What rarity changes

The following probability argument concerns the ideal law with fresh
independent continuous offers, conditional on the chosen opening loads.
It concerns the true central action cost, before detector error.
No assertion about arbitrary lengths of a finite pseudo-random stream
is needed. Before each write the order is known from past data.
Specify all 120 comparison signs, including arbitrary dummy choices
at even sums. Given the past, each prescribed vector of signs has
probability $2^{-120}$. Adaptive prescriptions are allowed. For a
tail ending early the unused conditions can be dropped. The complete
event for each $n$ therefore has probability at least
$2^{-120(157+n)}$.

For every $\lambda>0$ and every $n\ge1856$ this one event gives

$$
\mathbb E[\exp(\lambda K_T)]\ge
\exp\!\left(\lambda n^2/1500-120(157+n)\log 2\right).
$$

The right side grows without bound. No addition of probabilities of
overlapping events or infinite rotation is involved.

**The mean cost is finite.** From any ongoing history on these loads
there remain at most eleven pairs. The same short completion has
conditional probability at least $p=2^{-120\cdot121}$. Iterating gives
$\Pr(T>121k)\le(1-p)^k$. Each edge has absolute increment at most
$1+48/25$ since all degrees are at least five. With zero opening and
120 edges, the total central cost is at most $10(73/25)^2T^2$.
The geometric tail gives finite polynomial moments of every positive
order. These bounds give neither a typical cost nor a deadline for
an unrestricted release.
