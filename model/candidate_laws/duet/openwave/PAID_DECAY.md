# What does a late payment reveal?

**A freely moving half-unit of reserve does not preserve a fixed
phase contrast in new reports.** With one half released from 0,
a phase comparison on 0, 4 and 6 can change *which* contact first
receives it. After 600,000 questions of any one fixed home, the
absolute probability difference for any fresh binary test is below
$8.84\times10^{-19}$ on this preparation.

**A different contrast survives a strict cancellation.** Observers
2 and 5 still receive a half from 1 more often in one arm of the
experiment. They also pay 1 more often by exactly the same amount
in the limit. The local class of clock left at 1 explains both
differences. The signed mean in each arm tends to zero.

The [strict phase test](PAID_STRICT.md) uses this same bound
on a different preparation. A [payment detector](PAID_STREAM.md)
can recover the persistent clock types from one continuing history.

[Calculation](paid_decay.py) · [Receipt](paid_decay.json) ·
[Duet](../SPEC.md) · [Floor comparison](QUIET_DECAY.md).
From the repository root run
`python -B -m model.candidate_laws.duet.openwave.paid_decay`.
The numbers are probability calculations with finite error bounds.

## 2a · Which report and which clock?

Use L0 with all loads single, stable signed seams, and $M=1$ or 2
reserve halves above the floor, distributed in any way. Run the
ordinary lottery. One home $h$ counts either all its questions or
just its ready answers (ticks). Discard everything through its $n$th
mark. Score a test from fresh answers, settings, incoming and outgoing
ledger readings and matched contacts. The next payment direction,
the next price and a joint test over several contacts are examples.
The test can be arbitrarily long. Count every run and exclude old
answers, predecessor references and version numbers that identify
the discarded history. Conditioning on a rare later selection needs
its own denominator bound.

One useful score is the change in $h$'s reserve on a specified edge
at the next mark. It lies in $\{-1/2,0,1/2\}$ with the sign of
the transfer. For ticks, every earlier local wait since the previous
tick blocks the payment. Thus this score also measures net reserve
on the edge over that tick interval. It has range one in the native
work unit and satisfies the same contrast bound as a binary test.

### One half and three triplets

In the [directed launch](paid_launch.py), 0 has the half, 4 and 6
start in $e_0$ and 0 starts in the score-one plane. All remaining
hands are upper doublets. Vary the launch at 0. Choose $h=0,4$ or
6, or a fixed outside listener. After ignoring $n$ local marks, the
following bounds hold for **every** pair of launch rays.

| Marks $n$ | Questions | Ticks |
|---:|---:|---:|
| 600,000 | $8.84\times10^{-19}$ | $2.71\times10^{-19}$ |
| 800,000 | $3.30\times10^{-25}$ | $6.77\times10^{-26}$ |
| 1,200,000 | $4.61\times10^{-38}$ | $4.24\times10^{-39}$ |

For a new direction test at 0, score the next outgoing payment
from 0 as $+1$ to 6, $-1$ to 4 and zero to 1. Its range is two,
so double the bounds. A half elsewhere can return, since each
edge on any path to 0 has positive transfer probability bounded
below. A finite sequence of moves ending in a payment from 0
has a uniform positive chance in a bounded number of proposals,
so this test terminates almost surely. The clock here stays at
0 even when its reserve leaves. The identity of the first payment
at launch can remain in the old journals.

### Two halves from the last cancellation

Use [the two outside clocks](TWO_CLOCKS.md). Prepare a vacancy
at 0 in $e_4$ or $e_3$, a double at 1 in $e_4$, and singles elsewhere.
Start 2 and 5 at $e_0$, all other hands at $e_4$, all prices at 3,
and all seams blank. Require the first question of both 0 and 1
to be their common strict cancellation ($R$). For each $h=2,5$
separately require its first question to be a load with 1 after
that cancellation ($F_h=1$), accepting all replies. Begin counting
further marks at $h$ from this shared event. At its next mark after
$n$ discarded marks, score receipt of a half **from 1**.

| Clock at $h$ | Late $e_4$ | Late $e_3$ | Difference | Per opening, zero on misses |
|---|---:|---:|---:|---:|
| Questions | .0009372934 | .0008903558 | .0000469375 | .0000005473 |
| Ticks | .0010882689 | .0010337709 | .0000544981 | .0000006354 |

The first two columns condition on $R,F_h=1$. The values are limits,
rounded here. At 600,000 further marks the conditional probability in
each arm differs from its exact limit by less than $10^{-14}$.
[Rerunning the strict instrument](two_clocks.py) gives
$\Pr(R)=(13/125)e^{2\beta(\gamma-3)}$ and
$\Pr(F_h=1\mid R)=(50/67)(26/165)$ in both arms. Their product
converts the difference to the last column. Counting a payment
**to 1** gives the same limits. In contrast, the next local
ready probability after late ticks agrees between the arms.

## 1 · Reference weights and the stopping identity

Fix the block pattern $\omega$ of triplets $T$ and doublets $D$.
A $D$ hand has a scalar readiness effect at every price, so one
can trace out its direction while retaining its answers. The
[block argument](QUIET_MEMORY.md) still holds. Filters, payments
and quiet turns preserve every block. Mixtures of patterns can
therefore be treated conditionally, including correlations with
prices. Within a pattern the operators of interest are indexed by
the location counts $x=(x_i)$ of spare halves and act on the
remaining $k$ triplets. The placements are unordered, numbering
$N=20$ or 210. Set

$$
B=\operatorname{diag}(1,e^{-\beta},e^{-\beta})/Z,\quad
Z=1+2e^{-\beta},\quad b_1=e^{-\beta}/Z,\quad
\sigma_x=B^{\otimes k}/N,\quad t=e^{-\beta/2},\quad \beta=1/16 .
$$

Write $u_T=3e^{-3\beta}/Z$ and $u_D=e^{(\gamma-3)\beta}$ for
the two mean ready probabilities at the floor in this reference.
At home $i$ in placement $x$ these become $u_{\omega_i}t^{x_i}$.
A ready output on $T$ is scalar. Both-ready filters on a reserve
contact depend only on the **sum** of its prices. The reverse
payment from the new placement exactly replaces the forward output.
Hence $\sigma$ is invariant on summing all proposals, by
[stationary reciprocity](CIRCULATION.md). Equal donor weights matter.

Let $r=11/80$ and $\bar\chi=\mathbb E_x t^{x_h}$ under uniform
placements. The reference output of proposals that mark $h$ is
$a\tau$, with $\tau$ normalized. For questions $a=r,\ \tau=\sigma$.
For ticks $a=r u_{\omega_h}\bar\chi$ and $\tau_x$ is
$\sigma_x t^{x_h}/\bar\chi$ with $B_h$ replaced by $I/3$ if $h$
is in $T$. This is [the marked weight](TWO_CLOCKS.md) since the
reverse of a payment marking $h$ also marks $h$.

Let $\Phi$ pull an effect $X$ back through all proposals up to and
including the next mark. Put $Y=\Phi X$. Each proposal has mark
probability at least $r e^{-4\beta}$ on every history. The resulting
map preserves the $\tau$ mean. In each branch $A:x\to y$ put $Z_y=X_y$
for a mark, $Z_y=Y_y$ otherwise. Including proposal amplitudes in $A$,
the [sum of squares](QUIET_DECAY.md) on this direct sum is

$$
a(\|X\|_\tau^2-\|Y\|_\tau^2)
=\sum_{x,A:x\to y}\|Z_y A-A Y_x\|_{\sigma_x}^2,\qquad
\|F\|_\sigma^2=\sum_x\operatorname{Tr}(\sigma_x F_x^\dagger F_x).
\tag{1}
$$

Indeed $\sum_{A:x\to y}A^\dagger Z_y A=Y_x$ by the first proposal.
The squares of $Z_yA$ sum to
$a\|X\|_\tau^2+\|Y\|_\sigma^2-a\|Y\|_\tau^2$.
The cross terms and last square supply $-\|Y\|_\sigma^2$.
All offers enter this identity, including misses.

## 1 · Two independent lower bounds inside the sum

Use the $B^{\otimes k}$ norm on hand effects at one placement and
uniform averages over placements. Let $V_x=Y_x-y_x I$ with
$y_x=\operatorname{Tr}(B^{\otimes k}Y_x)$.

**Load contacts.** At each $x$, the [two nonaxial projections](QUIET_DECAY.md)
give a contribution at least $H\mathbb E_x[g_x\|V_x\|^2]$ to (1).
Here
$$
H=\frac{13}{1200}(1-|c|),\qquad
c=\frac{(13-\sqrt5)/18-b_1}{1-b_1}.
$$
Varying the price changes the ready and wait filters. It preserves
the two score subspaces and both turning rays. To check the new
local inequalities, use the same interval certificate at each
ordered pair $Q_i=3+i/2,Q_j=3+j/2$ with $i+j\le2$. In the receipt
the keys give twice these prices. For mixed edges list the triplet
first in the price key, even when the doublet ticks. The first
site of a $TT$ tick is the listener. Averaging both turn signs
allows reversing the endpoints. Check both ports separately
against the native branch matrices. All 30 certificates pass,
including the different diagonal weights in the marked term.

| $M$ | Any question or $D$ tick, $g_Q$ | $T$ tick, $x_h=0$ | $T$ tick, $x_h>0$ | Effective $T$ tick, $g_*$ |
|---|---:|---:|---:|---:|
| 1 | .00316 | .00295 | .00234 | .00291 |
| 2 | .00275 | .00275 | .00190 | .00265 |

The first three numerical columns supply $g_x$. Edges missing $h$
use the question bound, obtained by allowing a free common output
in their least-squares minimization. The last column uses the
position comparison below.

**Reserve contacts.** On one edge hold the outside placement fixed
and put $s=1$ or 2 halves on its ends in total. The $s+1$ divisions
are indexed by the count at the first end. Restrict (1) to both
ready. As a function of the input division $i$, the donor lottery
has matrix $P$ with rows giving output division $j$,

$$
2P_1=\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
2P_2=\begin{pmatrix}1&1&0\\1&0&1\\0&1&1\end{pmatrix}.
$$

A blocked direction stays at its endpoint. All these branches
agree on whether the mark occurs. Removing the lottery weights,
the common both-ready operator $A$ has
$A^\dagger A\ge e^{-(6+s/2)\beta}I$. This uses the exponential
factorization also for a mixed edge. The $D$ factors can be taken
as the corresponding scalar ready amplitudes.

Minimizing over a separate unrestricted vector in place of $Z_jA$
for each output, and writing $U_i=A Y_i$, gives

$$
\sum_{i,j}P_{ij}\|Z_j A-A Y_i\|^2
\ \ge\ \langle U,(I-P^2)U\rangle
\ \ge\ \frac1{2s}\sum_{i=0}^{s-1}\|U_{i+1}-U_i\|^2 .
$$

The minimizing vectors are the column averages since $P$ is
symmetric and stochastic. The nonconstant eigenvalues are zero
for $s=1$ and $\pm1/2$ for $s=2$, so $I-P^2\ge(I-P)/s$.
Multiply by $1/(300N)$ for the reserve edge proposal and placement
weights. Each elementary move between placements is counted once
as an undirected edge. The resulting contribution is at least
$w\,\operatorname{Var}_x(Y)$, where variance uses the hand norm and

$$
 w=\frac{e^{-(6+M/2)\beta}}{600M}\frac{3-\sqrt5}{M}.
$$

Here the placement Laplacian with unit edge weights has gap at least
$(3-\sqrt5)/M$. For one half the code checks connectivity and the
integer polynomial $L(L-2I)(L-3I)(L-5I)(L^2-6L+4I)=0$.
For two halves lift any placement function to two ordered walkers.
Their Laplacian is the sum of the two one-coordinate Laplacians,
so its gap is at least $3-\sqrt5$. Each unordered edge occurs twice
in the ordered quadratic form, verified on all 600 edges. Each
unordered vertex occurs at least once, so the **unnormalized**
minimum sum of squared differences from a constant cannot decrease.
This proves the factor $1/2$. The ordered walkers are a comparison
in the proof. No independence of actual transfers was assumed.

### Combining the costs

The scalar part $y_x I$ has cost at least $w\operatorname{Var}_x(y)$,
and $w>H g_Q$. For questions or $D$ ticks the hand part already
costs at least $H g_Q\,\mathbb E_x\|V_x\|^2$. On $T$ ticks the
higher price at the listener is uncommon. Use its actual fraction
$\Pr(x_h>0)=M/(19+M)$ under uniform placements. Put
$z_x=w+H(g_x-g_*)$. The interval calculation verifies
$z_x>0$ and $w\mathbb E_x[1/z_x]<1$ for both budgets.
Cauchy–Schwarz gives $w\|\mathbb E_x V_x\|^2\le
\mathbb E_x[z_x\|V_x\|^2]$. Thus

$$
w\operatorname{Var}_x(V)+H\mathbb E_x[g_x\|V_x\|^2]
\ge H g_*\,\mathbb E_x\|V_x\|^2 .
$$

Consequently (1) dominates $H g\min_z\|Y-zI\|_\sigma^2$ with
$g=g_*$ on $T$ ticks and $g=g_Q$ otherwise.
On questions $\sigma=\tau$. On ticks $\sigma\ge b\tau$ with
$b=3b_1\bar\chi$ for $T$, $b=\bar\chi$ for $D$. For any
$\tau$-centered $X$, the same centering holds for $Y$. Therefore

$$
\|\Phi X\|_\tau\le (1+H g b/a)^{-1/2}\|X\|_\tau\le q\|X\|_\tau ,
$$

taking $b=1$ on questions. The factors $\bar\chi$ cancel.

| $M$ | $w$ lower bound | $q$ per question | $q$ per ready tick |
|---|---:|---:|---:|
| 1 | .00084814 | .999926 | .999924 |
| 2 | .00020551 | .999936 | .999934 |

A binary effect has centered norm at most $1/2$. The difference
$\Delta$ of two normalized openings in the same pattern and
fixed ledger has $\operatorname{Tr}\Delta^2\le2$, allowing
arbitrary correlations between placements and hands. The least
weight of $\tau$ is at least $b_1^k/N$ on questions or
$t^M b_1^k/N$ on ticks. Trace Cauchy–Schwarz therefore bounds the
contrast after $n$ marks by

$$
\sqrt{N/(2 b_1^k)}\,q^n
\begin{cases}1&\text{questions},\\ t^{-M/2}&\text{ticks}.\end{cases}
$$

This includes comparison with the reference $\tau$ itself and is
uniform over fresh tests. For a linear comparison with a
[closed wave prediction](QUIET_WAVE.md), the prefactor is below
18 on the three-triplet launch. The [next payment by 0](PAID_LAUNCH.md)
has a certified initial difference and uses the same test at every delay.

### A nonzero difference can recur even while fading

Fix the pattern, ledger, budget $M=1$ or 2, listener, clock and
one test applied afresh after each delay. For the directed launch
take $h=0$ and use the **next departure from 0** after the ignored
marks, even if the half is elsewhere at the cut. Wait through any
returns and count the destination on that departure. The test
terminates by the path argument above. At $n=0$ this is the
first payment since 0 initially has the only half. A fixed test
asking whether the original payment had gone to 6 would read
discarded history and would fall outside the argument.

Let $\mathcal F,\mathcal M$ be the backward maps of one proposal
missing and making the mark, including proposal probabilities.
Then $\Phi=(I-\mathcal F)^{-1}\mathcal M$. The first inverse
exists by the uniform chance of marking. To prove $\mathcal M$
invertible, use the ordinary Frobenius norm on effects summed in
squares over placement blocks. Compare $\mathcal M/r$ with the
identity, initially keeping just the filters on offers touching $h$.

* On $T$ all ready probabilities $p,q$ are between .77 and .89
  with $|p-q|\le\beta$ at a given price. With both answers summed,
  the multiplier of a matrix entry differs from 1 by at most
  $\beta+[(\sqrt p-\sqrt q)^2+(\sqrt{1-p}-\sqrt{1-q})^2]/2$.
  This is at most $\beta+\beta^2(1/.77+1/.11)/8<.07$. The
  required-ready multiplier has squared distance from 1 at most
  $.23^2+\beta^2<.25^2$, since the phase difference is at most
  $\beta$. On $D$ the two bounds hold by scalar readiness above .9.
  All factors have modulus at most one. Telescoping the product
  over up to five participants costs at most $.25+4(.07)=.53$.
* On a load, the average of the two opposed turns on a both-ready
  output multiplies matrix units in the generator basis by
  $\cos((a-b)\pi/6)$ with $a,b\in\{-1,0,1\}$. The generator on
  two triplets is the difference of the port projectors on the
  two factors. Tracing out a doublet drops its projector. The
  correction has norm at most $1/2$ since the filters are contractions.
* On a reserve offer, average the two donors before bounding the
  correction. For fixed outside placement and fixed edge total,
  the common both-ready map is a contraction composed with $P-I$.
  The symmetric reflected walk above gives norm at most 2, with
  zero correction for edge total zero.

The unconditional chances of load and reserve offers touching $h$
are .065 and .01. Thus

$$
\|\mathcal M/r-I\|\le .53+(.065/2+2\cdot.01)/r<.912 .
$$

Consequently $\Phi$ is invertible. For a fixed fresh effect $E$,
the contrast $\operatorname{Tr}(\Delta\Phi^n E)$ satisfies the
characteristic recurrence in dimension $N9^k$ with nonzero constant
coefficient. A run of $N9^k$ zeros would force the initial difference
to vanish, by running that recurrence backwards. **If the initial
difference is nonzero**, at least one delay in every $N9^k$
consecutive delays has nonzero difference. On the one-half
three-triplet launch this is 14,580 delays. The same implication
holds separately within each two-half pattern, with 1,377,810
delays for four triplets. A mixture of patterns can cancel
contrasts between its components. This implication gives no
lower bound on the recurring magnitude and no operation that
reverses a physical measurement.

## 2a · Predict the late payments

For a fixed contact $h$–$j$, the stationary chance per proposal of
a payment from $h$ to $j$ is $u_{\omega_h}u_{\omega_j}W_M/600$, where

$$
W_M=\mathbb E_x[\mathbf 1_{x_h>0}t^{x_h+x_j}],
\qquad W_1=t/20,\qquad W_2=(18t+2t^2)/210.
$$

Reversal leaves this probability unchanged. Every such payment
also marks $h$ on either clock. Its probability per stationary
mark is therefore

$$
p_{\omega_h\omega_j}=\frac{u_{\omega_h}u_{\omega_j}W_M}{600a}.
$$

To justify the division, let $S$ advance the unnormalized
reference on branches missing the mark. Then
$(I-S)\sigma=a\tau$. Starting at $\tau$, summing all lengths
before the next mark gives $(I-S)^{-1}\tau=\sigma/a$. Applying
the payment branch yields the displayed reading. In the one-half
opening the two contacts 0–4 and 0–6 each pay in either specified
direction with limiting probability .0004384253 per question or
.0005082631 per tick of 0. The corresponding question probability
on 0–1 is .0004955096 since 1 stays in $D$.

In the two-half release the future record probabilities are a
mixture over patterns left by the cancellation. A strict tag 4
at 1 gives $D$, while either tag 0 or 3 gives equal weights on
$T,D$. The probability of tag 4 is $(2\pm\sqrt3)/4$ in the two
arms. This gives a difference $\sqrt3/4$ in the $D$ weights at 1.
The selection $F_h$ uses only the freely drawn addresses after
release and the first-contact match. It sums both settings and
all replies, so it preserves these weights. At most 0, 1, 2, 5
can be triplets here. Within each pattern, even correlations of
their hands with the two halves satisfy the bound with $k\le4$.

Since $h$ remains in $T$, the resulting difference in either
payment direction tends to
$(\sqrt3/4)(p_{TD}-p_{TT})$. This gives the two positive entries
above. Retaining one common pattern instead removes the limiting
difference. More generally, average each limiting rate against the
**joint** weights of the endpoint blocks. Product weights require
independence, which the proof never uses.

## 2b · Scope for OW-08 and OW-29

The direction and signed reserve are recorded at a shared event.
The model conserves this reserve on the settled histories. The
bounds exclude an undamped, nonvanishing launch contrast at fixed
pattern in new payments, clock answers or combinations of these.
Transient signals, arbitrarily small unequal probabilities and
information retained in earlier records remain possible. A
persistent difference across patterns can come from reciprocal
traffic with zero net work. It cannot by itself establish outgoing
radiation.

The [zero-current field energy theorem](../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L266)
requires a paired Ampère evolution. These calculations give no
such identification, no independent transverse polarization or
calibrated flight speed, and no conversion from reserve to physical
energy. The estimates hold on the checked finite graph for one
or two freely moving halves, with matched starting events where
specified. A clock following a moving holder, unequal loads,
changing signed seams and different budgets require separate bounds.
