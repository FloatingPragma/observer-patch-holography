# Can selecting a return time preserve a clock signal?

Observer 0 counts ready answers. Home 6 can compare those counts
with the work label it reads on a transfer. In [Duet](../SPEC.md),
a particular sequence of quiet turns gives a twelve-turn beat.
Averaging over the directions of those same turns damps the beat.
Which part of that contrast generalizes to a freely offered clock?

On the finite sphere, the mean of a bounded reading at a specified
return age converges under the retention conditions below. This holds
even when the chance of such a late return tends to zero. The statement
concerns an ensemble of records. The final law remains open.

## 2a · Observer measurements and effective quantum fields

### The clock and the reader

Fix the total work on the 20-home sphere. Count the ready answers
of a named home, or those of the successive holders of a single
travelling sign, switching holders after the transfer. No proposal
number enters the clock. A tick can occur when a partner waits.

Keep an unnormalized density operator for each ledger and each of
finitely many reader flags. The trace gives the weight of the
histories in that block. At fixed work the reserve floor and the
squared costs bound every ledger entry. The [instrument](INSTRUMENT.md)
acts linearly before normalization. The blocks must suffice to predict
the next comparison and the same selection rule must apply each tick.

Let $T$ sum the maps through one tick, keeping only continuing histories.
For a first return these exclude any earlier exit. Let $x$ be the
positive preparation. Let $L$ give the probability of a fixed terminal
event and $M$ its probability weighted by a signed reading. Both are
linear, with $|My|\le C Ly$ on every positive input $y$. For example,
$L$ can select an exit on the next tick and $M$ the same exit with a
particular detector label. Then the return age is $n+1$ in

$$
 R_n=\frac{M T^n x}{L T^n x}.
$$

**Claim.** Suppose $T=\epsilon I+S$ for $\epsilon>0$ and a positive
map $S$. If the event is possible at any age, its probability is
positive at all sufficiently large ages and $R_n$ converges. No
assumption of a unique stationary preparation or constant exit
probability is needed.

### Which histories must survive?

The [first-return argument](../openwave/FIRST_RETURN.md) bounds the
rates before division by survival. Its nine histories also suffice for
the claim here. At each continuing block choose one load setting on
the edge from the clock home $i$ to a neighbour $j$. For $m=2,3,4$
and $l=0,1,2$ let $i$ wait $m$ times, with $j$ ready on the first
$l$ and waiting on the others. Finish with $i$ ready and $j$ waiting.
Retain all nine words, leaving the ledger and reader flag unchanged.
A freely offered clock stopped on the first transfer retains these
words. A reader that counts every wait in its flag needs a separate
check.

With $R,W$ the ready and wait filters, the branch operators apart
from positive proposal factors are

$$
 R_i W_j (W_i W_j)^m (R_j/W_j)^l .
$$

At each home the three distinct scores have distinct positive wait
amplitudes and distinct magnitudes of $R/W$. At fixed $m$ quadratic
interpolation in $R_j/W_j$ isolates each peer score. For that score,
interpolation in $W_i W_j$ after dividing out its square isolates
each score at $i$. Thus the nine operators span identity. Normalize
the coefficients giving identity and complete that row to a unitary
change of branch operators. The sum of maps is unchanged and contains
a positive multiple of the identity map on that block. Taking the
smallest such coefficient over the finite blocks gives the required
decomposition. These linear combinations are a proof about a sum of
probabilities. No observer has to implement them.

### Why division preserves convergence

Write $a_k=L S^k x\ge0$ and $b_k=M S^k x$. Positivity gives
$|b_k|\le C a_k$. The denominator and numerator are their binomial
transforms with weights $\binom nk\epsilon^{n-k}$. If one $a_k$ is
positive, the denominator is positive from that index on. If $a$ has
finite support then so does $b$. After removing $\epsilon^n$ the
transforms are polynomials with the numerator degree at most the
denominator degree.

Otherwise use the finite-dimensional Jordan expansion of $a$,
discarding the finite transient from eigenvalue zero. Among the terms
present in this scalar sequence, take the largest modulus $r>0$ and
then the largest polynomial degree $m$ at that modulus. For distinct
frequencies modulo $2\pi$,

$$
 \frac{a_k}{r^k k^m}=\sum_j c_j\exp(i k\theta_j)+o(1).
$$

The left side is bounded and nonnegative. Its mean square over the
first $N$ positive indices tends to $\sum_j|c_j|^2>0$ by the geometric
sum formula. Dividing the square by a common positive upper bound
gives a lower bound for the sequence itself. Its limiting mean is
therefore positive. Only frequency zero contributes to that mean,
so the positive real eigenvalue $r$ occurs with positive leading
coefficient. The bound on $b$ excludes any larger modulus or higher
degree at that modulus in $b$, by the same mean-square test on a
putative larger leading group.

For the falling factorial $(k)_j=k(k-1)\cdots(k-j+1)$, the binomial
transform of $(k)_j\lambda^k$ is
$(n)_j\lambda^j(\epsilon+\lambda)^{n-j}$ for $n\ge j$.
Every other contributing eigenvalue satisfies
$|\epsilon+\lambda|<\epsilon+r$. At $r$ the leading coefficient
is multiplied by $(r/(\epsilon+r))^m>0$. Thus after division by
$n^m(\epsilon+r)^n$ the denominator tends to a strictly positive
constant and the numerator to a finite constant. This proves the
claim even if the terminal detector misses the leading modes of the
unrestricted map.

### A test on two clocks after a free launch

Use the [free refund experiment](../openwave/RETURN_TIME.md) separately
for either sign. Select the transfer from 0 to 6 with phase tag 4
at 0. After launch keep all offers until the reverse crossing.
Each home counts its own ready answers through the refund. The
indicator of a return on the next tick, conditional on survival, is
one of the ratios above. The nine words survive at either home.

On a tick at 0 the returning setting has probability
$(0.65/60)/(11/80)=13/165$. Readiness at 0 precedes the action
and is independent of which setting touches it. At all such offers
the return is funded. The remaining factor is the ready probability
at 6. The triplet traveller T stays in scores 0 and 1, the doublet D
at score $\gamma$. These facts hold after arbitrary intervening waits.
Thus the conditional return probability on **every** tick at 0 lies in

$$
 \frac{13}{165}[e^{-3/16},e^{-2/16}]\quad\text{for T},
 \qquad h_D=\frac{13}{165}e^{(\gamma-3)/16}\quad\text{for D}.
$$

At 6 the peer at 0 stays in D. The return probability there is
$h_D$ on every tick for **both** preparations. On the sender's clock
the probability of waiting beyond tick 20 is at least 0.236617 for
T and less than 0.201698 for D by multiplying the conditional
survival bounds. No fixed return rate for T enters the argument.

Here is a finite decision using a single bit per accepted launch.
Use 8,192 independent accepted launches of the same kind. Call T
if at least 1,796 refunds take more than twenty ticks at 0. Either
error probability is below 0.001. For a count threshold $k$, put
$q=k/8192$. The exponential binomial tail bound is

$$
 \exp\{-8192[q\log(q/p)+(1-q)\log((1-q)/(1-p))]\}.
$$

It follows by applying Markov's inequality to the exponential of the
count and optimizing the exponent. Use $k=1796,p=0.201698$ for the
upper tail and $k=1795,p=0.236617$ for the lower. The same test at
6 has identical output laws for T and D. These are bounds on repeated
preparations. No such sample is claimed. Selecting by a later hand
reading or using repeated trips without independent preparation
would require a different bound.

### A selection that keeps the beat

The [calculation](return_filter.py) uses the Duet comparison itself
on supplied openings. Start with reserve 3.5 throughout, a double
at 6 and singles elsewhere, with blank edges. Use coordinate ray 4
at every home except 0. There prepare the unit vector
$u=n_1\times(0,0,1)$ in the [Chime triplet](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py),
where $n_1$ is the direction of port 1. This specifies a ray inside
the score-one plane without choosing an eigenvector convention.

Keep $n$ successive joint-ready load questions on 0 and 1, each the
next proposal touching any of 0, 1 or 6. Then require the next proposal
touching 0 or 6 to be the joint-ready incoming double from 6 to 0
with setting 1. Other proposals are summed out. At this terminal event
0 reads tick $n+1$ and 6 reads its first tick. Home 6 reads the work
label on its incoming single. Take the probability of label 0, summing
over phase answers. The work reading precedes the sharp phase reading.
A subsequent phase tag of 4 has zero support on this triplet.

At port 1 readiness is scalar on the score-one plane. Its two circular
directions acquire phases 1 and $\exp(\pm i\pi/6)$ on a quiet turn.
The terminal work probability is quadratic in the hand. For signed
turn sum $l$ it has the form

$$
 p(l)=A+B\cos(l\pi/6)+C\sin(l\pi/6).
$$

The values at $l=0,3,6$ give $A=0.1526256752$, $B=0.0104052216$
and $C=-0.0075598360$. The [test](../test_duet_limits.py) computes
the same probabilities directly from the two port projectors through
24 turns in each direction. On $u$ the work effect is
$0.4/3+0.6|n_1^T U_0 U_1^l u|^2$, with $U_p$ the positive port turn.
The nonzero harmonic gives an exact period of twelve for positive
turns only. This selection discards the identity words.

Each specified setting has proposal probability $h=0.65/60$.
The touch probabilities for the two sets of homes are $67/240$ and
$5/24$. Joint readiness has probability $q=\exp((1+\gamma-7)/16)$
at each step, including the terminal one. The probability of matching
the positive sequence through the transfer, before reading work, is

$$
 \left(\frac{hq}{67/240}\right)^n\frac{hq}{5/24}.
$$

At twelve turns this is about $3.89\times10^{-20}$ per opening.
These are conditional calculations, with no count of observed cycles.

### Two checks on the selection

* Keep both equiprobable orientations with the same readiness
  condition. The mean is $A+B\cos(\pi/6)^n$ by independent averaging.
* Keep setting 1, require 0 ready and allow 1 either answer on each
  preceding question. With probability $d=\exp((\gamma-3.5)/16)$
  the turn occurs. A wait at 1 leaves the ray at 0 unchanged up to
  phase. Write $z=1-d+d\exp(i\pi/6)$. The plane preparation gives
  $p_n=A+\operatorname{Re}((B-iC)z^n)$ with $|z|<1$.

For the second check mix equal shares of $u$ and the ground ray
$n_1$ at opening. The latter gives constant work probability
$g=0.6947486496$. Its odds relative to the plane among the accepted
histories are $w_n=\exp(-(n+1)/16)$, including terminal readiness.
The conditioned answer is $(p_n+w_ng)/(1+w_n)$. It changes from
0.42058439 at $n=0$ to 0.35862035 at $n=6$ and tends to $A$.
The code sums the joint and selection probabilities separately over
every word through six turns, then divides. The checks use absolute
tolerance $2\times10^{-12}$. Run
`python -m model.candidate_laws.duet.quantum.return_filter`
from the repository root.

## 2b · Emergent consensus universe

The observers can match the terminal transfer and compare their tick
counts. The result gives no practical bound on the decay time and no
convergence claim about a single history. A reader retaining the full
turn sequence, a changing controller or a limit of growing spheres can
evade the finite argument. Calibrating proper duration requires an
independent signal and clock on the same matched records.
