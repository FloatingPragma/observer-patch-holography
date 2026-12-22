# Can a finite classical clock predict every refund?

**Keep the ready answers and the waits separate.** Observers 0 and 6
can then ask a question about the return of one sign that no fixed
finite set of classical memory states with time-independent transition
probabilities can answer exactly at every length. A two-dimensional
quantum memory suffices between launch and the final two questions.
A continuous classical description of that memory also works.

[Calculation](return_memory.py) · [Probabilities per opening](return_memory.json)
· [Archive comparison](FLIGHT_LIKELIHOOD.md). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.return_memory
~~~

This is a prediction of the exact [Duet instrument](../SPEC.md).
Long matches are very rare. No sampled record establishes this limit.

## 2a · A trip and the return of the payment

Start with one sign at 0, either a double or a vacancy, on the
20-home sphere. Its hand starts on the sharp ground level. Give
every other hand the upper ray $e_4$ and leave all edges blank.
Use two preparations.

* **Balanced.** Put the opposite sign at 13. Reserve is 3.5 at
  0 and 6 and 3 elsewhere. This is the [clock experiment](CYCLE.md).
* **Lone.** All other loads are single. Give each home 19. The
  [surviving sign](row_04/MOBILE.md) can travel freely.

Use the unsteered lottery. Match a successful 0→6 transfer as the
first question of both homes. Keep phase answer 4 on the new single
at 0, sum its work answers and call the joint launch probability $L$.
The move stores one unit on the edge. Reserve at 0 and 6 is now
$Q=3$ or $18.5$. The sign remains at 6 until it returns in the
records scored below.

Read a word of $n$ ready answers R and then $m$ waits W at 6.
Require a hold on 0–6 and a refund on 0–6 on the next two
questions. Both require both homes ready. The first turns the hand
without moving the sign. The second sends the sign back and restores
the two half payments. Sum every final tag. The answer per opening
is one for the whole match and zero otherwise. In particular, **keep
failures in the denominator**. No scheduler time enters the question.

The two preparations use different matching rules.

* **Balanced.** Count every question at 6 after launch. For R
  exclude an accepted load turn. W includes all waits. Until the
  refund the [exhaustion of 180 settings](cycle.py) leaves only
  0–6 able to turn this sign. Other questions at 0 preserve its
  upper block. Write $d$ for the constant ready probability at 0.
  A specified 0–6 load setting has probability $13/165$ per
  question at 6. Thus the factors besides 6's own answers are
  $t=13d/165$ on each of the last two questions, $u=1-2t$ on R
  and $w=1$ on W.
* **Lone.** Match the entire lists at both 0 and 6 through refund.
  Each question must be their shared load comparison. On R and W
  require 0 to wait and allow either setting. On the other two
  questions require the indicated setting. At each question
  touching either home the shared load proposal has probability
  $(.65/30)/(5/24)=13/125$. Thus $u=w=13(1-d)/125$ and
  $t=13d/250$. Unseen events away from both endpoints cannot
  write their hands or prices or change the shared edge.

## 1 · From the clock instrument to the probability of motion

At 6 let $p=e^{-Q/16}$ and $q=e^{(1-Q)/16}$ be ground and
excited triplet readiness, so $p<q$. The launch turn $U$ prepares a
ground weight $a=|U_{00}|^2=.93569219$ and an excited weight
$b=1-a$. These weights also follow from the first ready probability
$ap+bq$. Until the hold only two directions matter, the ground ray
and the excited part of $Ue_0$. The latter gains relative phase
$-1/16$ per ready answer. Wait amplitudes are real.

Include the ready answer of the hold in the two weights

$$
X=p^{n+1}(1-p)^m,\qquad Y=q^{n+1}(1-q)^m .
$$

The inverse turn on the hold gives ground weight
$G=a^2 X+b^2 Y+2ab\sqrt{XY}\cos((n+1)/16)$ before normalization.
The next question reads the result through the probability of an
actual transfer. Write $P$ for the agreed per-opening probability.

$$
P(n,m)=L t^2 u^n w^m f(n,m),\qquad
f(n,m)=q(aX+bY)+(p-q)G .
$$

| Preparation | $n$ | $m$ | Refund word per opening | Erase phase at launch |
| --- | ---: | ---: | ---: | ---: |
| Balanced | 0 | 0 | .0001536781 | .0001549012 |
| Balanced | 6 | 1 | .00000313277 | .00000315539 |
| Balanced | 48 | 8 | $4.629\times10^{-18}$ | $4.592\times10^{-18}$ |
| Lone | 2 | 4 | $3.440\times10^{-16}$ | $3.467\times10^{-16}$ |

Both signs agree. Exchanging the order of the two runs of letters
has no effect since the filters commute before the hold. Erasing
the coherence deletes the cosine term. Then a classical timer
choosing just one of two scores at launch suffices. On the hold
its probability of reaching ground is $a$ or $b$ according to
that choice.

The executable checks the readings with the native filter and both
transfers. For the balanced prefixes it uses one skipped question
representing the common local filter, with the summed factors above.
It reinstates the exact recorded ray $e_4$ at 0 after the sharp tag.
Tiny numerical components left by the simulator's matrix factorization
can grow under many successive waits. This exact simplification is
specific to that tag.

## 2b · How much memory would another account need?

Let a competing account have $D$ classical states, including any
state of the source or detector that can affect a later answer.
A fixed stochastic update with a recorded letter has a nonnegative
transition matrix for that letter. Summing skipped proposals between
local questions also gives a nonnegative matrix if those proposals
use the same finite memory and fixed rules. Thus its joint answer
has form $x R^n W^m y$ with a nonnegative row, two matrices and a
column. The row includes launch and the column includes both final
questions. They may depend on the preparation. They must be common
to every length. All the positive factors outside $f$ can be absorbed
into them. This test allows more freedom than normalized transitions.

### A finite comparison with errors

Use only $m=0$ and $n=0,8,\ldots,56$. Divide the eight answers by
$(u\sqrt{pq})^n$ to obtain $s_0,\ldots,s_7$. This simply rescales
the proposed matrix for a block of eight R answers. For a four-state
account, call that matrix $M$. Its characteristic polynomial must
have coefficients $c_0,\ldots,c_3,1$ in ascending powers satisfying

$$
\sum_{j=0}^3 s_{i+j}c_j=-s_{i+4},\qquad 0\le i<4 .
$$

These four equations are invertible, excluding fewer than four
states. They give $c_2=5.620601$ and $c_3=-3.817991$ to the
digits shown. But a nonnegative matrix has
$\operatorname{tr}(M^2)\ge\sum_i M_{ii}^2$, hence

$$
0\le 4\operatorname{tr}(M^2)-\operatorname{tr}(M)^2
=3c_3^2-8c_2 .
$$

The right side is **below −1.22** even allowing a relative error
of $10^{-9}$ separately on each rescaled answer in the receipt.
The checker encloses the equations $Hc=z$ with interval arithmetic.
For an approximate inverse $B$ and solution $c_*$ it verifies
$\|I-BH\|_\infty<1$ and bounds the error by
$\|B(z-Hc_*)\|_\infty/(1-\|I-BH\|_\infty)$.
This precision is a tolerance on probabilities, far beyond the
archive. Even the balanced answer at 56 is only $1.23\times10^{-12}$
per opening. The lone answer there is $2.52\times10^{-101}$.

### Why no fixed finite number suffices at every length

Write $r=\sqrt{pq}$, $v=\sqrt{(1-p)(1-q)}$ and $\xi=e^{i/16}$.
Divide $f(n,m)$ by $r^n v^m$, absorbing these factors into R and W.
There are now just four modes in $n$. With positive constants $A,B$
and $C=2ab(p-q)r\xi\ne0$, the target is

$$
A e^{-z}+B e^z+\Re(C\xi^n),\qquad
z=\tfrac12[n\log(q/p)-m\log((1-p)/(1-q))].
$$

Two features matter. The oscillatory coefficient is independent
of $m$. Also, choosing $n$ nearest to
$m\log((1-p)/(1-q))/\log(q/p)$ keeps the **whole** answer bounded
as $m$ grows, even if $n$ is shifted by any bounded number of steps.

Suppose a finite account works. Split it at the change of letter,
as a sum of $(xR^n)_j (W^m y)_j$ over states $j$. Sequences of
powers of a finite matrix have unique coefficients on their nonzero
exponential modes, allowing polynomial factors and an initial
transient. This follows by expanding the rational generating
function $x(I-tR)^{-1}$ into partial fractions. A term $\xi^n$
requires eigenvalue $\xi$.

Take any $j$ contributing that mode. Restrict R to states reachable
from the support of $x$ that can reach $j$. This preserves the
prefix weights at $j$. Take a nonzero left eigenvector $l$ there
for $\xi$ and put $b_i=|l_i|$ for this paragraph.

1. The triangle inequality gives $bR\ge b$. In fact $bR^D>b$
   on the support of $b$. Equality at a supported endpoint would
   force equality in the triangle inequality there and then at
   supported predecessors for a chain of $D$ edges. Along every
   such edge the predecessor phase equals $\xi$ times the endpoint
   phase. A vertex repeats, forcing $\xi^k=1$ for some positive
   $k\le D$. This is impossible since $\pi$ is irrational.
2. Finiteness now gives $bR^D\ge(1+\epsilon)b$ for some
   $\epsilon>0$. Reachability makes $\sum_{k=0}^{D-1}xR^k$ dominate a
   positive multiple of $b$. Append a fixed path from a supported
   vertex to $j$. It follows that a sum of prefix weights at $j$
   over a bounded window starting at $n$ grows at least as fast
   as a positive constant times $(1+\epsilon)^{\lfloor n/D\rfloor}$.
3. Choose $n$ by the boundedness condition above. All terms of the
   classical account are nonnegative. The bounded sum of answers
   in that window therefore forces $(W^m y)_j$ to approach zero.
   This holds for every contributing $j$. Their finite sum with
   the fixed prefix coefficients cannot supply the required
   constant coefficient $C/2$ of $\xi^n$.

This contradiction uses both counts. For any proposed size $D$
there is even a finite test in exact probabilities. Agreement for
$0\le n<D+4$ and $0\le m<D+3$ would imply agreement everywhere.
In each variable the difference obeys the product of the competitor's
characteristic recurrence and Duet's recurrence, first of order
four in $n$, then three in $m$. Extend each column and then each row.
The error box above applies only to the four-state comparison.

## What this establishes

The predicted motion is a return with a refund after a specified
sequence of questions. A portable coherent clock predicts it.
A timer that reads an unbounded counter or history, a classical
filter with continuous amplitudes, and finite approximations on a
bounded record all remain possible. The proof concerns the exact
amplitudes of the law. A finite precision implementation has a
finite set of numerical values. It can eventually deviate.

The [archived flight](FLIGHT_LIKELIHOOD.md) uses a different opening
and does not resolve this family. The probabilities and phase rule
remain supplied for FT-BORN. The [stationary comparison](CYCLE.md)
can reproduce the internal beat. Neither a rest-energy standard
for OW-03 nor a measured wavelength for OW-30 follows from this
memory requirement.
