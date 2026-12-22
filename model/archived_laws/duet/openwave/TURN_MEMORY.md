# What survives a trip at one score?

**After four holds, observer 1 can distinguish two orientations
with certainty on the matched histories.** They give the same
clock and work probabilities and pay the same bills. After ten
holds the answers exchange places. The signal is present even
when only the upper doublet is occupied.

How much memory does a classical description need? For two series
of tag probabilities measured at 23 lengths, **24 classical states
are necessary and sufficient** if each hold has the same update
rule. The hand uses two independent two-dimensional sectors.
The conclusion concerns the information needed to predict those
records. It does not establish an exclusively quantum mechanism.

[Calculation](turn_memory.py) · [Receipt](turn_memory.json) ·
[Two axes at 5–19](UPPER_ORDER.md). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.turn_memory`.
All probabilities below are computed on the L0 law. No frequencies
were sampled.

## 2a · The same trip and two different tags

Start with the [four-question opening](DUAL_CLOCK.md#2a--read-two-phases-through-a-single-detector).
At 0 replace the vacancy's initial hand by one in the score-one
plane $(e_1,e_2)$ or the upper plane $(e_3,e_4)$. At 1 keep the
single in $e_4$. The double at 2 starts in $e_3$.

1. On 0–1 take the four load choices 0, 1, 1, 0. The vacancy holds,
   leaves, holds at 1 and returns. Both receiving singles answer
   phase 4. The prices, loads and edges return to their opening
   values.
2. Keep $k$ further holds at 0 on 0–1 with choice 0.
3. Move the double to 1 on 1–2 with choice 1. Cancel the pair on
   0–1 with choice 1. At 1 read phase tag 2 for the score-one
   test or tag 4 for the upper test. Keep all work outcomes.
   The other phase answers are summed.

Require both participants ready on every question. The final record
is tick $k+5$ at 0 and $k+6$ at 1. The move of the double is the
first question at 2. Each home matches its own list through its
last required question. Count every other attempt as a miss. Use
the [pending participant rule](CURRENT.md#matching-the-local-records)
for the probability of these proposals.

Write $U$ for the positive port-1 turn. For either plane take its
first basis vector $v$. Prepare $U^3v$ or $U^{-3}v$ at 0. These
supplied orientations are orthogonal and have the **same two
populations**. The two preparations have equal readiness and work
distributions at each step on the specified records. In particular
the three work answers at 1 have probabilities $(2,11,2)/15$ or
$(2,2,11)/15$ according to the plane. None reveals the orientation.

| Additional holds | Tag given $U^3v$ | Tag given $U^{-3}v$ |
|---:|---:|---:|
| 0 | .75 | .25 |
| 1 | .50 | .50 |
| 4 | 0 | 1 |
| 10 | 1 | 0 |

The table applies to both planes. At four holds the probability
of the matched record before the tag is $1.62\,10^{-15}$ in the
score-one plane and $4.03\,10^{-15}$ in the upper plane, the same
for the two orientations within each plane.

**Controls.** Four further questions with 0 ready and 1 waiting
give .75 and .25. The same ready count at 0 without the turns
preserves the original readings. Replacing the trip by the
[stationary reserve comparison](DUAL_CLOCK.md) gives the same
0 and 1 at four successful holds. An equal incoherent mixture
of the two basis vectors gives .50 throughout. These controls
separate the effect of a turn from an extra clock tick. A stationary
hand still explains the curve. A phase on a whole ray is invisible.

## 1 · Why the readings have period twelve

In the [calibrated frame](current.py#L102) the axial turn on either
plane has the form $U=I+(\exp(\pm i\pi/6)-1)P$. The rank-one
projector $P$ has both diagonal entries $1/2$, so
$|\langle v^\perp,U^n v\rangle|^2=\sin^2(n\pi/12)$ for the other
coordinate vector $v^\perp$. Every ready or wait filter on the
traveller is scalar in its plane. The four trip turns cancel
and the link contributes only a common phase. Each hold applies
$U^{-1}$. The strict comparison applies $U$ and sends the hand
to 1. The other input is upper, so the strict sign is also scalar
on each tested plane. All work effects are scalar there. Thus the
final tag probability for the two orientations is
$\sin^2((1-k\pm3)\pi/12)$.

For the memory test use just the two **sharp** openings $v=e_1$
and $v=e_3$. Call them $X=T,D$ respectively. Write $Y=T,D$ for
the two readouts, tag 2 and tag 4. The probabilities per opening are

$$
 A_{XY}(k)={\bf1}_{X=Y}\ b_X s_X^k\sin^2((1-k)\pi/12).
$$

Here $b_X$ is the total matched probability before the tag at
zero holds. Each extra hold contributes
$s_X=(13/335)\exp[(g_X-3.5)/16]\exp[(\gamma-3.5)/16]$ with
$g_T=1$ and $g_D=\gamma=(3+\sqrt5)/2$. The factor $13/335$
uses all three still pending homes. The upper single at 1 stays
in the doublet under these holds. At the next move its later tags
at 2 sum to one. The unobserved work labels on the trip do not
alter the restored single.

| Opening | $b_X$ | $s_X$ | $b_Xs_X^{22}$ |
|---|---:|---:|---:|
| $e_1$ | $1.66527\,10^{-9}$ | .03141235 | $1.44\,10^{-42}$ |
| $e_3$ | $2.76109\,10^{-9}$ | .03475517 | $2.21\,10^{-41}$ |

The executable checks all four rates for $k=0,\ldots,22$ against
the native comparisons. It compares after division by the positive
scale for each length, to absolute tolerance $2\,10^{-12}$.
The zeros and the exact period follow from the projector formula.

## How many classical states predict these records?

Count **all** information about the past available between holds,
including the opening label, detector memory, any shared random
variable used again and any clock that changes the next response.
A model with $d$ classical states and a fixed update has
$A_{XY}(k)=a_X M^k c_Y$, with nonnegative initial rows $a_X$,
one nonnegative transition matrix $M$ and nonnegative final
columns $c_Y$. Hidden loss and selection on the past are allowed.
The number of future holds is unavailable at the cut. Counting
only a message while leaving an external log free would be a
different comparison.

### Exact bound from 23 lengths

Suppose $d\le23$. A positive path from either input to the other
tag would have a simple path of at most 22 steps. Both cross rates
vanish throughout that interval. Thus the sets of states on paths
from each input to its own tag are disjoint. One set has size
$r\le11$. Trim to that set and divide the matrix by $s_X$ and the
initial row by $b_X$.

1. The resulting scalar sequence agrees with
   $f(k)=\sin^2((1-k)\pi/12)$ through 22. Its difference from
   $f$ obeys a monic recurrence of order at most $r+3$. Indeed
   the matrix characteristic polynomial kills the first sequence,
   and the three modes $1,\exp(\pm i\pi/6)$ give a cubic killing
   $f$. Their product kills the difference. Its first $r+3$ zeros
   imply equality at every length.
2. Every entry of every power of the trimmed matrix is bounded.
   Attach a fixed positive path into its row and out of its column.
   Their product times the entry is bounded by the resulting
   $f(k)$, which is at most one. All contributions are nonnegative.
3. The matrix must have eigenvalue $\lambda=\exp(i\pi/6)$ since
   its characteristic polynomial kills the three distinct modes
   with nonzero coefficients. Some strongly connected diagonal
   block $B$ has this eigenvalue. Its powers are also bounded.
4. For $Bz=\lambda z$, put $u=|z|$. Then $Bu\ge u$. If one
   inequality were strict, propagation through the block would
   give $Bw>w$ in every coordinate for $w=\sum_{j=0}^{r-1}B^ju>0$.
   Iteration would give unbounded powers. Thus $Bu=u$ and every
   entry of $u$ is positive. Equality in the triangle inequality
   forces the phase at every successor to equal the phase at its
   predecessor times $\lambda$. Every directed cycle has length
   divisible by twelve. A simple cycle needs at least twelve
   states, contradicting $r\le11$.

**A matching construction.** Use two twelve-position counters.
Enter counter $X$ at zero with weight $2b_X$. Each hold advances
it one place with weight $s_X$. At position $n$ the selected
terminal tag of that counter has weight $f(n)/2$. Allocate the
remaining probability to misses. These are valid subprobabilities,
and the calculation checks both counters against every rate. This
construction reproduces the selected series only.

### A finite error bound without extrapolating the period

Cut after $i=0,\ldots,11$ holds. For column $(Y,l)$ use another
$j=(1-l)\bmod12$ holds. Scale each row $(X,i)$ by $1/(b_Xs_X^i)$
and each column by $1/s_Y^j$. The table has two diagonal blocks
$\sin^2((l-i)\pi/12)$ and zeros elsewhere. Its smallest positive
entry is $m=(2-\sqrt3)/4$. These row and column scalings preserve
a nonnegative factorization through the memory at the cut.

Allow absolute error $\epsilon=3\,10^{-5}$ in **every scaled
entry**. Eleven classical states give at most eleven nonnegative
rank-one summands. In each summand keep the rows and columns whose
respective maximum entry exceeds $t=\sqrt{\epsilon(1+\epsilon)}$.
Their rectangle contains only required positives. Indeed the
product of the two maxima exceeds $t^2$ and equals the product of
the intersection entry and another entry at most $1+\epsilon$.
The intersection exceeds $\epsilon$. These rectangles cover all
required positives since $(m-\epsilon)/11>t$.

A nonempty rectangle lies in one block and avoids its diagonal.
For each of the twelve rows take the set of rectangles containing
it. No set contains another, since every ordered off-diagonal pair
must be covered while the diagonal is forbidden. Five rectangles
can provide at most ten such sets. In a random ordering of five
objects, a given set of size $a$ is an initial segment with
probability $1/\binom5a\ge1/10$. Incomparable sets cannot both be
initial segments. Thus each block needs at least six rectangles.
At least **twelve states** are necessary at this precision, even
for a general nonnegative factorization at the cut. The required
absolute precision in probabilities per opening is extremely high.

**OW-03, OW-06, OW-07 and OW-30.** The signal identifies an
internal polarization and distinguishes some turn histories.
The half-angle dependence also occurs on the score-one plane.
Twelve holds return both planes with [positive sign](ROTATION.md).
An independently calibrated spatial rotation, a rest frequency,
an exchange sign and a spatial wavelength remain open.
The [return-time experiment](RETURN_MEMORY.md)
uses different inputs and makes a stronger exclusion for an
unbounded sequence of lengths.
