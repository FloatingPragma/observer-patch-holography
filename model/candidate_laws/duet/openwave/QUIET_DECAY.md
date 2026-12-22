# How long can a quiet launch influence a new reading?

**A free phase signal at fixed sector pattern fades on either of a
listener's clocks.** Observer 15 can detect a change at 0 on its
[third question](QUIET_ECHO.md). After 600,000 marks counted
from preparation, even an arbitrarily long new test has probability
contrast below $10^{-18}$ on that opening. This is an upper bound on
the prediction, independent of any sampling error. The calculation
also covers a ground receiver, two active arms, and all-triplet networks.

[Proof calculation](quiet_decay.py) · [Receipt](quiet_decay.json) ·
[Rule](../SPEC.md). Reproduce from the repository root with
`python -B -m model.candidate_laws.duet.openwave.quiet_decay`.

## 2a · Observable and controls

Set all loads to one, all prices to 3, and use blank edges or any
stable ledger. Use the ordinary lottery, without extra meters.
Fix the assignment $\omega$ of homes to the triplet $T$ or upper
doublet $D$. Count at listener $h$ either every question touching
it or every one of its own ready replies, even with a waiting partner.
Average over **all** histories through mark $n$. Then score a binary
test on fresh records. One example is whether the next three replies
are ready, wait, ready. Another is a comparison with a peer over
several further shared contacts. The test may depend on $n$.

Use only newly generated settings, addresses, ledger readings,
answers and their matching. Exclude the discarded replies, older
journals and references revealing their contents or lengths. A ratio
conditioned on a rare selected record needs its own denominator
bound. The results apply separately to each listener. They require
no synchronization between homes.

At 0 compare two triplet preparations with all other inputs unchanged
and independent. Examples include $e_1$ against $e_2$, or either
relative phase pair below. Write $B=\operatorname{diag}(b_0,b_1,b_1)$,
$b_0=1/Z,\ b_1=e^{-\beta}/Z,\ Z=1+2e^{-\beta}$, $\beta=1/16$.
At a $B$ spectator draw an independent basis ray with those weights.
All unlisted homes are in $D$.

| Preparation | Listener | Questions, $n=120{,}000$ | Ready ticks, same $n$ |
|---|---|---:|---:|
| [Equilibrium relay](QUIET_ECHO.md), 6 and 15 at $B$ | 15 | $3.21\,10^{-5}$ | $1.07\,10^{-4}$ |
| [One contact](SECOND_QUESTION.md), listener at $e_0$ | 4 or 6 | $5.45\,10^{-5}$ | $1.85\,10^{-4}$ |
| [Two arms](quiet_arms.py), 4, 6, 7 and 15 at $e_0$ | 7 or 15 | $2.66\,10^{-4}$ | $9.02\,10^{-4}$ |

Entries are upper bounds on absolute differences per opening. They can
be loose at short times. The first preparation gives a difference
about $-2.8\,10^{-16}$ at question three for $(e_0\pm i e_1)/\sqrt2$.
The second gives $1.54\,10^{-7}$ at question two for
$(e_1\pm i e_2)/\sqrt2$. Moving that ground listener to the axial
contact 1 removes this early signal. These controls come from the
linked computations. At $n=600{,}000$ the bounds for all three
preparations are below $1.21\,10^{-22}$ on questions and
$4.95\,10^{-20}$ on ticks.

## 1 · Reduce the instrument on one pattern

All load comparisons are quiet, reserve transfers are blocked, and
faces stay stable. On $T$ let $R,W$ denote the ready and wait
amplitudes of the rule, with the **complex** phase of $R$ retained.
On $D$ each answer has scalar effect with ready probability
$d=e^{(\gamma-3)\beta}$. Every later turn stays inside the same
block. For a given setting and answer mask the operation on a $D$
home is a scalar times a unitary. Tracing out its output leaves
just the answer weight on the remaining hands, even with correlations.
Keep these answers, including their role in deciding a partner's turn.
The only hand coordinates needed for prediction are now at $T$ homes.

Write $\sigma=\bigotimes_{i:\omega_i=T} B$. At every triplet

$$
R B R^\dagger=\alpha I,\qquad W B W^\dagger=B-\alpha I,
\qquad \alpha=e^{-3\beta}/Z.
$$

Thus each offer preserves $\sigma$ after summing its answers. Any
turn occurs on a scalar ready output. Write $r=11/80$ for the chance
of touching $h$. On input $\sigma$ the unnormalized output from
proposals marking the clock is $a\tau$.

| Mark | $a$ | $\tau$ |
|---|---:|---|
| Any question of $h$ | $r$ | $\sigma$ |
| Ready at $h$ in $T$ | $3\alpha r$ | $\sigma$ with $B_h$ replaced by $I/3$ |
| Ready at $h$ in $D$ | $dr$ | $\sigma$ |

Let $\Phi$ pull a future effect $X$ back through all proposals to
the next such mark. Each mark occurs almost surely since the chance
per proposal is at least $r e^{-3\beta}$ on every history. For
proposal type and address $e$ of weight $p_e$, let $K_{ek}$ be its
branches with orientation weights included in their amplitudes.
Set $Y=\Phi X$ and $Z_{ek}=X$ on a mark, $Y$ otherwise. Conditioning
on the first proposal gives

$$
Y=\sum_{e,k}p_e K_{ek}^\dagger Z_{ek}K_{ek}.
$$

Taking the $\sigma$ expectation yields $\operatorname{Tr}\tau Y
=\operatorname{Tr}\tau X$. With $\|F\|_\rho^2=\operatorname{Tr}\rho
F^\dagger F$, expansion of the square gives the key exact equality

$$
a(\|X\|_\tau^2-\|Y\|_\tau^2)
=\sum_{e,k}p_e\|Z_{ek}K_{ek}-K_{ek}Y\|_\sigma^2. \tag{1}
$$

Indeed the first square on the right sums to $a\|X\|_\tau^2+
\|Y\|_\sigma^2-a\|Y\|_\tau^2$. The cross term and last square
together give $-\|Y\|_\sigma^2$. This step accounts for all
intervening offers and the bias from stopping on a ready answer.

## 1 · A small matrix certificate on each turning edge

Keep only load edges on ports $p=0,5$ incident to at least one $T$
home in (1). Minimize each retained term summed over its branches,
allowing a separate $X$ per edge. For edges missing $h$, relax
$Z_{ek}=Y$ to an arbitrary common $X$ on **all** branches. This gives
the question bound on these edges. The minimization is local since
the operators on untouched homes act as identities and $\sigma$ is
a product. Equivalently, expand $X,Y$ in an orthonormal operator
basis on the untouched homes and minimize each coefficient separately.

On $T$, $U_p=I+(e^{i\pi/6}-1)P_p$ with $P_p$ a rank-one
[port projector](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py). The ground overlap is
$\langle e_0,P_p e_0\rangle=2/5$. Use the opposite angle at the
other endpoint and average the two sign choices. In a frame
preserving the scores, the ray of $P_p$ can therefore be written
$(\sqrt{2/5},\sqrt{3/5},0)$ for either nonaxial port. Write $S_p$
for the projector onto the remaining line, perpendicular to the
ground and this ray. Let $\Pi_p$ be the orthogonal projection in
the $B$ norm onto $\operatorname{span}(I,S_p)$.

Take $\Pi_e$ to be the product of these projections on the edge's
triplet endpoints. Every operator in its range commutes with all
local branches, giving zero in (1) on choosing $X=Y$. The minimized
quadratic form on the edge is at least

$$
g_e\|(I-\Pi_e)Y\|_\sigma^2.
$$

| Edge and mark, listener first when present | Certified $g_e$ | Direct first positive eigenvalue |
|---|---:|---:|
| $TT$ question | .00376 | .00376536 |
| $TD$ question, either end | .00376 | .00377165 |
| $TT$ ready | .00296 | .00296621 |
| $TD$ ready | .00296 | .00297110 |
| $DT$ ready | .00376 | .00381177 |

Here is the certificate. Represent matrices of effects in row order,
multiplying entry $(i,j)$ by $\sqrt{\sigma_j}$ for the local product
weight. Write $F,H$ for the sums $X\mapsto K^\dagger X K$ over
unmarked and marked branches in this representation. Let $P$ be
diagonal, equal to the marked output weight divided by $\sigma_j$
on column $j$. This is $1$ for questions, $d$ for a $D$ tick,
and the triplet ready probability of that column at a $T$ tick.
Completing the square in $X$ leaves the matrix

$$
L=2I-P-F-F^\dagger-H P^{-1} H^\dagger .
$$

Indeed the terms containing $X$ are
$\langle X,PX\rangle-2\Re\langle Y,HX\rangle$.
For a single triplet write $w,r',u,v$ for the maps from
$W,R,U_pR,U_p^\dagger R$ respectively. The tick splits are

| Edge | $F$ | $H$ |
|---|---|---|
| $TT$ | $w\otimes(w+r')$ | $r'\otimes w+(u\otimes v+v\otimes u)/2$ |
| $TD$ | $w$ | $(1-d)r'+d(u+v)/2$ |
| $DT$ | $(1-d)(w+r')$ | $d(w+(u+v)/2)$ |

For questions replace $(F,H)$ by $(0,F+H)$. The code proves
$L+\Pi_e-g_e I>0$ by interval elimination at 34 decimal digits.
Because $L\Pi_e=0$, this implies the stated bound on the complement.
In the canonical frame the active plane and residual line are
separate in each row and column index. This gives 16 blocks for
$TT$ and four for one triplet, largest dimension 16. All 189 pivots
over the five tests have positive lower endpoint above $2\,10^{-5}$.
As a separate check, the code builds the least-squares matrices in
(1) from the [native branches](../quantum/instrument.py) on both
ports. Repeating on axial port 1 finds extra zero modes. The proof
uses both nonaxial ports at each triplet home.

## 1 · Assemble the listener bound

On a $TT$ edge,
$I-\Pi_{p,i}\Pi_{p,j}\ge[(I-\Pi_{p,i})+(I-\Pi_{p,j})]/2$
since the two projections commute. One triplet endpoint alone gives
the full single-site cost. At each site the two terms from ports
0 and 5 control every direction except scalars.

To see this, denote the real unit port axes by $n_0,n_1,n_5$.
All three pairwise dots are $1/\sqrt5$, and $n_1$ is the ground
direction. The unit projections $a_0,a_5$ of $n_0,n_5$ onto the
score-one plane satisfy $a_0\cdot a_5=(\sqrt5-1)/4$. The projected
vectors $P_p n_1$ in that plane are proportional to
$-a_p/\sqrt5+i n_1\times a_p$. Their normalized squared overlap
is $(5+4(a_0\cdot a_5)^2)/9=(13-\sqrt5)/18$. The orthogonal
remaining lines have that same squared overlap $s$.
Thus the two centered directions $S_p-b_1 I$ have normalized
inner product $c=(s-b_1)/(1-b_1)$. The sum of two rank-one
projections on those directions has largest eigenvalue $1+|c|$.
Writing $\Pi_*$ for projection onto scalars gives

$$
(I-\Pi_0)+(I-\Pi_5)\ \ge\ (1-|c|)(I-\Pi_*).
$$

The sum of the single-site $I-\Pi_*$ dominates the global projection
off constants, by the product decomposition into constant and centered
directions. Let $p=13/600$ be the load probability per edge including
both orientations. Use $g=.00296$ for a $T$ tick, $.00376$ otherwise.
Equation (1) now implies

$$
a(\|X\|_\tau^2-\|Y\|_\tau^2)
\ge \tfrac12 p g(1-|c|)\min_z\|Y-zI\|_\sigma^2 .
$$

For $\tau$-centered $X$, $Y$ is also centered in that norm. Since
$\sigma\ge m\tau$ for $m=3b_1$ on a $T$ tick and $m=1$ otherwise,
the minimum on the right is at least $m\|Y\|_\tau^2$. Consequently

$$
\|\Phi X\|_\tau
\le \left(1+\frac{p m}{2a}g(1-|c|)\right)^{-1/2}\|X\|_\tau
\le q\|X\|_\tau .
$$

The receipt verifies $q=.999912$ on questions and $D$ ticks and
$q=.999922$ on $T$ ticks. For example $p m/a=(26/165)e^{2\beta}$
on a $T$ tick. This proof uses no graph diameter. The same bounds
hold on any finite network with these local operations, both
nonaxial ports at every triplet home, the same overlap there and
load probability per such edge at least $26/165$ of the listener's
touch probability. Only L0 is checked as a Duet graph. The empty
triplet pattern has no launch contrast to bound.

## 2a · From the bound to measured probabilities

A fresh binary test has an effect $0\le X\le I$, obtained by summing
its accepted branches. Subtracting the $\tau$ mean leaves norm at
most $1/2$ since $X^2\le X$. For two openings differing on the
triplet factors by $\Delta=\rho-\rho'$, trace Cauchy–Schwarz and
$n$ applications of the bound give

$$
|\Pr_\rho(\mathrm{yes})-\Pr_{\rho'}(\mathrm{yes})|
\le \tfrac12\sqrt{\operatorname{Tr}(\Delta^2\tau^{-1})}\ q^n .
$$

This includes arbitrarily long finite tests and their probability
limits. The rate is uniform. The prefactor can grow with the number
of prepared triplets. In the table, a single triplet change contributes
at most $2/b_1$ under the radical, attained by orthogonal score-one
rays. Each ground spectator contributes $1/b_0$ and each $B$ spectator
contributes 1. On the tick clock replace the listener's factor by 3
for ground or $3\operatorname{Tr}(B^2)$ for $B$. In particular,
equilibrium spectators can be added without a loss growing with
network size. The calculation assumes those ensembles are supplied.

## 2b · Scope for OW-29

An onset followed by decay is compatible with the early readings.
A contrast bounded away from zero at arbitrarily late local marks,
read from new replies alone on these openings, violates the bound.
[Unequal probabilities can still recur arbitrarily late](QUIET_MEMORY.md)
as the difference shrinks. Copying earlier records can preserve
their evidence. Changes of sector
pattern, mobile reserves, unsettled faces, and moving signs fall
outside this comparison. The [two-half release](TWO_CLOCKS.md) has
its own convergence argument.

Counting local marks fixes the delay for each test. It supplies no
shared flight time, metric distance or transverse field calibration.
The [conserved field energy](../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L266)
and [scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383)
require a zero-current Ampère update on the same records. That link,
free transient propagation and other effective field descriptions
remain open. With a fixed step per mark, the
[twelve-delay comparison](QUIET_WAVE.md) rules out one precise
interpretation of the early signal on a closed cell.
