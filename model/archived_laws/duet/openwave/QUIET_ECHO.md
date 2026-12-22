# Can a third answer detect a source two contacts away?

**Yes, even with the relay and listener prepared at equilibrium.**
Observer 15 records a ready bit or a wait on each of its own questions.
Changing the relative phase at 0 leaves the joint distribution of the
first two bits unchanged. It changes the third ready probability by about
$-2.8\times10^{-16}$. Keeping the first bit too gives a larger signal.

[Calculation](quiet_echo.py) · [Receipt](quiet_echo.json) ·
[Duet](../SPEC.md) · [Earlier comparison with a ground receiver](SECOND_QUESTION.md)

Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.quiet_echo`.

## 2a · Preparation and reading

Use L0, single loads everywhere, all reserves 3 and blank edges.
Let $T$ be the triplet of scores $0,1,1$ and $D$ the upper doublet.
The ready probabilities on $T$ form the diagonal matrix
$P=\operatorname{diag}(g,m,m)$ with $g=e^{-3/16}$ and $m=e^{-2/16}$.
At 6 and 15 independently draw a basis vector with weights

$$
 B=\alpha P^{-1},\qquad \alpha=(1/g+2/m)^{-1}.
$$

At all other homes except 0 use independent uniform mixtures in $D$.
These ensembles and the source frame are supplied. Use the ordinary
offer lottery after preparation. Count every question touching 15,
including faces, reserve questions and waits. Write $R_i$ for ready
at question $i$. Compare each pair of source preparations in the order
shown, averaging over **all** histories.

| Difference at 0 | $\Delta\Pr(R_1,R_3)$ | $\Delta\Pr(R_3)$ |
|---|---:|---:|
| $e_0$ minus $e_1$ | $+1.51090\times10^{-13}$ | $-1.42459\times10^{-15}$ |
| $(e_0+i e_1)/\sqrt2$ minus $(e_0-i e_1)/\sqrt2$ | $+2.95252\times10^{-14}$ | $-2.79809\times10^{-16}$ |

In the second comparison every opening score probability agrees.
These are calculated differences, far below the resolution of ordinary
frequency estimates. Even a million independent trials per arm would
leave a standard error around $0.0005$ on the third-bit difference.

## 1 · Why crossing once is insufficient

At this floor the only changes are the local ready and wait filters
$R,W$ and, for a load with both replies ready, opposite quiet turns.
No load, payment or edge reading changes. On any whole invariant
block $T,D$ or their sum, let $B_h$ be the normalized inverse of the
ready effect there. Then

$$
 R B_h R^\dagger=\alpha_h I,\qquad
 W B_h W^\dagger=B_h-\alpha_h I.
$$

**Cut test.** Initialize the receiving side of any cut in an independent
product of such ensembles, independent of an arbitrary source side.
Fix a list of offers and settings independent of the answers. For
a single terminal ready bit on the receiving side, sum over all
earlier answers. Dependence on the source requires at least two
crossing load offers **before** that bit.

Indeed each internal offer preserves the receiving product when replies
are summed. The only branch with a turn has scalar ready output on
each turning hand. Faces and reserve questions act by local filters
alone, even across the cut. On the first crossing load the receiving
hand's ready output stays scalar whichever answer the source gives.
Summing both replies therefore restores the receiving marginal in
full. This can leave correlations across the cut. Further operations
internal to each side preserve that marginal until another crossing.
The terminal ready probability is read before any turn at that question.

Averaging over lists up to a fixed local question preserves this
argument. The count of questions depends only on the offers. Selecting
earlier answers, stopping on a ready count or scoring several answers
requires a separate argument. For example the first ready answer at 15
leaves a uniform triplet, so a single subsequent contact can affect
what that selected ensemble records.

A hand confined to $D$ replies ready with constant probability
$d=e^{(\gamma-3)/16}$ on every history. Its orientation cannot affect
a later partner's turn. Eliminating these hands gives the only active
path $0$–$6$–$15$. Contacts with $D$ still contribute local random
turns. For a change in the third bit alone, each path edge must
therefore occur at least twice before that bit. Both of 15's first
questions must be loads with 6 on any contributing offer list.
Preparing 6 in $D$ instead removes the path. The full sequence at
15 then has the same law for every source at 0, since all its load
partners give a fixed conditional admission probability on every offer.

## 2a · Sum the free histories

After 15's first reply its unnormalized hand is $\alpha I$ on ready
or $B-\alpha I$ on wait, independent of the rest on either branch.
This is true for every offer touching 15. Thus for every source

$$
 \Pr(R_1)=\Pr(R_2)=3\alpha=0.8639241295,\qquad
 \Pr(R_1,R_2)=\alpha(g+2m)=0.7470129986 .
$$

For a triplet difference $x$ at 0, retain the joint operator on 0 and 6.
Write $\mathcal M_A(X)=AXA^\dagger$, $E=\mathcal M_R+\mathcal M_W$.
The code includes the phase of $R$. Start each offer with $E$ on all
touched hands and identity elsewhere. For a shared load on 0 and 6
replace the both-ready term by the turned term. For a load with a
$D$ partner, replace fraction $d$ of the ready term by the turned one.
Let $A$ sum the maps of offers missing 15 with their original weights.
The map to just before the next question of 15 is

$$
 H=u(I-A)^{-1},\qquad u=\Pr(\text{touch 15})=11/80 .
$$

This sums every length of intervening history. For offers touching 15
use conditional weights given that touch. The map $L_W$ on 0 and 6
given that 15 waits uses only the filters. For $L_R$, given that 15
answers ready, also turn 6 when it answers ready on a 6–15 load.
The conditional load weight is $w=(13/600)/u=26/165$.
First-answer probabilities at 15 are independent of the offer,
so these maps both preserve trace. Put

$$
 b_y=\operatorname{tr}\!\left[(I\otimes P)H L_y H (x\otimes B)\right],
 \qquad y=R,W .
$$

This is the difference in the relay's ready probability just before
15's second question, given its first reply. For each of the two
settings on 6–15 the turn at 15 has
$\tau=1-|U_{00}|^2=6(2-\sqrt3)/25$. On a second ready the two
unnormalized branches of 15 before turning are $\alpha P$ and
$\alpha(I-P)$. Turning the first changes the next ready weight by
$-\alpha\tau(m-g)^2$, turning the second gives the opposite.
A wait at the second question has no turn. No further change at 15
is possible until the third question. Hence

$$
 \kappa=-w\alpha\tau(m-g)^2,\qquad
 \Delta\Pr(R_1,R_3)=\kappa b_R,\qquad
 \Delta\Pr(R_3)=\kappa(b_R-b_W).
$$

The two numbers determine all changes in the three-bit distribution.
Only words with middle bit ready can change, and for each first bit
the two possible last-bit changes sum to zero. The receipt encloses
$-\Delta\Pr(R_3)/\Delta\Pr(R_1,R_3)$ below $0.00944$ on the population
comparison and above $0.00944$ on the phase comparison. The linear
response of the full three-bit distribution thus has rank exactly two.
One scalar expectation at 0 followed by fixed linear gains for the
two readings would give a common ratio and fails this comparison.

This also covers a general source at 0 against the equilibrium triplet
reference. The [block separation](BACKREACTION.md) removes interference
between $T$ and $D$. For a source in $D$, relay 6 stays at equilibrium
even given the first reply at 15, just as for a source drawn from $B$.
For a general preparation use $x=\rho_T-\operatorname{tr}(\rho_T) B$
where $\rho_T$ is its unnormalized triplet block.

## Checks and interpretation

The [receipt](quiet_echo.json) records outward bounds for both
differences. The calculation solves on 81 joint operator coordinates.
A second construction groups the offers by contact sets and rebuilds
the filters and [turns](current.py) with interval arithmetic.
Each term of $A$ is a weighted channel. On Hermitian inputs this gives
$\|A X\|_1\le(1-u)\|X\|_1$. Thus each solve's trace-norm error
is bounded by the sum of absolute residual entries divided
by $u$. The first error propagates once through $H L_R$ and at most
twice through $H(L_R-L_W)$. The ready effect has norm at most one.
These bounds certify the signs and rank without subtracting rounded
probabilities near one.

As a separate control, `prefix` uses the [native branch matrices](../quantum/instrument.py)
for two 0–6 loads followed by two 6–15 loads, averaging both settings
and all answers at each. The first contact on each edge gives zero
marginal change at the recipient. The second gives a nonzero next
ready contrast, recorded first at 6 and then at 15. This fixed list
checks the transfer calculation. The table above uses the free lottery.

**2b · Scope.** The detector needs only its own three answers and the
source trial label for comparison. Repeated local admissions can carry
this influence while all prices, signed edges and load positions stay
fixed. A classical account retaining the local hand directions and
sharing readiness decisions still fits. Two response directions here
do not identify a transverse field, a travelling particle, a free
oscillation, a common range or a propagation speed.
