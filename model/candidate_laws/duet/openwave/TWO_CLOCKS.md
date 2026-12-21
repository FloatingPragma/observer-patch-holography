# A clock response at two outside homes after the last cancellation

**Both 2 and 5 can detect a change of the opening at 0 through their own
second answers. After many further ready marks the contrast goes to
zero for the very next question.** [A second question](LATE_PAIR.md)
after those marks can include a new shared turn and retains a signal.
The cancelling pair gives the same reserve payments and the same
distribution of work labels in both preparations. One sharp detector at 1
changes the chance that the listener gets a turn. That shared decision
suffices to explain the signal.

[Calculation](two_clocks.py) · [Receipt](two_clocks.json)
· [Duet](../SPEC.md) · [Two records of a neighbour's replies](LISTENERS.md).

## 2a · What counts as a detection?

Use L0 with a vacancy at 0, a double at 1, all other loads single,
all prices 3 and blank edges. Give 0 the upper ray $e_4$ or $e_3$.
Give 2 and 5 the ground ray $e_0$. Every other hand starts in $e_4$.
These are supplied internal polarizations. Use the ordinary lottery
from the opening, with no interventions.

* Call it a release $R$ if 0 and 1 share their **first** question and
  it strictly cancels the pair. Keep both settings and all detector
  outcomes. Both record ready tick 1 and price 3.5.
* Each listener $j=2,5$ scores separately. Write $F_j=1$ if its own
  **first** question is a load comparison with 1 after the release
  on 1's record. This includes a wait at either or both ends. Otherwise
  set $F_j=0$. Match by the shared event keys. The other listener can
  already have replied elsewhere.
* After the first question of $j$, count $n$ additional ready answers
  of $j$, including those with a waiting partner. On the very next
  question record $Y_n=F_j\,1_{\mathrm{ready\ at\ }j}$. Thus $Y_0$
  uses the second question. Count every miss as zero. The listener
  needs no copy of either strict detector label or of 1's reply to its
  load question.

| Prediction for either listener | Mean or difference |
| --- | ---: |
| Release probability, either opening | .09915112 |
| $P(F_j=1\mid R)$, either opening | .11759385 |
| $E[Y_0\mid R]$, $e_4$ minus $e_3$ | $[5.044652,28.682548]\times10^{-6}$ |
| Same difference per opening, zero without release | $[.500182,2.843907]\times10^{-6}$ |
| $\lim_n E[Y_n\mid R]$, either opening | .10137756 |

These are calculations on the rule. The intervals are outward bounds
on probabilities. There is no sample or bound on the time to reach
the limit. Early and late refer to counts at one listener. The two
listeners share a source and need not have independent answers.

## 2b · Which questions are ordered?

Write $u(S)$ for the probability a proposal touches a set $S$.
The [offer calculation](release.py) gives
$u(\{0,1\})=5/24$, $u(\{0,1,j\})=67/240$ and $u(\{j\})=11/80$.
The two choices of a load contact together have weight $13/600$.
Use $\beta=1/16$ and $\gamma=(3+\sqrt5)/2$. Both strict participants
are fresh upper hands, with ready probability $d=e^{\beta(\gamma-3)}$.
Consequently

$$
P(R)=\frac{13}{125}d^2,\qquad
f=P(F_j=1\mid R)=\frac{50}{67}\frac{26}{165}.
$$

For the joint event $R,F_j=1$, the first offer touching the three
homes must be strict at 0 and 1. If $j$ had already answered, its
first question could no longer be the later shared event. Dividing
by $P(R)$ gives the factor $50/67$. Now the first question of $j$
must be a load with 1, with no restriction on earlier replies at 1.
This gives $26/165$. The argument sums the unobserved proposals.
It uses no order between a distant question and the release, and
no common start time for the listeners.

## 1 · The early difference survives every intervening history in the bound

Before release only single loads elsewhere can be active. They have
no spare reserve, so the price and edge records are unchanged.
After release the unit edge at 0–1 is stable on every face and all
loads are single. They stay single. Exactly two spare half units can
move among the homes. Prices stay between 3 and 4.

Let T be the triplet and D the upper doublet. On the incoming D pair
the [strict sign](STRICT.md) is global. The work answers at the two ends
are independent with probabilities $(2,2,11)/15$ on labels $0,1,3$.
The port-1 axis in D has zero third component, so either signed turn
has transition probability $\sin^2(\pi/12)$ between $e_3,e_4$.
After the exchange the sharp answer 4 at 1 has probability
$(2+\sqrt3)/4$ or $(2-\sqrt3)/4$ for the two openings. The rest
splits equally between 0 and 3. The distribution at 0 is unchanged.
The executable checks the full joint table at each setting.

Every later question uses diagonal filters and possibly quiet turns
inside the blocks. There is no exchange or sharp readout. The
[all-single argument](LISTENERS.md#why-the-fine-distinction-stays-invisible)
identifies either tag 0 or 3 for all future answers with an equal
mixture of $e_0$ in T and $e_3$ in D. All D directions are equivalent.
Tag 4 gives D with certainty. Thus the effective D weights at 1 differ
by $\sqrt3/4$. At fixed coarse tag $\{0,3\}$ or $4$ both preparations
give exactly the same fresh record probabilities thereafter. Keeping
only a work label at 1 leaves the full contrast.

Given $R,F_j=1$, denote the mean readiness at 1 on the shared
question by $b_D$ and $b_T$ in these two components. Average separately
over **all** previous questions. No one has yet touched $j$. Even
though the earlier histories can have different distributions, each
conditional rate is in the corresponding interval

$$
 e^{\beta(\gamma-4)}\le b_D\le e^{\beta(\gamma-3)},\qquad
 e^{-4\beta}\le b_T\le e^{-2\beta}.
$$

The first lower bound exceeds the second upper bound. No equality
of the earlier price histories is assumed.

At $j$ put $p=e^{-3\beta}$ and $q=e^{-2\beta}$. Its ground
readiness on the first question is $p$. Only two ready answers
allow the turn, on port 0 at 2 and port 5 at 5. The ground overlap
with the turning projector is $2/5$ in both cases, from the
[port matrices](current.py). The chance of moving weight to score
one is therefore $\tau=6(2-\sqrt3)/25$. No payment takes place.
Before the second question nothing else can change the hand or
price at $j$. The [second-answer formula](SECOND_QUESTION.md) gives

$$
E[Y_0\mid R,D]=f[p+p(q-p)\tau b_D],\qquad
\Delta E[Y_0\mid R]=f p(q-p)\tau \frac{\sqrt3}{4}(b_D-b_T).
$$

Here D conditions on the equivalent component at 1. Substitution
gives the reported bounds. They concern the average over the whole
lottery with the specified scoring rule.

**Direct checks.** In a separate control let the shared question
also be the very next one at 1 after release. The calculation runs
both load settings and all ready and waiting branches. The probability
of the listener's second ready answer is .83152318 after either
tag 0 or 3 at 1, and .83172677 after tag 4. The opening contrast on
this restricted comparison is .00017632. Preparing the listener
in $e_4$ instead gives .97640983 after every tag. This zero contrast
also holds with any number of earlier offers at 1, since the upper
ready probability at the listener is unchanged by a quiet turn.

## 1 · Where a late ready mark puts the listener

Fix the settled edge and two surplus halves. At each of the 210
placements $x$, let $C$ be the full one-proposal channel, with output
indexed by the new placement. Its index only sums possible actions.
To count $j$'s marks write $C=R_j+S_j$ according as $j$ answers
ready or does anything else, including no participation. Each offer
has mark probability at least $(11/80)e^{-4\beta}$. The channel up
to and including the next ready answer is

$$K=R_j(I-S_j)^{-1}.$$

The inputs to $K^n$ are taken just after the listener's first
question on $F_j=1$. The next-question test uses the price and hand
left by the last mark. Earlier actions elsewhere cannot change them.

### Invariant weights

Fix any pattern of T and D at the twenty homes. The [stationarity
proof](CIRCULATION.md#3--stationary-reciprocity-for-all-settled-hands)
restricts to this pattern. With the score operator $G_h$ on the chosen
block and $B_h=e^{-\beta G_h}$, write $L_x=\bigotimes_h B_h$ at every
placement. Then $CL=L$. In fact, writing $\alpha(Q)=e^{-\beta Q}$,

$$
 (R_j L)_x=(11/80)\alpha(Q_j(x))\,I_j\otimes
             \bigotimes_{h\ne j} B_h .
$$

A ready filter maps $B_h$ to $\alpha(Q_h) I_h$ and a wait gives the
remainder. Quiet turns on ready inputs preserve these identities.
For a payment across an edge incident on $j$, each both-ready
outflow is replaced by the reverse inflow from the new placement,
with the same proposal probability and the same product of the two
$\alpha$ factors. A blocked payment stays put. The reversed branch
also marks $j$. The remaining marked branches stay at that placement
and summing the other replies leaves the displayed expression.
Since $(I-S_j)L=R_jL$, this strictly positive weight is invariant
under $K$.

### Why the limit is unique in the pattern

A fixed adjoint observable for $K$ is fixed for $C$ and conversely,
by multiplying its equation by $I-S_j^*$. For a fixed observable
$X$ of $C^*$, the [positive weight argument](CIRCULATION.md)
gives $X_y A=A X_x$ for every weighted branch $A:x\to y$.
At a fixed placement compare reserve answers wait/wait and
ready/wait. Their invertible quotient resolves each home score
because ready-to-wait amplitude ratios have distinct magnitudes
on distinct scores. Hence $X_x$ commutes with the score filters.
Remove them algebraically from both-ready quiet turns. The
[incident-edge commutators](FREE_INVARIANTS.md#at-well-funded-ledgers-a-maximum-contains-entire-blocks)
then act at just one home. Every load contact is quiet here,
including at the floor. The checked interval rank of 23 leaves only
the T and D projectors locally. Applying this to matrix coefficients
at each home makes $X_x$ scalar on the fixed pattern. Invertible
payments connect every placement, so the scalar is common.

For completeness, if $K^*X=\lambda X$ with $|\lambda|=1$, the same
weight argument with $R_jL$ gives $X_y A=\lambda A X_x$ on every
branch of $K$. Indeed the sum of the squared differences is
$K^*(X^\dagger X)-X^\dagger X$ at each placement, whose weighted
trace vanishes. Use the [two branches to one mark](CLOCK_LIMIT.md#two-ways-to-reach-the-next-mark)
on a reserve question at $j$ with neighbour $k$. With ready and
wait filters $M,W$ and proposal weight $\pi_0=1/600$, take

$$
 A=\sqrt{\pi_0} M_j W_k,\qquad
 H=\pi_0 M_j W_j W_k^2 .
$$

The second path begins with both waiting. Neither changes the
placement. Then $X_x A^2 H^{-1}=\lambda A^2 H^{-1}X_x$.
The diagonal of $A^2 H^{-1}$ is $M_j/W_j$. Distinct scores give
distinct moduli and equal scores give equal complex values. Any
nonzero matrix element of $X_x$ therefore forces $\lambda=1$.
Powers of the finite unital adjoint are bounded, excluding Jordan
growth there. The channel converges to its normalized invariant
weight on each pattern. This convergence applies to every preparation
within one pattern, at any initial placement, on the settled two-half
budget. All fresh answer probabilities are mixtures over the patterns,
since no later effect reads across blocks. The mean of any fixed
future test converges. Its limit may depend on the pattern elsewhere.

### Numerical prediction

At $j$ the 210 placements have multiplicities $m=(190,19,1)$
at prices $Q=(3,3.5,4)$. The ready-mark weights are proportional
to $m_i\alpha(Q_i)$. The local triplet at a late mark is uniformly
weighted on its three coordinates. Both listeners stay in T, so
the next readiness tends to

$$
 b=\frac{1+2e^\beta}{3}\,
 \frac{\sum_i m_i\alpha(Q_i)^2}{\sum_i m_i\alpha(Q_i)}
 = .86209914\ldots
$$

regardless of the pattern elsewhere. Thus the late score is $fb$.
The calculation checks the filter identities, all possible local
payment pairs, the mark branches, the local commutant and the price
multiplicities. The limit follows by the finite argument above.

## 2b · Scope for OW-08 and OW-29

This transfers a polarization-dependent *probability* through a
detector and a shared readiness condition. A classical choice of the
tag at 1 followed by the same local filters explains it. The last
pair's two units of load cost become one stable edge and two spare
halves. Electric identity, an independently carried radiative energy
and physical ranges are open. The convergence excludes a persistent
oscillation in the mean of a fixed fresh test at these ready counts
on this finite release. Transient responses and other clocks remain
possible. [One action and one motion](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and the [scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383)
need paired field evolution. No independent transverse wave, limiting
speed or common flight time follows from these answers.

From the repository root run
`python -B -m model.candidate_laws.duet.openwave.two_clocks`.
