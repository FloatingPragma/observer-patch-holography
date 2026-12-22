# Which differences survive in late answers?

**2a · Observer measurements.** Changing the phase at home 0 changes
the probability of a ready answer at 15 at arbitrarily late visits.
The difference shrinks below any fixed resolution. Another distinction
survives. The twenty homes can recover the pattern of slow and fast
clocks with error below 0.15% using 384 fresh questions each.
In the limit the distribution of that pattern determines the best
probability gap for **every pair of openings**.

These are deductions from [Duet](../SPEC.md) on L0. All loads are
single, every seam is blank and every reserve is 3. Continue the
ordinary independent offers with all outcomes, including waits.
Allow arbitrary product hands and classical mixtures of such
preparations. There is no preparation label or outside reference
available to the reader.

Choose a home $h$ and a clock in advance. Count either all its questions
or just its ready answers, called ticks. Ignore everything through
mark $n$, including the contact that made it. A fresh test uses only
subsequent events. It may compare any finite set of fresh answers and
settings. Count outcomes on all runs. A copied earlier answer, an
absolute version number, a selection on the ignored history or a
conditional probability on a rare accepted subset falls outside this
test. Retaining the old journals can preserve more information.

## A difference at arbitrarily late visits

Use the [quiet echo](QUIET_ECHO.md) with triplets T at 0, 6 and 15.
At every other home use an independent uniform mixture in the
upper doublet D. The reference preparation
puts the three triplets independently in the mixture

$$
B=\operatorname{diag}(1,e^{-\beta},e^{-\beta})/Z,\qquad
Z=1+2e^{-\beta},\quad \beta=1/16.
$$

Declare that reference empty for this comparison. Only home 0
changes its preparation. Write $Y$ for the Pauli matrix with
$Y_{01}=-i$, $Y_{10}=i$ and zeros elsewhere in the supplied triplet
frame. Prepare $B+Y/4$ or $B-Y/4$. Both are mixtures of allowed rays
since the smallest eigenvalue of $B$ exceeds $1/4$. The score
probabilities are unchanged. The experiment supplies the mixtures.

Let $\delta_n$ be the difference in probability of ready on **15's
third question after its $n$ ignored marks**, for the plus launch
minus the empty reference. At $n=0$ the
[certified phase interval](quiet_echo.json) gives

$$
-7.025\times10^{-17} \le \delta_0 \le -6.975\times10^{-17}.
$$

The phase pair of the echo differs by $Y$, so linearity gives one
quarter of that contrast here. The minus launch reverses the sign.
For each of the three comparisons, at least one of **every 729
consecutive delays** has nonzero contrast. This includes arbitrarily
late fixed question numbers when $h=15$ counts questions.

### Proof of the finite gap between nonzero contrasts

Fix the T and D pattern. The D turns are invisible to subsequent
answers because readiness in D is scalar. Retain the T sites only.
Use the [backward channel](QUIET_DECAY.md) $\Phi$ for one mark of 15.
It takes a test after the mark to the effect giving its probability
before the mark, averaging over every intervening history.
For a single draw, let $F,H$ sum the probability-weighted backward
maps on the branches missing and making that mark, respectively.
Then $\Phi=(I-F)^{-1}H$. The series in $F$ converges because a mark
has probability at least $r e^{-3\beta}$ on every draw, with
$r=11/80$ the probability of touching 15.

In fact $\Phi$ is invertible. Use the operator norm induced by
the ordinary Frobenius norm of effects. The map $H/r$ averages
over proposals touching 15. For a question all outcomes count.
For a tick only 15 must be ready. On a passive comparison the maps
factor. At one T site the ready and wait amplitudes are $r_j,w_j$
from [the filter](../candidate.py). With all outcomes, each matrix
entry is multiplied by $\bar r_j r_k+w_j w_k$. Its distance from
1 is at most

$$
\left|1-\sqrt{gm}\,e^{i\beta}-\sqrt{(1-g)(1-m)}\right|<0.055,
\qquad g=e^{-3\beta},\quad m=e^{-2\beta}.
$$

Requiring ready gives $\bar r_jr_k$ with distance below $0.18$.
At D the multipliers are 1 and $d=e^{-\beta(3-\gamma)}$ respectively,
where $\gamma=(3+\sqrt5)/2$. All these factors have modulus at most
one. Telescoping a product of up to five bounds its distance from
one by $0.18+4(0.055)$.

On load offers replace the both-ready term by its turned version.
Averaging the two signs of the turn multiplies matrix units in
the generator basis by $\cos((a-b)\pi/6)$. On T–T the generator
is the difference of two commuting port projectors, with eigenvalues
in $\{-1,0,1\}$. On T–D only one projector acts on the retained
effects, and on D–D there is no correction. The averaged rotation
differs from identity by at most $1/2$ in this norm. The both-ready
filters are contractions. Thus

$$
\|H/r-I\|\le 0.18+4(0.055)+1/2=0.90<1 .
$$

For the fixed third-answer effect $E$ and launch difference $\Delta$,
$\delta_n=\operatorname{Tr}(\Delta\Phi^n E)$. With three T homes
the space of effects has dimension $9^3=729$. The characteristic
polynomial of $\Phi$ has nonzero constant term, so Cayley–Hamilton
gives a recurrence that runs in both directions. A string of 729
zeros would force $\delta_0=0$, a contradiction.

This meets the strict [excitation and lasting difference
definition](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L149)
for those preparations and tests. The definition asks for unequal
probabilities arbitrarily late. It imposes no lower bound on their gap.
Inverting the recurrence is a proof step. It gives no physical
operation for undoing a measurement and no practical count of
repetitions to resolve the late contrasts.

## What stays readable with a fixed accuracy?

**1 · Substrate.** Every filter and turn preserves the two blocks
at each home. The joint effect of every finite record is block
diagonal in the entire pattern $\omega\in\{T,D\}^{20}$. Hence each
opening gives exactly the same record law as a mixture over patterns,
with weights given by the joint block projections. This representation
also covers coherent hands. For a product opening the weights factor.
For a mixture, average the product weights without assuming independence.
A block label is an inference from answers. It takes no extra draw
or direct reading of a hand.

The recurrence argument extends to these mixtures. Take a direct
sum of the invertible maps for the different patterns and weight
each initial block by its pattern probability. The dimension is at
most $(9+1)^{20}$, with nine operator coordinates for T and one
for D per home. Thus **any** fixed test on fresh records that
distinguishes two preparations at the opening also distinguishes
them at arbitrarily late delays, provided the same test can be
repeated after the chosen mark. This statement concerns exact
probability differences on a single release.

Write $p_\omega,p'_\omega$ for the two distributions of patterns.
Let $D_n$ be the supremum of the absolute probability differences
over fresh binary tests after $n$ marks of $h$. Write
$V=\tfrac12\sum_\omega |p_\omega-p'_\omega|$, the total variation
distance between the pattern distributions. Then

$$
 V\ \le\ D_n\ \le\ V+
 \sum_{\omega}\min(p_\omega,p'_\omega)
 \min\left(1,\frac{q_\omega^n}{2}
 \sqrt{\operatorname{Tr}(\Delta_\omega^2\tau_\omega^{-1})}\right),
 \qquad \lim_{n\to\infty}D_n=V .
$$

For patterns with common weight, $\Delta_\omega$ is the difference
between the normalized initial density matrices on the T sites
in that pattern. The [decay proof](QUIET_DECAY.md) gives the upper
bound on each common part. The remaining unmatched weight totals
$V$ on either side and can contribute at most $V$. Here
$\sigma_\omega$ is the product of $B$ on T sites. For a question
clock or a D tick, $\tau_\omega=\sigma_\omega$ and $q_\omega=0.999912$.
For a T tick replace $B$ at $h$ by $I/3$ in $\tau_\omega$ and use
$q_\omega=0.999922$. The clock is fixed for the whole test.

For example, $\operatorname{Tr}(\Delta_\omega^2)\le 2$ and the least
eigenvalue of $\tau_\omega$ is at least $(e^{-\beta}/Z)^{20}$.
After 350,000 ignored marks the excess over $V$ is below
$7.19\times10^{-8}$, uniformly over the two openings and the length
of the fresh test. For the two quiet echo launches $V=0$.

### 2b · A finite comparison for the lower bound

Take $h=15$ for example. On the [shared event lists](HISTORIES.md)
locate its first question after the ignored marks. Include that
event and all its successors in the order generated by shared
contacts and local question order. Each home begins counting
**after its own first event in this set**. This rule uses only
the selected question as a starting point and subsequent contacts.
Every home eventually participates with probability one, since
each edge is proposed with positive probability on a connected
graph. Waits count. The observers can reconstruct the set after
journal delivery using the shared event identifiers, then omit all
earlier content and absolute indices from their scores. There is
no change to the proposals and no common time coordinate.

Apply the [384-question test](SECTORS.md) at each home. Call D
on at least 362 ready answers and T otherwise. Conditional on the
pattern and **any** earlier history, the next ready probability is
at most $m$ on T and equals $d$ on D. The binomial bounds there
give error below $0.000074$ per call. Even with correlations, the
chance of any error among the twenty calls is below $0.00148$.
All observers can compare the calls from the same matched records.

For an arbitrary window of $N$ questions take the midpoint
$(d+m)/2$ as threshold for the ready fraction. Coupling each
answer to a fresh uniform draw bounds either error by the
corresponding independent binomial tail. Hoeffding's inequality
bounds the total error by $\eta_N=20\exp[-N(d-m)^2/2]$, below
$0.0024$ at $N=2048$. Accept if the reconstructed pattern belongs
to the set where $p_\omega>p'_\omega$. The resulting probability
gap is at least $V-2\eta_N$. Arbitrarily long finite records give
the asserted lower bound on the supremum.

### A check on fluctuations

In a fixed pattern at $\sigma_\omega$, let $A_j$ be one home's
ready bit on its $j$th question and $P$ its ready effect. On T,
$P=\operatorname{diag}(g,m,m)$ at that home and the mean is
$u=3g/Z\simeq0.86392413$. On D, $P=dI$ and $u=d$. Put $L=P-uI$.
Write $\Phi$ here for that home's question channel. Offers missing
the home preserve $\sigma_\omega$. At its next question the
unnormalized output on ready is $P\sigma_\omega$, since the ready
filter makes the local T factor proportional to identity and a
joint turn only acts on two ready sites. Hence for $k\ge1$,

$$
\operatorname{Cov}(A_1,A_{1+k})=
 \operatorname{Tr}(\sigma_\omega L\Phi^{k-1}L),\qquad
|\operatorname{Cov}(A_1,A_{1+k})|
 \le v(0.999912)^{k-1},\quad
v=\operatorname{Tr}(\sigma_\omega L^2).
$$

Summing gives
$N\operatorname{Var}(\bar A_N)\le u(1-u)+2v/(1-0.999912)$.
On T, $v\simeq0.00064810$ and the bound is below 14.85.
On D, $v=0$. This variance estimate assumes the stationary
preparation. The pattern test above applies from any history.

## What the comparison establishes

Changing a single site from T to D changes its long-window call.
Changing only the relative phase between T and D is invisible
even at the opening. The echo changes a phase **within** T, where
a contrast can last indefinitely while falling below any fixed
resolution. In a control with the same proposals and filters,
replace each triplet port generator by its block diagonal part in
the two score spaces. This keeps turns within the score-one plane.
Home 0 prepared as $e_0$ or $e_1$ then has ready probabilities
$g$ or $m$ forever. That constant gap at identical T labels
violates the late bound and shows where mixing of scores matters.

The readable pattern stays at fixed homes. It supplies no trajectory
like the [moving sign](row_04/MOBILE.md), binding energy or calibrated
travel time. The [plane-wave persistence theorem](../../../../Lean/Geometry/FreeEvolutionPersistence.lean#L420)
assumes a specified flow. The local recurrence supplies no such flow,
transverse wave or dispersion relation. Processes carrying excess
reserve or changing a load fall outside this proof.
