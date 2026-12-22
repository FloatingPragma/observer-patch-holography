# What survives on the clock of a moving sign?

**A fixed detector's mean approaches a constant as the number of
ready marks grows. That constant can still distinguish two releases.**
When home 0 answers ready on its first question, the predicted
average price-corrected response at a later receiver is at least
.006922 higher in the limit than when 0 waits. The comparison uses
the preparation below. Individual histories can still show a beat.

Use one double or one vacancy at 0 on the full L0 sphere with blank
edges and reserve 19 at every home. Run the [Duet lottery](../SPEC.md)
without steering. The result applies both to a fixed home's ready
answers and to the ready answers of the travelling sign. Count the
**incoming** holder's answer, even when its partner waits. Change
holders after a move. The [transfer records](row_04/MOBILE.md) give
the order of these answers from local questions and shared handoffs.

[Calculation](clock_limit.py) · [Receipt](clock_limit.json).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.clock_limit
~~~

The numbers are predictions on the law. There is no new sample.

## 2a · A prediction for the next receiver

Start the double in $(e_0+e_3)/\sqrt2$ with the usual opening hands
elsewhere. Group releases by the first answer at 0. Start the
travelling count immediately **after** that answer, including any
change of holder. After $n$ subsequent ready marks take the next
question at the current holder. Let $Q$ be its incoming price and
score

$$Y_n=e^{Q/16}\,1_{\rm ready}.$$

Keep all questions and all misses, including waits. The score uses
the price in the receiving record. It is bounded on this budget,
though its upper bound is large. At a pure upper hand D its mean
is $d=e^{\gamma/16}=1.177775$. At any lower hand T its mean lies
between 1 and $t=e^{1/16}=1.064494$. These follow by multiplying
the [ready probabilities](../candidate.py) at each score by the
price factor. The next question at the holder is well defined.
Before then no action elsewhere can move it or alter its own price
or hand.

The [first-answer comparison](FREE_INVARIANTS.md) gives the two
upper weights $w_R=.540816$ and $w_W=.479706$. The convergence
proof below makes the late T mean $b$ the same after either answer,
regardless of the intervening ledger at that first question.
Consequently

$$
 \lim_{n\to\infty}
 \left(E[Y_n\mid R]-E[Y_n\mid W]\right)
 =(w_R-w_W)(d-b)\ \in\ [.006922,.010864].
$$

This prediction uses all first settings. For a pure T or pure D
opening the difference tends to zero. There is no estimate here of
how many marks suffice for convergence at reserve 19.

### A version with a bound at every mark

Require the first question at both 0 and 6 to be a reserve comparison
between them with choice 0 and 6 waiting. Compare the two answers at
0, then continue freely. The upper weights are unchanged from the
unrestricted first-answer prediction. Neither price changes. In
each pure preparation the ready and wait filters on 0 act as scalars
on its starting ray. The rest of the preparation after that question
has the same conditional distribution in the two groups. On a lone
sign, [coherence between the blocks](CARRIED_CURRENT.md) contributes
nothing to subsequent record probabilities.

Thus for **every** $n\ge0$ the same difference formula holds with
one $b_n\in[1,t]$ in place of $b$. At $n=0$ the holder is still 0
and $b_0=1$. Here are the joint match and next-answer predictions
on the mixed-score preparation.

| First answer at 0 | Match per opening | Next ready given match | Mean corrected score |
|---|---:|---:|---:|
| Ready | .00175555 | .334305 | 1.096144 |
| Wait | .00353078 | .330992 | 1.085280 |

The program checks these rates directly and gets zero difference
in the two sharp controls. This finite comparison uses a specified
early record. The unrestricted limit above needs no such selection.

## 1 · Why the means converge

Let $x$ denote the loads, prices and signed edges. Use the reachable
ledgers and the joint hand space of [the fixed observable proof](FREE_INVARIANTS.md).
For a repeated test its expected score at $x$ has the form
$\operatorname{tr}(\rho F_x)$ with $F_x$ Hermitian and fixed as the
mark count changes. This includes probabilities of fixed future
records, summed over any intervening misses. For example the operator
for $Y_n$ at the count boundary is diagonal on the current holder,
with entries $1,t,t,d,d$.

Choose the marker $h=h(x)$ before each offer. It can be a named home
or the current holder. Split the proposal channel $\mathcal C=R+S$
into branches with a ready answer at $h$ and all others. A mark has
probability at least $(11/80)e^{-323/16}$ given any past. The channel
to the next mark is therefore $K=R(I-S)^{-1}$, with all intervening
waits and unrelated questions summed. It is trace preserving.
Multiplying by $I-S^*$ shows that $K^*F=F$ exactly when
$\mathcal C^*F=F$. The [classification](FREE_INVARIANTS.md#1--classifying-the-conserved-readings)
gives precisely the span of identity and the upper projector on the
current holder. This step alone would allow an oscillating mean
whose averages converge.

### Two ways to reach the next mark

Write $\Phi=K^*$ on complex matrices. Suppose
$\Phi X=\lambda X$, $|\lambda|=1$. Normalize the maximum operator
norm of $X_x$ over ledgers to one. At a maximizing ledger choose
unit vectors $u,v$ with $X_xu=v$. For every $m\ge1$ let $L$ run
over the weighted branches of $K^m$ from $x$ to their final ledgers
$y$. Then

$$
 \sum_L\|X_y Lu-\lambda^m Lv\|^2\le 1+1-2=0.
$$

The first two terms use completeness and $\|X_y\|\le1$. The cross
term uses $(\Phi^m X)_x u=\lambda^m v$. Hence every branch separately
satisfies $X_yLu=\lambda^m Lv$.

Choose any neighbour $j$ of $h(x)$ and one particular reserve
proposal on that edge with weight $\pi_0=1/600$. Write $M$ for the
ready amplitude and $W$ for the wait amplitude. Both are invertible
diagonal matrices at the allowed prices. Consider two branches,
each giving exactly **one** mark and returning to $x$.

* In $A$ the marker answers ready and $j$ waits.
* In $B$ both wait once on that proposal, then the same proposal
  gives the answers of $A$.

No payment or turn occurs in either branch. In particular the
holder is unchanged even for the travelling clock. The two commuting
matrices are

$$
 A=\sqrt{\pi_0}\,M_hW_j,\qquad
 B=\pi_0 M_h W_h W_j^2.
$$

Set $c_g=M_h(g)/W_h(g)$ for $g=0,1,\gamma$. Their squared moduli
are $p_g/(1-p_g)$, strictly increasing in $g$ because
$p_g=e^{(g-Q_h)/16}$. The diagonal entries of $A^2 B^{-1}$ are
exactly these three values $c_g$. In particular

$$
 P(A,B)=\prod_{g=0,1,\gamma}(A^2-c_g B)=0.
$$

Each monomial is a branch word of **three through six marks**.
Apply the branch equality term by term. This gives
$0=X_xP(A,B)u=P(\lambda A,\lambda B)v$. On any nonzero coordinate
of $v$ of score $g$ this requires $\lambda c_g=c_\ell$ for some
$\ell$. Distinct moduli force $\ell=g$ and $\lambda=1$. The use
of $B^{-1}$ is algebraic. Only the two ordinary branches enter the
test. The checker verifies the branch identity at all twenty homes
and after transfers of both signs. The score argument covers every
price without an enumeration.

### The limit on the whole domain

The unital map $\Phi$ is a contraction in maximum operator norm,
by the same stacked-branch representation. Its powers are bounded,
so it has no nontrivial Jordan blocks on the unit circle. On the
finite direct sum the remaining eigenvalues have modulus below one.
Thus $\Phi^n F$ converges to a fixed observable. Its expectation
has the form $b_T(1-w)+b_Dw$ with $w$ the initial upper weight of
the sign. This proves convergence of the ordinary means at successive
marks and supplies the common $b=b_T$ used above. No extra joint
quantum preparations are required. The operator argument applies
to every physically reached conditional input.

## 2a · Could a detector see a persistent beat?

Here is a **separate control** with a supplied terminal probe. Put
all reserves at 3, edges blank, one double at 0 in
$(e_0+e_1)/\sqrt2$ and every single in $e_4$. The checker tests all
180 settings. No ledger change is possible. Every load offer
touching 0 lacks funds for the moving alternative, so no turn acts on
0. Other homes stay in D. Keep the full lottery through $n$ ready
marks at 0.

On 0's next question require the 0–6 load setting that could move
the double, with probability $13/165$. As part of this terminal
apparatus supply one reserve half at each endpoint before readiness.
Keep the transfer and score one if 6 answers ready on its next
question. All other cases score zero. The external payment is used
only for this probe. The port-0 turn converts a relative phase into
a change in readiness at 6.

Let $p_0,p_1$ be the two sharp ready probabilities at price 3.
Summing every number of waits up to one ready mark multiplies the
excited-to-ground coherence by

$$
 z=\frac{\sqrt{p_0p_1}}{1-\sqrt{(1-p_0)(1-p_1)}}e^{-i/16}.
$$

The modulus is .99660144, strictly below one by Cauchy–Schwarz
since the two answer distributions differ. As a changed detector
during the exposure, use a common ready probability
$(p_0+p_1)/2$ for every score at 0. Keep the phase of each ready
amplitude and a real positive wait. This gives $z=e^{-i/16}$.
The gap is unchanged and the distinct-modulus premise fails.

Four reference readings on $e_0,e_1,(e_0+e_1)/\sqrt2$ and
$(e_0+i e_1)/\sqrt2$ determine the constant and the two coefficients
of $\Re(z^n)$ and $\Im(z^n)$. The calculation checks these against
the probe effect, sums the first native mark directly with remaining
wait probability below $10^{-14}$, and reads the undamped control
rays on the same terminal apparatus.

| Ready marks | Native filter at 0 | Equal ready probabilities |
|---:|---:|---:|
| 0 | .05370555 | .05370555 |
| 50 | .05239523 | .05228401 |
| 1,005 | .05301778 | .05370503 |
| 10,053 | .05299457 | .05370542 |
| 10,103 | .05299457 | .05228422 |

This comparison shows the detector can distinguish a surviving
rotation. The control has a blocked sign, changed filtering in one
arm and a funded readout. It gives no convergence rate for the
mobile release at 19.

## 2b · What the clock limits

The theorem concerns repeated use of **one fixed test** after a
specified number of marks, averaging over all intervening records.
A fixed earlier preparation or a completed earlier selection can set
the starting condition. No stationarity of the opening is needed.
Individual trajectories need not settle. Detecting a return, choosing
a special sequence of holds, conditioning on success with probability
tending to zero or letting the apparatus depend on the accumulated
history changes the question. The [selected phase measurements](DUAL_CLOCK.md)
and [first return](FIRST_RETURN.md) remain compatible with this limit.

For OW-03 and OW-30 the result excludes an undamped nonconstant
oscillation of such a mean on either stated clock. The theorem
does not assign a physical duration to a mark, identify a rest
energy or address every possible phase or correlation measurement.
