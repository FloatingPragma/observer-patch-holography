# Two constraints on a repair with feedback

A rule can conserve every unit, treat the ends equally and respect the opening statistics so well that it almost never reaches consent. Conversely a rule can let the field steer motion and still settle in polynomially many passes with high probability. The two statements concern different classes. Both use the same test for consent as [Unison Spindle and Loom](../../../unison_loom/law.py). The final law remains open.

[Experiment](README.md) · [Local rule](rule.py) · [Independent checks](test_first.py)

## 1 · Substrate

Consent means that vacancies or doubles have disappeared, possibly both. Check it at the opening and after each complete pass. These are counts of operations. No conversion to elapsed time is assumed.

### An obstruction for a stationary opening

Suppose the continuing process before applying the first hit stop has the same load distribution at each check as the ordinary independent opening. One home has probabilities $(1,5,1)/7$ for loads $(0,1,2)$. The one check probability of consent on $n$ homes is

$$
q_n=2(6/7)^n-(5/7)^n.
$$

This counts the two possible absences and subtracts the all single case. The first hit probability by pass $T$ is at most $(T+1)q_n$. The union bound needs no independence between passes. One may continue a stopped rule for the proof only if a process with these marginals really agrees with it through the first hit.

At fixed total load $n\pm d$, condition the opening on that total. The exact one check probability under preservation of this conditional law is

$$
q_{n,d}=\frac{\binom nd5^{n-d}}
{\sum_{k=0}^{\lfloor(n-d)/2\rfloor}\binom nk\binom{n-k}{k+d}5^{n-d-2k}} .
$$

Here $k$ counts the minority marks and $k+d$ the majority. Only $k=0$ gives consent. This is an ensemble statement at a given total. Choosing a particular initial arrangement changes the ensemble.

One example redraws two loads at each appointment according to their opening weights conditional on their sum. For sum two it gives $1:25:1$ to the three ordered pairs. Such a redraw preserves the full product law and each fixed total law. Any composition in an externally fixed order does too. The same obstruction applies to other kernels with those marginals even without detailed balance. A schedule selected from current loads needs its own invariance proof.

On 320 homes the upper bound through 10,000 passes is $7.553\times 10^{-18}$ for the product opening. At fixed total 320 the bound is $4.156\times 10^{-42}$. [Enumeration](test_first.py) checks the weights independently through seven homes. The [calculator](report.py) uses integers for the fractions.

### A cost of leaving that reference

Let $R$ be such a reference on histories up to first consent or the pass limit. Let $P$ be an alternative on the same recorded histories. Let $p$ be its probability of consent by the limit and $q$ the upper bound above capped at one. When $p>q$, grouping by consent and applying the log sum inequality gives

$$
D(P\Vert R)\ge p\log(p/q)+(1-p)\log((1-p)/(1-q)).
$$

Indeed the grouped divergence is decreasing in the reference probability below $p$. A law guaranteeing consent by pass 10,000 on the 320 home product ensemble needs at least 56.87 bits relative to this reference. This is a relative entropy of path distributions. It does not charge a physical heat or a minimum number of memory cells. For a controller that changes only the initial distribution by a density ratio bounded by $2^b$, the event probability can increase by at most that factor. In that narrower class the same number bounds $b$ from below.

The [A3 specification](../../../../../Lean/ObserverPatchHolography/CoreAxioms.lean) asks for a compatible reference and a unique weighted minimum under the recovered constraints. It does not say the time evolution preserves the opening distribution. This obstruction tests a choice of reference dynamics. Native strict loss already breaks stationarity. Its [whole history count](../../conditional_entropy/INCIDENCE.md) and this bound are compatible.

### A polynomial bound for the fair rule

Use a finite connected graph with $n\ge2$ vertices, diameter $d_G$ and maximum degree $\Delta$. In one pass visit every edge exactly once in a fixed order. Fix the entire sequence of orders independently of the fresh randomness before starting. When the rule compares a vacancy and double it produces two singles. At a single and a mark it swaps with probability one half independently of earlier comparisons. Equal loads remain equal.

Give each original mark a name for the proof only. Flip a fresh fair transposition coin at every edge. At an odd contact this represents the observed choice exactly in distribution. At two equal marks let the transposition exchange their names invisibly. At opposite marks remove both names. If consent has not occurred by pass $T$, at least one original vacancy and one original double have survived throughout. Those two names would follow the same paths in a process which exchanges names everywhere and kills this particular pair only when both occupy the currently serviced edge. They cannot have met there. This comparison can overcount survival.

Use vectors on ordered pairs $(x,y)$ with $x\ne y$. The update $P_e$ of the comparison process is an orthogonal projection. It kills the two coordinates occupying edge $e$, averages coordinates exchanged by its transposition when just one end is occupied, and leaves the rest fixed. Put $Q_e=I-P_e$. For any real vector $f$,

$$
\|f\|^2\le 2(n-1)d_G\sum_e\|Q_e f\|^2 .
$$

To see this, hold $y$ fixed and take a shortest path from $x$ to $y$. Telescope $f(x,y)$ through the points before $y$ and finish at zero. Each step uses the difference on a transposition pair, whose squared contribution in $\|Q_e f\|^2$ is half the squared difference. The last step uses a killed coordinate with full weight. Apply Cauchy–Schwarz with at most $d_G$ terms. For this $y$ there are only $n-1$ starting points. Summing over $y$ uses disjoint first-coordinate moves and distinct killed coordinates.

**Effect of one pass.** Write $f_0=f$, $f_j=P_{e_j}f_{j-1}$, $r_j=f_{j-1}-f_j$ and $S=\sum_j\|r_j\|^2$. By orthogonality the squared norm falls by $S$. Let $B_j$ restrict to ordered pairs touching an endpoint of $e_j$. Each coordinate belongs to at most $2\Delta$ such sets. On the direct sum over appointments,

$$
\begin{aligned}
Q_{e_j} f &= r_j + Q_{e_j}\sum_{k<j}r_k,\\
\sum_j\left\|B_j\sum_{k<j}r_k\right\|^2
&\le (2\Delta)^2 S.
\end{aligned}
$$

For the second inequality each coordinate is changed at most $2\Delta$ times and counted at most $2\Delta$ times. Apply Cauchy–Schwarz to each partial sum. Since $Q_{e_j}=Q_{e_j}B_j$ is a contraction, the triangle inequality gives $\sum_e\|Q_e f\|^2\le(1+2\Delta)^2 S$.

Set $C=2(n-1)d_G(1+2\Delta)^2$. Thus each pass contracts squared norm by a factor at most $1-1/C$. **For the product argument fix the sequence of orders independently of the transposition coins.** Starting at one ordered pair the surviving probability is the sum of the vector entries, at most $\sqrt{n(n-1)}\exp(-T/(2C))$. A union bound over the original opposite pairs gives

$$
\Pr(\text{still active after }T)\le n^3\exp(-T/(2C)).
$$

The native bookings have the same externally chosen order throughout. In general an order selected using the earlier random positions would invalidate the fixed product argument. The estimate holds for every initial load arrangement and is intentionally conservative.

### Which feedback can this proof tolerate?

Keep the same fixed schedules and deterministic strict losses. At an odd contact the controller can use the entire past. Let $p$ be its conditional probability of an exchange given the previous load words. Compared with fair repair, either outcome has probability ratio at most $2\max(p,1-p)$. Suppose every active prefix of $T$ passes satisfies

$$
\sum_{\rm odd}\log(2\max(p,1-p))\le K_T .
$$

Multiplying conditional probabilities and summing the active prefixes gives

$$
\Pr(\text{still active after }T)\le n^3\exp(K_T-T/(2C)).
$$

The comparison only uses load histories. Never condition on the present coin when computing its probability.

A single can exercise an arbitrary decision at its first meeting with a mark. A hold spends this right too. Every strict loss supplies two new singles. The number of rights ever used is therefore at most $n-|Q|$, where $Q$ is the opening total minus $n$. Eligibility follows from the load words alone. At all other odd contacts the conditional coin is fair. Thus $K_T\le(n-|Q|)\log 2$. For any $0<\delta<1$, the following number of passes suffices for failure probability at most $\delta$:

$$
\left\lceil2C\big[3\log n+(n-|Q|)\log 2+\log(1/\delta)\big]\right\rceil .
$$

This proves almost sure settlement with polynomial mean by summing the tail beyond this threshold at fixed $\delta$. It does not give a short deterministic stopping time for every random tape. A useful generalization permits feedback at every visit. If the probability ratio on odd visit $j$ of a seam is at most $1+1/j$, the sum telescopes to at most $|E|\log(T+1)$ for edge set $E$. The same exponential eventually dominates this term. This is a sufficient condition. Failure to meet it is inconclusive.

### A separate allowance for pair creation

Even operations outside the fair support can be handled in a different class. Suppose the repair runs on a stream of fresh fair transpositions and changes the default operation in at most $k$ passes. It may choose those changes after seeing the current inputs. Divide $(k+1)L$ passes into $k+1$ fixed blocks of $L$ passes. A history still active at the end must contain an unchanged block during which the fair process from the opening loads of that block also stayed active. Its probability is bounded by

$$
(k+1)n^3\exp(-L/(2C)).
$$

Condition on the past at each block opening and apply the union bound. Conditioning on the absence of interventions inside the block would be invalid. A tail bound for exceeding the intervention allowance can be added if the allowance is random. This route permits controlled restoration of a lost pair. It does not cover unlimited creation at every meeting of singles. The [earlier terminal count](../reaction/README.md#why-limit-the-opportunity-to-return) gives an obstruction for a different class.

## 2a and 2b · What the bound establishes

Observers can count rights and losses and compare them across the delivered histories. The probability calculation assumes fresh randomness and the declared schedules. It makes no prediction about how much proper time separates these appointments. A controlled response to the field and the feasibility of settlement can now be checked independently of whether that response is the dynamics of matter.
