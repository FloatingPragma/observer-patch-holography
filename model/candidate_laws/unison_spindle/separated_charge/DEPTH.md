# Can a moving hand distinguish two fields with identical outward sums?

**Yes for the specified couplings.** With the native rates, the signs on Unison Spindle and Loom reject a hand coupled to the first of two or more equal layers, even allowing one phase offset per directed pair. With fixed phase calibration the signs also [exclude a larger family](#what-if-the-layers-connect-differently). A hand that reads the sum remains exactly tied. The final law remains open.

Use the 192 [level 2 preparations](README.md#replay) and the deliveries to homes 0 and 319. These are retrospective comparisons. The [first plan](DEPTH_PLAN.md) followed the electric test. The [broader test](PASSIVE_PLAN.md) followed the first result and uses the same records. The tests share data and their risks refer to the specified sampling model, not to the full history of model selection.

Both exclusions also hold on [64 fresh paired preparations](CONFIRM.md#results) with the tests fixed before generation.

## 1 · Substrate

### Compare a boundary reading with a sum

Let $D$ be contact incidence, $L=DD^\top$ and $q$ the load relative to initialization. The minimum squared screen field with this source is $D^\top v$ with $v=L^+q$. Stack $h$ copies as in the [cost calculation](COST.md). For a source in the first copy let $v_h$ be the minimizing potential there. Equal vertical and horizontal conductances set the scale. The horizontal gradients sum to $D^\top v$ for every $h$. Keep the other components, including the circulation, unchanged. All opening and closing electric predictions agree when the meters read that sum.

For each positive eigenvalue $x$ of $L$, the interior potentials obey $(2+x)u_j=u_{j-1}+u_{j+1}$. On the far end put $u_h=u_{h-1}$, numbering from zero. At the source $(1+x)u_0-u_1=q_x$. Write $r=2/(2+x+\sqrt{x^2+4x})$. Substituting $u_j=A(r^j+r^{2h-1-j})$ gives the ratio of the first potential to the sum,

$$
f_h(x)=\frac{(1-r)(1+r^{2h-1})}{1-r^{2h}}.
$$

It decreases from one to $1-r$. Eliminating the last layer also gives $f_{h+1}=1/(1+1/(x+f_h))$. The [reader](depth.py) checks this recurrence and the [tests](test_depth.py) solve the entire stack without a spectral decomposition.

### What changes in a sign?

The [native step](../../unison_loom/ACTION.md) drifts a link after the transfers. In the alternate explanation let the hand feel only $D^\top v_h$ in the gradient part of that drift. At write $t$ the cumulative omitted potential is

$$
w_t=\frac13\sum_{k<t}(v(q_k)-v_h(q_k))
$$

for inventories after the completed reports $k$. The factor $1/3$ is the native link setting. Each link now has the extra factor $\exp[-(D^\top w_t)_e Y]$ for the central generator $Y$ with entries $i/3$ and $-i/2$ on the two blocks. These factors commute with both blocks and telescope on every ring, preserving all loop products and the corresponding kicks. The same opening contrasts therefore give the same turns and assignments. This is a proposed interpretation of the records. The law never ran an extra spatial grid.

Follow the hand through the actual swaps at this write, from $i$ to $j$. A swap in any previous write would already have caused a read and reset at that close. The new relative phase is therefore $\phi=5(w_t(i)-w_t(j))/6$. With the [two native amplitudes](../clock.py) $a,b$ put $c=|a|^2+|b|^2$ and $z=2\bar a b$. The native positive sign probability is $c+\Re z$. The first-layer version is

$$
c+\Re\{z\exp(i\phi+i\alpha_{ij})\}.
$$

The phase offset $\alpha_{ij}$ may differ across ordered pairs, remaining fixed across all their readings. Hold the contact pulses, reset, two free rates and detector law fixed. Moving here means at least one exchange, including a return in the same write. The comparison uses the first 52 active reports or all of them if fewer. These are report counts. They give no calibration of proper time.

This is the central case of [conjugation of a based loop](../../../../Lean/Screen/HolonomyInterference.lean#L211). The same endpoint operation need not cancel between the two detector references on an open path.

## 2a · Observer measurements

### Bound every fixed phase without fitting signs

Construct the weights before revealing the signs. For each pair regress $\Re z$ against the real and imaginary parts of $b'=z\exp(i\phi)$. Use the residuals $a_i'$ as weights. Even if the calculation leaves some alignment, the weighted alternate response above $c$ is bounded by

$$
B=\sum_g\left|\sum_{i\in g} a_i'b_i'\right|.
$$

For positive sign indicators $Y_i$, subtract $B$, the numerical allowance $10^{-6}\sum_i |a_i'|$ and any tail allowance from $\sum_i a_i'(Y_i-c_i)$. Divide by $\|a'\|_2$. Conditional on the contrast and transaction history the sign draws are independent in the native design and the proposed models. The triggers and resets do not depend on sign values. Hoeffding's inequality gives a one-sided threshold of $\sqrt{\log(1000)/2}=1.8585$ at risk 0.001 for each specified model.

Evaluate depths 2 through 63 separately. For all larger depths weight by the limiting prediction. On each eigenmode the omitted potential fraction differs from its limit by at most $f_{64}-(1-r)$. Sum the absolute phase contributions with these factors. Multiplying each bound by $|z|$ bounds its probability error. Include their absolute weighted sum. This cost after normalization was under $6\times10^{-11}$. Rejecting the **whole** family requires rejection at every depth. A true member would then also have been rejected.

Each law contributes 352,360 moving signs at 8,954 directed pairs. Two amplitude implementations differed by less than $8.7\times10^{-9}$ in the probability allowance calculation. The comparisons below give normalized contrasts, not counts of standard deviations.

| Law | Smallest margin | Depth there | Margin for depths at least 64 | Largest absolute native residual after allowance |
| --- | ---: | ---: | ---: | ---: |
| Spindle | 55.475 | 2 | 64.536 | 0.893 |
| Loom | 54.867 | 2 | 64.280 | 0.207 |

The simultaneous two-sided native threshold across the 126 contrasts is 2.252 rounded up at risk 0.01. No contrast rejected the native calibration. The numerical allowance is a sensitivity check under the specified arithmetic. It is not a formal error certificate.

### What if the layers connect differently?

Now **fix the phase offsets at zero**. Allow any finite connected undirected vertical network with at least two copies, using the same network at every home. Every copy must have at least one incident vertical edge of conductance at least one. Keep unit horizontal conductances. Use one fixed nonnegative unit-sum vector $p$ across copies for both injecting a source and reading its conjugate potential. For vertical Laplacian $V$ the retained fraction in mode $x$ is

$$
f(x)=x p^\top(x I+V)^{-1}p .
$$

Indeed the source vector in that mode is $p q_x$, and the potential obeys the corresponding linear equation. Summing the equations over copies still gives the native potential in that mode. In an eigenbasis of $V$ the fraction is a positive combination of $x/(x+\mu)$ with weights summing to $\|p\|^2\le1$. It is nondecreasing. By convexity in $p$ its maximum occurs at a single copy. Keeping just one incident unit edge there and removing all other conductances increases the inverse quadratic form, since it decreases the positive definite operator. The two-copy inverse gives $f(x)\le(x+1)/(x+2)$. The trivalent screen has $x\le6$ by bounding each squared difference by twice the sum of endpoint squares. Thus $1-f(x)$ is nonincreasing between one and $1/8$.

Let $m_j$ be the phase contributions in increasing order of screen eigenvalue before applying the loss fractions. Any nonincreasing sequence in $[0,1]$ is a convex combination of prefix indicators, including the empty prefix, by successive differences. The allowed phase lies in

$$
\frac18\sum_j m_j+\frac78
\left[\min_k\sum_{j\le k}m_j,\ \max_k\sum_{j\le k}m_j\right].
$$

The [calculation](passive.py) groups nearly equal eigenvalues and includes the change allowed by $|f'(x)|\le 1/(4x)$. Use the full cosine range over this interval **separately at every measurement**. Let $p_i^*$ be the point of the resulting probability interval closest to the native probability $p_i^0$. Weight by $u_i=p_i^0-p_i^*$. For any allowed mean $p_i$ one has $u_i(p_i-p_i^*)\le0$. Use the same one-sided comparison on $Y_i-p_i^*$ with the numerical allowance.

| Law | Weights above the allowance in magnitude | Margin | Native residual |
| --- | ---: | ---: | ---: |
| Spindle | 77,862 | 7.200 | 0.220 |
| Loom | 77,679 | 7.501 | 0.481 |

Both margins exceed 1.8585. Neither native residual exceeds the separate two-sided threshold 1.950 at risk 0.001. [Independent tests](test_passive.py) check direct solves on networks with several profiles, extrema inside the phase interval and the direction of the bound.

### Why a finite archive cannot settle the large-screen question

There is a counterexample if the conductance between layers has no independent lower bound. Keep the path and the same charge and hand couplings at the first layer, but give the vertical links a fixed conductance $0<\kappa<1$. Their contribution to the cost for prescribed currents is multiplied by $1/\kappa$. Thus the [spreading construction](COST.md#how-many-copies-suffice) still gives a bounded minimum for the two specified homes when $h$ grows at least as fast as $H_n$. The earlier upper bound divided by $\kappa$ suffices. The bound can be large.

Conversely, an injection in mode $x>0$ sees a diagonal entry of $(xI+\kappa V)^{-1}$ for unit path Laplacian $V$. This entry lies between $1/(x+\kappa)$ and $1/x$. The lower bound follows by allowing the potential only on the first layer in the variational maximum $2u_0-u^\top(xI+\kappa V)u$. For the upper bound drop the vertical term. The retained fraction is at least $x/(x+\kappa)$ for **every** depth. A moving hand with contributions $m_j$ therefore has absolute phase discrepancy at most $\kappa\sum_j|m_j|/x_j$. Its probability discrepancy is at most this times $|z|$.

On any finite set of these histories the sum of those coefficients over all sign readings is finite. Couple the two proposed sign streams using the same uniform draw at each read, with the specified resets independent of the answers. The union bound on any disagreement tends to zero with $\kappa$. All cut and loop predictions already agree. At any positive tolerance one can thus choose one sufficiently small **fixed** conductance for the full set and retain it along the larger screens. The two descriptions then differ arbitrarily little in the tested readings but give unbounded versus bounded minimum costs along that family. The finite comparison requires a lower bound on the coupling or another independently calibrated measurement to distinguish this limit. Choosing the conductance from the tolerance yields no independent prediction.

## 2b · Shared evidence

There is a general reason to ask what the hand reads. For a linear injection $Jq$ and graph Laplacian $K$ on a larger network, the minimum cost in the chosen units is $q^\top J^\top K^+Jq/12$. The conjugate reading, up to the factor $1/6$, is $J^\top K^+Jq$. This follows by differentiation on neutral changes. If **every** such voltage difference equals the native one, the cost on neutral sources is exactly the native cost. Any additive constant in the voltage vanishes against $q$. One cannot lower that minimum and preserve all conjugate readings in this class.

The signs test a more limited statement. They constrain the drift seen by each hand at the supplied calibration. They do not prove that the drift measures the derivative of a conserved energy. Coupling to the full sum reproduces the signs exactly. With a first-layer drift a path-dependent reference can also cancel the phase. Weaker vertical couplings, nonuniform connections, different source or detector profiles and additional channels remain open. No result here rules out a physical third direction or identifies a particle.
