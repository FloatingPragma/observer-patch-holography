# Finite corrections on the released electric guide

**Scope**: exact enclosures for the native model on the enrolled 18- and 20-dimer prefixes. The crystal limit and empirical matter-wave units require separate evidence.

Write $W$ for the number of equal-neighbour bonds. The wall arm has two parked double loads and odd $W$. The host arm has a parked double and a parked empty port, so $W$ is even. Both retain half stock on the same inherited $6,6,5,5$ material with every internal blank contact enabled. Local comparison of the unlike-contact phase and the exchange probability identifies the microscopic coefficients $C=65/2$ and $J=1/2$ in native units. The private zero-load reference on each degree-five port gives an additional $32$ for load $2$. The matched-host phase and the wall phase give the signed removal frequency $\Omega=E_h-E_w$. Two spatial fringe banks read the signed overlap of adjacent wall addresses. If $A$ is the one-wall path matrix with off-diagonal entries $-1/2$, the conditional one-wall comparison reads $\cos q=\langle A\rangle$, with $q$ in radians per wall step.

## Full generator from finite frames

The integer word check reconstructs every admitted 0/2 stock word from its equal-bond mask. An internal unlike exchange toggles the two adjacent equal-bond bits. For every represented word the verification checks its exact diagonal, the target of every represented or omitted exchange, and the complete number of available exchanges. Comparing those entries with the unreduced native matrix on four dimers checks both boundary preparations. The larger trial frames keep $W\le5$ for the wave and $W\le4$ for the host. [Word check and enclosure](length_bound.py) · [Native operator](long_wave_operator.py)

Let $P_0$ denote the least-wall subspace and $D_0$ its common diagonal. If $p=1$ for the wall or $p=0$ for the host, there are at most $(W-p)/2$ excess private doubles. Each requires a full dimer balanced by an empty dimer. Thus the diagonal outside $P_0$ lies below $D_0-(33/2)(W-p)$. At most $2W$ unlike exchanges preserve $W$, at most $W-1$ lower it, and at most $2n-1$ raise it. A lowering exchange from $W=p+2$ leaves this block. A Gershgorin bound with positive diagonal weight $(1/5)^{W/2}$ gives $H|_{P_0^\perp}-D_0\le-\gamma I$. The least-wall block has norm at most one in centered units. The interblock coupling has squared norm at most $(2n-1)(p+1)/4$ by its maximum row and column sums.

The high trial columns $U$ are rounded to dyadic vectors. The check computes the scaled integer products $U^\top U$, $U^\top H U$ and the full crossing residual Gram. With $\delta$ bounding the Gram defect, $P_E=U(U^\top U)^{-1}U^\top$ projects onto their span. The smallest eigenvalue of $P_0UU^\top P_0/(1+\delta)$ bounds $\|P_0|_{E^\perp}\|^2$ by a computable $t^2$. The centered generator on $E^\perp$ then has upper bound

$$\beta=-\gamma+(1+\gamma)t^2+2t\sqrt{(2n-1)(p+1)/4}.$$

Write $R$ for the coupling from $E$ to its complement, and $M$ for the generator on the orthonormalized frame. The complete residual supplies a bound $B\ge\|R\|^2$. For any $s>\beta$, completing the quadratic form gives

$$H-D_0 \le \bigl(M+B/(s-\beta)\,I\bigr)\oplus sI.$$

Use $s$ equal to the certified lower Ritz endpoint of the individual line. Interlacing yields its lower bound and the displayed inequality yields its upper bound. The verified disjoint intervals order all least-wall lines. Resolving the component in $E^\perp$ with the complementary resolvent and comparing the enclosed coefficients on $E$ with the other Ritz frequencies bounds each line's vector error. The conditional spatial comparison uses the variance of $A$ on the certified approximate projection. If the sine of the projected line angle is at most $a$, its expectation changes by at most $2a\sqrt{\operatorname{Var}(A)}+2a^2$. Outward trigonometric bounds then enclose $q$.

## A no-fit bulk reference and its boundary term

The same native word rule gives an independent second-order virtual exchange calculation. Let $t_d=J^2/d$ for the single-exchange denominators $d=33,65,97$. The unique host word has $n$ within-dimer terms of cost $65$, $n/2$ terms of cost $33$, and $n/2-1$ of cost $97$. For an interior one-wall word, two within-dimer exchanges move the wall on the least-wall subspace and the crossing bond is equal. The remaining inter-dimer excursions divide evenly between costs $33$ and $97$. The wave's second-order diagonal relative to the host therefore equals $-2t_{65}-t_{33}$ in the interior. At the left boundary the absence of one within-dimer move and reversal of the unequal inter-dimer count give the diagonal $-t_{65}-t_{33}+t_{97}$. At the right boundary it is $-t_{65}$. Two different wall positions share a virtual exit only through a triple of consecutive even wall bonds. This gives the distance-two off-diagonal $t_{65}$ and no other off-diagonal correction. The code enumerates and checks these contact counts at every even length through 44. [Exact local reference](length_bound_bulk.py)

With the fixed contact coefficients, the corresponding bulk expression is

$$\Omega_B(q)=C+2t_{65}+t_{33}-2J\cos q-2t_{65}\cos(2q).$$

It gives $m_B=4159/132$, frequency curvature $67/130$, and squared-frequency coefficient $c_B^2=278653/8580$. Local contact terms set these values in the native clock units. With isolated-contact uncertainty in common clock units, $V=C-J$, $t_{33}=J^2/(C+J)$, $t_{65}=J^2/(2C)$, and $t_{97}=J^2/(3C-J)$ express the same coefficients over their calibration intervals.

For a finite conditional one-wall read, let $p_L,p_R$ be its terminal wall-address probabilities. If $C_2$ denotes the mean of the signed distance-two overlap, the identity $C_2-\cos(2q)=2\operatorname{Var}(A)+(p_L+p_R)/2$ follows by applying $A$ twice on the finite path. The exact second-order frequency falls below $\Omega_B(q)$ by

$$b_n=4t_{65}\operatorname{Var}(A)+(2t_{65}+t_{97})p_L+(2t_{65}+t_{33})p_R.$$

The two endpoint probabilities and the nearest and next-nearest fringe comparisons identify this term. The numerical certificate bounds the variance and endpoint probabilities from the verified same-line frame. The residual $r_n$ is the certified full native host-minus-wall frequency minus the second-order comparison on that conditional projection. Integer interval bounds on both energies and a Rayleigh bound on this second-order operator enclose $r_n$, including the multi-wall excursions.

A coarser correction bound needs only the one-step fringe. In the staggered sign convention the sum of the squared adjacent differences of the normalized wall amplitudes is $2(1-\cos q)-p_L-p_R$. Also $\|A\|\le1$, so $\operatorname{Var}(A)\le1-\cos^2 q$. Consequently $p_L+p_R\le q^2$, $\operatorname{Var}(A)\le q^2$, and $0\le b_n\le(6t_{65}+t_{33})q^2$ for any one-wall profile on the declared finite path. The reported line-specific intervals use the sharper terminal and variance enclosures.

On the six enclosed modes $\Omega=\Omega_B(q)-b_n+r_n$. If $\eta$ bounds $|r_n-b_n|$, and $a=J+4t_{65}$, then for $q\le1/2$

$$
\begin{aligned}
|\Omega^2-m_B^2-c_B^2q^2|
&\le q^4\max\!\left(2m_B(J/12+4t_{65}/3),a^2\right)\\
&\quad+\eta\,[2(m_B+aq^2)+\eta].
\end{aligned}
$$

The first term follows from the cosine remainder and the second from the difference of squares. The frequency-scale bounds concern the exact modeled native material. If the independently measured clock unit has rate $h>0$ in native units, divide frequencies and frequency corrections by $h$, and divide squared coefficients and the squared error bound by $h^2$. The temporal and spatial instruments carry their own statistical and filter uncertainty. The result is a corrected finite approximation on the enrolled intervals. The short-prefix exact-shell failures constrain the tested finite protocols. [Short-prefix count comparison](low_wave_secants.json)

The receipt saves the outward bounds, physical addresses, exact local constants, dyadic scales and source digests. A read-only replay checks the independent local virtual-exchange terms, native reduction and line enclosures. [Receipt](length_bound.json)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m model.candidate_laws.interval_echo.openwave.row_30_native_wall.length_bound_bulk --check
~~~
