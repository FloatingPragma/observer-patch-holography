# Can a mixture of orders reproduce the two friends’ records?

**2a and 2b · [PC-001202](https://openrsi.foundation/openrsi-physics/commons/p/PC-001202/).** Alice and Bob each store the incoming target in a private quantum memory and send out a fresh bit. Wigner later compares both memories with a final report $Q$. Three pairs of replacement bits suffice to test the order. The best classical choice of order misses at least one of five ideal switch probabilities by **1/10**, and this bound is attained. The bound includes arbitrary quantum memory inside each ordered circuit. It concerns the specified summaries, with trusted interventions.

[Qian](https://openrsi.foundation/openrsi-physics/commons/r/PCR-2974/) and [Titov](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5478/) already give routed records and compare exporting a record with keeping it coherent. [Branciard](https://arxiv.org/abs/1603.00043) proves nonseparability of the switch for arbitrarily weak surviving control coherence. [Further work](https://arxiv.org/abs/2605.22807) studies which systems can be dephased. Here the result is an exact feasible region for one small set of observer comparisons, for every finite target dimension $d\ge2$ and arbitrary finite quantum report.

## The three replacement pairs

In the [route test](ROUTES.md), choose two labels $i,j$ whose permutations differ. Pick two laboratories reversed between them, with Alice first in $i$. All other laboratories apply identity. At the source prepare $(|i\rangle+|j\rangle)/\sqrt2$ and initial target $|0\rangle$. At their unique active arrivals Alice and Bob store the incoming systems as $A,B$ and send $|s\rangle,|t\rangle$ respectively, $s,t\in\{0,1\}$. Use trusted swaps with private blank or preset memories. The ideal prediction requires no stray copy of the arrival time or order beyond the calibrated route channel. Settings are free and have no advance path into the process. Sample the bits independently and use settings 11, 10 and 01, specified in advance. Setting 00 is unnecessary. No conditioning on a successful outcome is allowed.

Wigner receives the protected memories after both laboratories finish and discards the final target. For the resulting density operator $\rho_{st}$ on $ABQ$, write
$$
 \alpha=|01\rangle,\qquad \beta=|10\rangle,\qquad
 K=\langle\alpha|\rho_{11}|\beta\rangle .
$$
Here $K$ is an operator on $Q$. Estimate
$$
 a=p_{11}(\alpha),\quad b=p_{11}(\beta),\quad
 u=p_{10}(A=1),\quad v=p_{01}(B=1).
$$
All memory levels outside 0 and 1 count in the complement of the named events. On fresh 11 trials measure the positive event $(I+H)/2$, where
$$
 H=|\beta\rangle\langle\alpha|\otimes W+
 |\alpha\rangle\langle\beta|\otimes W^\dagger
$$
for a fixed unitary $W$ on $Q$. Its probability is $p_+=1/2+\operatorname{Re}\operatorname{tr}(WK)$. This is a binary test since $H^2$ projects onto the two selected memory patterns times identity. Three refers to the replacement pairs. The population and interference measurements are different final settings.

Let $N_{ij}=\mathcal N(|i\rangle\langle j|)$ for the calibrated final channel in the route model. The memories and final target contain $(0,s,t)$ in order $i$ and $(t,0,s)$ in order $j$. Thus at 11 the final targets coincide. The predictions with coherent memories are
$$
 a=b=1/2,\qquad u=v=0,\qquad K=N_{ij}/2 .
$$
Use the identity-slot calibration to fix $W$ with $\operatorname{Re}\operatorname{tr}(W N_{ij})=\|N_{ij}\|_1=\kappa$, by polar decomposition. Then $p_+=(1+\kappa)/2$. Positivity gives $0\le\kappa\le1$ by the block bound below. The witness applies to any preselected $W$ even if that calibration is inaccurate.

Exporting an inaccessible orthogonal copy of either friend's bit on 11 kills $K$ and leaves all four populations unchanged. Wigner then gets $1/2$. For a useful opposite control, let the final channel measure the order qubit in the $X$ basis and return only the classical sign. Then $N_{ij}=Z/2$ in the sign basis, and $W=Z$ gives $p_+=1$ with coherent private memories. Forgetting the sign gives $1/2$. Thus a **classical final report** can suffice. These are distinct procedures, with no retroactive change to a record.

## Exact region for a mixture of orders

The comparison class, after the source and idle laboratories are fixed, is a convex mixture of Alice-before-Bob and Bob-before-Alice quantum circuits. It includes arbitrary shared preparations, quantum memories and a common future output $Q$. Neither circuit can access a protected memory after its deposit. The choice of which active laboratory comes first must precede access to either setting. This includes classical adaptive choices of the order with other laboratories idle. This is a causal witness with trusted slots. A violation alone gives no device-independent certificate.

Assume the four numbers are probabilities and $a+b\le1$. Take the rectangle
$$
 \max(0,b+v-1)\le x\le\min(b,u),\qquad
 \max(0,a+u-1)\le y\le\min(a,v).
$$
An empty rectangle excludes the comparison class. Otherwise its **exact** allowed blocks at these populations are
$$
 \|K\|_1\le F_*,
 \qquad F_* = \max_{x,y}\left[\sqrt{(a-y)x}+\sqrt{y(b-x)}\right].
$$
If $ab=0$ the bound is zero. Otherwise, if the rectangle meets $x/b+y/a=1$, use $F_*=\sqrt{ab}$. If entirely below that line use both upper endpoints, and if above use both lower endpoints. The same region for the single event is $|p_+-1/2|\le F_*$.

**Necessity.** Split each output into the two subnormalized orders. Let $x$ be the Alice-first contribution to $b$ and $y$ the Bob-first contribution to $a$. Alice's first memory marginal is independent of $t$, including its branch weight. Thus $x\le u$ and $a-y\le1-u$ from the first Alice answers 1 and 0. Similarly $y\le v$ and $b-x\le1-v$. This proves the rectangle. In any positive block matrix the off-diagonal trace norm is at most the geometric mean of the diagonal traces. Factor the matrix as a Gram matrix and use Hilbert–Schmidt Cauchy–Schwarz. Summing this bound for the two orders gives $F$. Set $x=b\sin^2\theta$, $y=a\sin^2\phi$, with angles in $[0,\pi/2]$. Then $F=\sqrt{ab}\sin(\theta+\phi)$, proving the maximization rule.

**Attainment.** Use any point of the rectangle. Pick unit vectors $g,h$ for the future $Q$. At 11 build these subnormalized vectors in the respective orders,
$$
 \sqrt{a-y}\,|01\rangle g+\sqrt{x}\,|10\rangle h,
 \qquad
 \sqrt y\,|01\rangle g+\sqrt{b-x}\,|10\rangle h .
$$
Their squared norms are the branch probabilities. Skip zero branches. In the first branch prepare the normalized pair with $Q$, send the first half to Alice and retain Bob's half. Read Alice's replacement. On 1 forward Bob's half unchanged. On 0 discard it and send Bob a fresh chosen bit. Use the reverse procedure in the second branch. At 11 this gives $K=F|g\rangle\langle h|$.

The Alice-first branch supplies $x$ to $u$ and can add any amount up to $a-y+x$ to $v$. The second supplies $y$ to $v$ and can add up to $y+b-x$ to $u$. The spare probability $r=1-a-b$ can add any pair in $[0,r]^2$ without changing $a,b,K$. For the four corners use constant memory pairs 00 or 11, Bob first receiving 0 and Alice receiving 1 exactly when $t=0$, or the reverse policy. The rectangle says exactly that these capacities cover the residuals $u-x,v-y$. Finally mix choices of $g,h$ according to a singular value decomposition, using opposite signs for unused weight. This realizes every block in the trace-norm ball. The construction matches the listed data. It need not pass the separate route calibration or match other observed blocks.

## Sharp uniform error

Compare the five event probabilities to the ideal $(1/2,1/2,0,0,(1+\kappa)/2)$. The smallest maximum discrepancy over the comparison class is
$$
 e_* = \frac{\kappa+2-2\sqrt{1+\kappa-\kappa^2}}{10}.
$$
Indeed at error $e\le1/4$ one has $x+y\le u+v\le2e$ and by Cauchy–Schwarz
$$
 \kappa/2-e \le F_* \le \sqrt{2e(1-2e)} .
$$
The last bound follows pointwise from $F^2\le (a+b-x-y)(x+y)$. The first crossing gives $e_*\le1/10$. It is attained with $a=b=1/2$, $x=y=u=v=e_*$ and $h=Wg$. For data with uncertainty, reject only if the joint confidence region misses the allowed region. A uniform radius about the ideal point strictly below $e_*$ suffices.

Consequently any nonzero $N_{ij}$ across distinct routes gives a witness under these preparations. Conversely if all such blocks vanish, dephasing only the **order** at the source changes no predictions of the route model. One may choose the order by measuring that label, preserving coherence within each identical-order group. This conclusion requires the [route characterization](ROUTES.md). The bounds for the raw records require only the stated comparison class and protected interfaces.

[Replay](order.py) with `python3 -IBS order.py`. The checks use rational arithmetic for both controls, the ordered constructions on a population grid, exact radical comparisons and the uniform error examples.
