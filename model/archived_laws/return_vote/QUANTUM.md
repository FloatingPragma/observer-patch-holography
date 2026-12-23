# Born probabilities on the next delivery

[Return Vote](README.md) · [Complete event theorem](../../../extra/machine_checked_finite_event_algebras.tex#L321-L364) · [Lean hypotheses](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L117-L152) · [Verifier](quantum.py)

**A finite positive result and a missing measurement.** On the last delivery at an incident corner, Return Vote gives a unique density matrix in the representation below for every prepared distribution of the earlier four words. It does so by a calculation on the delivered probabilities. The full event theorem requires more measurements than these observers can make by rereading the same book.

## Prepare and read

Use a home on a corner, for example home 3 at corner 6 on the 20-home screen. In its first two nonempty additions it receives four consecutive paired words there. A scorer groups preparations by the two signed directions $u,v$ at the ends of this chain. Each of the 144 ordered pairs occurs with positive probability in the ideal law. Two intermediate directions can always avoid a forbidden antipodal step. The detector sees the **third** addition at this corner, with each position identified. The scorer withholds the preparation labels from its decision rule. Earlier records remain available to check the preparation.

On a pentagon the detector gets one direction $x$. Write $(x,y)=(x,x)$ and $h=1$. On a hexagon it gets two ordered directions $x,y$ and $h=1+x\cdot y$. The [closed vote law](A3.md) gives the probability of each such result, up to normalization over the available results, as

$$
p_{uv}(x,y)\ \propto\ h(1+u\cdot x)(1+v\cdot y).
$$

All other factors cancel on conditioning. The two spellings of a direction have equal conditional probability. Divide by two per delivered word to retain each alias. No quantum update, probability sampler or measurement matrix occurs in [the circuit](law.py).

## A unique trace representation for these readings

Let $P_z=(I+z\cdot\sigma)/2$ in any orthonormal coordinates with Pauli matrices $\sigma$. The identity $\operatorname{tr}(P_uP_x)=(1+u\cdot x)/2$ suggests a factorization. For each detector result put $B_{xy}=hP_x\otimes P_y$, $S=\sum B_{xy}$ and $R_{uv}=P_u\otimes P_v$. Work on the support of $S$. Then

$$
E_{xy}=S^{-1/2} B_{xy} S^{-1/2},\qquad
\rho_{uv}=\frac{S^{1/2}R_{uv}S^{1/2}}{\operatorname{tr}(S R_{uv})}.
$$

The effects are positive and sum to the identity there. The prepared matrices are positive and normalized. Taking the trace of the product cancels the two square roots and gives exactly the probability above. Mixtures follow by averaging the normalized matrices. Events add over disjoint outcomes, with independent randomized readout allowed. **O1 holds on this family** because equal effects have equal weights on every such input. This constructs a representation. It does not assume the representation is the only possible physical account.

**Why uniqueness holds.** On a pentagon $S=4\Pi_{\rm sym}$ by the first two moments of the twelve directions. On the symmetric subspace of dimension three the $P_x\otimes P_x$ span nine real Hermitian directions. Their coefficients in the Pauli basis are the constant, linear and quadratic functions on the twelve vertices. Odd parts span three dimensions. In the even part absorb the constant into $x\cdot x$. Varying signs in each coordinate plane isolates the three off-diagonal terms. The three diagonal terms are independent because the cyclic rows proportional to $(1,\phi^2,0)$ have determinant $1+\phi^6$. This gives $3+3+3=9$.

On a hexagon the positive terms omit exactly the twelve pairs $y=-x$. For each fixed $x$ the remaining $y$ contain three independent antipodal pairs, so their $P_y$ span all four Hermitian directions. Varying $x$ gives dimension sixteen. Thus $S$ has full support of dimension four. In both cases the invertible transformation on the support preserves the span. The probabilities determine a unique density in this representation. The input family also spans by compression of the spanning products $P_u\otimes P_v$ and invertible weighting. Hence the probability table has rank 9 or 16. No smaller complex matrix dimension fits those ranks.

The [numerical check](quantum.py) compares 22,464 entries with these ideal conditional laws. The ranks above are analytic. The saved trials check particular delivered records. They cannot estimate all those probabilities exactly.

## A sharp question the detector lacks

Choose equal priors on $(e,e)$ and $(e,-e)$ on a pentagon for a native direction $e$. Their symmetric projections are orthogonal, so the projector onto the first would identify the input without error. With $t=e\cdot x$ the two distributions of the actual third delivery are

$$
p(x)=(1+t)^2/16,\qquad q(x)=(1-t^2)/8.
$$

For every randomized decision using the same rule on both inputs, the average error is at least

$$
\frac12\sum_x\min(p(x),q(x))=\frac{7-\sqrt5}{16}\simeq 29.77\%.
$$

The dot products $1,-1,1/\sqrt5,-1/\sqrt5$ occur with multiplicities $1,1,5,5$. Selecting the more likely label at each answer attains the bound. Retaining both spellings leaves it unchanged. [Lean](lean/Blind.lean) checks the general lower bound and the contradiction if an independently calibrated effect requires smaller error. This preparation and calibration are the written application. O2 applied to the sharp effect and zero already fails.

## Why changing the matrix dimension cannot repair a common journal

Consider any two distinguishable preparations with laws $p,q$ on one finite record $Y$. Assume every experiment processes $Y$ with its own input-independent rule, and each complete experiment retains enough of $Y$ to recover the event $p(Y)>q(Y)$. Use the same effect assignments for both preparations. Suppose O1 and O2 held for every effect in some finite dimension. The [operational theorem](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L211-L229) would give densities $\rho_p,\rho_q$. Their difference $H$ is nonzero and traceless, with positive and negative eigenvectors $a,b$ of unit norm.

The threshold event maximizes the difference in probabilities over all randomized readers of $Y$. By O2 every effect occurs, so in every complete experiment the threshold effect $T$ maximizes $\operatorname{tr}(HT)$ over $0\le T\le I$. In an eigenbasis of $H$ this requires $Ta=a$ and $Tb=0$, by positivity of $T$ and $I-T$. Each individual outcome is under $T$ or $I-T$. Its matrix element between $a$ and $b$ is zero. The same holds for every event. Yet O2 requires the projection onto $(a+b)/\sqrt2$, whose cross term is $1/2$. This is impossible.

Even if some instruments discard $Y$, there is a second obstruction when the family of preparations separates all proposed effects and every subset of $Y$ remains available on some instrument. Probability vectors of any randomized reader lie in the convex hull of the finitely many subset vectors. With O1 and O2 the image of the full effect interval is convex and contains those vectors, hence equals that polytope. An injective trace representation would preserve the infinitely many extreme rank-one projections in dimension at least two. One dimension cannot distinguish the preparations. If both retention and separation are dropped, assigning unobservable matrix entries can evade this second test.

These arguments concern experiments whose outcomes are all obtained from the same finite record. They allow classical written outcomes throughout. A setting that changes the physical comparison **before** commitment could evade the hypothesis. That setting must act on the same preparation without reading its label. Then test disjoint implementation of every summable effect pair and the [separate sharp-update premises](../../../extra/machine_checked_finite_event_algebras.tex#L488-L516). The [consensus rereading proof](../../../paper/reality_as_consensus_protocol.tex#L1328-L1374) takes its trace and update assumptions as inputs.
