# Which trials can a relay select?

**[PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · 2a · Conditional theorem and experimental design.** Alice and Charlie give each attempt an identifier before Bob can select it. They keep every local reading, including missing clicks. Bob reports a relay outcome or a failure on that same attempt. A relay seeing both sources can make them appear correlated on successful trials. In the asymmetric example below an independent-source classical model reproduces the whole table up to a relay success probability of **39/41**, inclusive. Above that value no such model fits. The problem asks for a physical experiment closing three loopholes together. That experiment remains open. The apparatus and measurement rules here are supplied. No measurement on the reference repair law enters the calculation.

[How often must a relay succeed when it joins many sources?](STAR.md) extends the exact test to any number of sources and to full correlations with biased signs.

[Huai-Ming Yu's challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/17818) gives a classical model for ideal swapping on half the attempts. [Branciard et al.](https://arxiv.org/abs/1112.4502), sections II and III, give the deterministic strategies, independence condition and two-correlation tests used here. [Boreiri, Brunner and Sekatski](https://arxiv.org/abs/2501.14027) give conditions under which discarding failures preserves independence. Here the relay may select arbitrarily on both inputs. We count failures and give a necessary and sufficient test on a family of complete outcome tables. The [fixed measurement comparison](../relay/README.md) asks a different question about entanglement of the relay measurement.

## The three records

On each attempt Alice and Charlie independently choose bits $x,z$ independent of both sources. They record signs $a,c$, with a predetermined local rule for every missing click. Bob has no setting and records a finite label $b$ including failures. Match books by the assigned identifiers without selecting by arrival time. In a bilocal model the Alice–Bob source is independent of the Bob–Charlie source. Each station uses only its own inputs and private randomness. A signal from Bob controlling whether the wings act, or a common random program, would require a separate analysis.

Let $H_b(x,z)=\sum_{a,c}ac\,P(a,b,c\mid x,z)$. This includes the chance of the label. Take four signed averages

$$
 h_b(t,u)=\tfrac14\sum_{x,z}(-1)^{tx+uz}H_b(x,z),
 \qquad L_{tu}=\sum_b |h_b(t,u)|,\qquad t,u\in\{0,1\}.
$$

**Product bound.** Every bilocal table admits probability vectors $p,q$ on the two types per source such that $L_{tu}\le p_t q_u$ in all four cells. This holds even for biased signs.

**Exact converse.** Suppose the probability $m_b$ of each label is independent of the settings and both signs have zero mean conditional on each positive-probability label and setting pair. Thus

$$
 P(a,b,c\mid x,z)=\tfrac14[m_b+ac H_b(x,z)] .
$$

Such a probability table is bilocal exactly when it satisfies the product bound and both conditions

$$
 \sum_b h_b(t,u)=0\quad\text{for every }t,u,
 \qquad \sum_{t,u}|h_b(t,u)|\le m_b\quad\text{for every }b .
$$

**Proof.** Absorb each wing's private randomness into its own source. Every deterministic pair of Alice's answers has the form $a=r(-1)^{tx}$ with a sign $r$ and type bit $t$. Write Charlie's answers as $c=s(-1)^{uz}$. The two sign and bit pairs are independent. The four signed averages isolate the signed masses $\mathbb E[rs\,1_{\{t,u,b\}}]$ of their types and Bob's result. Taking absolute values gives the product bound with the two type frequencies, and the bound for each label. Unconditionally the two wing means multiply to zero in the unbiased case. This gives the first equality.

Conversely, begin with $w_{btu}=|h_b(t,u)|$. Fill the missing mass to give each label its prescribed $m_b$ and each type pair its prescribed $p_t q_u$. The two lists of deficits are nonnegative with the same sum. Add their outer product divided by this sum, or add nothing when the sum is zero. Call the result $w'$. Draw independent types with these probability vectors and independent fair signs $r,s$. On supported pairs Bob uses

$$
 P(b\mid r,t,s,u)=\frac{w'_{btu}+rs h_b(t,u)}{p_t q_u}.
$$

All probabilities are nonnegative and sum to one. Averaging over the signs gives mass $m_b$, zero individual means and exactly the four desired signed averages. Inverting the averages recovers every probability.

**Finite check.** Fix $p_0=y$ and $p_1=1-y$. The least total mass needed on Charlie's side is

$$
 F(y)=\sum_u\max\left(\frac{L_{0u}}{y},\frac{L_{1u}}{1-y}\right).
$$

A zero numerator costs zero. Positive mass over zero is impossible. Some $F(y)\le1$ is equivalent to the product bound, since any unused mass can be added to $q$. Check the endpoints and the crossings $y=L_{0u}/(L_{0u}+L_{1u})$ for nonzero columns. Between crossings $F=A/y+B/(1-y)$. For $A,B>0$ its minimum over the open unit interval is $(\sqrt A+\sqrt B)^2$ at $y=\sqrt A/(\sqrt A+\sqrt B)$. Use it if the point lies in that segment. Monotone or constant pieces need only the endpoints.

## Two success thresholds

Take a successful table satisfying the two conditions of the converse, multiply all successful probabilities by $\eta$, and give the failure label independent fair wing signs with total probability $1-\eta$. This describes the table to be tested. The competing model may generate that label using both source variables. Every $L$ entry scales by $\eta$. The exact success limit follows from $\eta\min_y F(y)\le1$ with $F$ computed on successes.

For the ideal swapping table in [Branciard et al., Eq. 30](https://arxiv.org/abs/1112.4502), the diagonal entries of $L$ are $1/2$ and both others vanish. The minimum is 2 at $y=1/2$. Branciard et al. already give a [50 percent threshold with random replacement of failures](https://arxiv.org/pdf/1112.4502#page=12). Retaining the separate failure symbol leaves the threshold unchanged in this family.

**An asymmetric quantum preparation.** The first source sends Alice and Bob the same fair sign $r$ and independent bit $t$ with $P(t=0)=12/13$. The second sends Bob and Charlie $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$, independently. Alice reports $r(-1)^{tx}$. With $X,Z$ the Pauli matrices, Charlie measures $C_z=(4Z+(-1)^z3X)/5$. Bob measures $C_0$ when $t=0$ and $X$ otherwise, and reports $(t,d)$ where $d$ is his measured sign times $r$. Bob independently replaces his report by a failure with probability $1-\eta$. The wings record signs on every attempt.

The two-qubit correlations for real axes are their dot products. On success they give $16/25+(-1)^z9/25$ and $(-1)^z3/5$ for Bob's two choices before the sign factors. Given $b=(t,d)$ the wing product mean is this value times $d(-1)^{tx}$. Each wing alone is unbiased even given $b$, since the qubit outcomes and the masking sign are individually fair and the sign is independent of the qubits. The successful table satisfies both conditions and has

$$
 L=\frac1{325}\begin{pmatrix}192&108\\0&15\end{pmatrix}.
$$

Both $\sqrt{L_{00}}+\sqrt{L_{11}}$ and $\sqrt{L_{01}}+\sqrt{L_{10}}$ are less than one. Thus even with separate optimal sign assignments to Bob's labels, neither opposing pair in the two-correlation test detects this example. For $y\le36/41$ the cost is $300/(325y)$. Beyond that crossing the cost is $[192/y+15/(1-y)]/325$ and increases. Hence the minimum is $41/39$. At success $39/41$ take $p_0=36/41$ and $q_0=16/25$ in the construction. This matches the entire table. The first source is classical. To realize it with an entangled emission, send $\sum_{t,r}\sqrt{p_t/2}\,|t,r\rangle|t,r\rangle$ with $p_0=12/13$ and measure that basis at both ends. The table is unchanged. This [quantum wiring](https://arxiv.org/abs/2105.12341) certifies no entangled relay measurement. If the sources could share a common random variable, they could draw $b$ first, then choose $(t,u)$ with probabilities $|h_b(t,u)|/m_b$, giving the signs a fair common flip and product equal to the sign of that coefficient. Fill any residual mass by independent fair signs. This realizes the full conditional table. The exclusion depends on source independence.

## A test on finite records

For this example use uniform independent settings. On every attempt with a successful label $(T,d)$ score $ac d(-1)^{tx+uz}1_{\{T=t\}}$ for each cell $00,01,11$. Score zero on relay failures. The expectation for each cell is at most $L_{tu}$ by the triangle inequality, including for biased signs. For a fixed sample of 500,000 independent identically distributed attempts, subtract $1/200$ from each empirical mean and clip below at zero. Set the fourth lower bound to zero. Hoeffding's inequality for scores in $[-1,1]$ and a union bound give simultaneous coverage at least $1-3\exp(-6.25)>0.994$. If this lower matrix fails the product bound, the bilocal model fails at that error level.

At $\eta=39/40$ the predicted means are $(0.576,0.324,0.045)$. Empirical means at least these large give lower bounds $(0.571,0.319,0.040)$. They require $y\ge0.890$ from the first row. There $0.571/y+0.040/(1-y)$ is increasing and exceeds one. This is a rejection rule. For a power guarantee instead fix 2,000,000 independent trials and subtract $1/400$. The same bound holds under the null. Under the specified apparatus at $39/40$ success, with probability at least $1-3\exp(-6.25)$ all empirical scores are within $1/400$ of their predicted means on the lower side. The resulting lower matrix then dominates the rejected one above. A run with memory or shared drift needs its own statistical treatment. To answer the experimental problem the laboratories must also document source and setting independence, spacelike separation on calibrated local clocks, detection and the full trial register.

Run `python3 -IBS bilocal.py` in this directory. The [exact check](bilocal.py) reconstructs the classical tables at both thresholds, tests an incompatible table above each and checks the finite comparison with rational arithmetic.

## When the conditional signs are biased

There is also a finite decision procedure for arbitrary **rational** tables with this setting and outcome menu. It can be expensive. Its starting point is the deterministic-strategy decomposition of [Branciard et al.](https://arxiv.org/abs/1112.4502). First check probability normalization, nonnegativity and independence of each wing's marginal from the other setting. Recover the two numbers $A_t$ by the binary Fourier transform of Alice's two means, and $C_u$ from Charlie's means. These are the signed masses of their two types. For fixed $p=(y,1-y)$ and $q=(z',1-z')$, the only possible source masses are

$$
\alpha_{rt}=(p_t+rA_t)/2,\qquad
\gamma_{su}=(q_u+sC_u)/2.
$$

Require all of them nonnegative. Introduce nonnegative masses $W_{rtsub}$ for the two instructions and Bob's label. Require their sum over $b$ to equal $\alpha_{rt}\gamma_{su}$ for every pair of instructions. For each measured entry sum $W$ over instructions giving the two observed wing signs at the indicated settings and require that sum to equal the entry. These conditions are necessary. They suffice by drawing the two instructions independently and dividing $W$ by their joint mass on its support to obtain Bob's conditional probabilities.

Only two real variables occur nonlinearly. Replace equalities by opposite inequalities. Eliminate the $W$ variables one by one by pairing every lower bound with every upper bound, keeping constraints free of the eliminated variable. The coefficients of $W$ are constants. Thus each remaining inequality has form $f(y)+g(y)z'\ge0$ with affine rational $f,g$. Include both unit intervals. Partition the allowed $y$ interval at the zeros of all nonzero $f,g$ and all nonzero $f_i g_j-f_j g_i$. The latter polynomials have degree at most two. On an open piece, the order and type of all bounds on $z'$ are fixed. A single interior test suffices. Check each endpoint separately, treating zero coefficients directly. This gives an exact finite feasibility test, including degeneracies. Sampling error still needs a statistical design such as the one above.

## A possible clock comparison

For the proposed experiment let three laboratories reconstruct positions $-L,0,L$ in one inertial chart. Schedule independent emissions at the two midpoints at coordinate time zero, wing choices at $L/(4c)$, arrivals near $L/(2c)$ and all outcomes by $3L/(4c)$. Choices and emissions then have a minimum spacelike margin of $L/4$ in distance units. Setting and measurement windows at distinct stations have margin at least $L/2$ if all lie between the choice and completion dates. Each laboratory would have to verify these inequalities from its own time and distance records after subtracting calibration, device and timing errors. The trial identifier is for matching alone. Shared variation of response probabilities with that identifier could imitate dependent sources. Spacelike margins alone cannot certify independent choices or independent preparation.
