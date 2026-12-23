# A missing measurement in every finite-dimensional representation

[Rays](README.md) · 2a · [Transition proof](A3.md) · [OPH-02](../../candidate_laws/REQUIREMENTS.md)

**The blind one-input `live` protocol cannot supply the full complex effect domain.** In any common finite-dimensional Born representation of its ideal probabilities, some effect misses the probabilities attainable by native events by at least **0.00815594** on one of four preparations. The event may be chosen to approximate the effect as well as possible, including by external randomization. The conclusion uses neither a qubit dimension assumption nor a choice of Bloch representation.

## Which hypothesis this tests

[Weights from records alone, O1 and O2](../../../extra/machine_checked_finite_event_algebras.tex#L338-L357) requires equal weights for events represented by the same effect (O1) and disjoint implementations of every pair of effects whose sum is an effect (O2). In Lean, [`OperationalEffectQuotient.realizes`](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L119-L151) applies O2 to an effect paired with zero. [`operational_record_probabilities_unique_born`](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L203-L231) then gives a density matrix for the record probabilities under both hypotheses.

Apply this implication separately to each of four preparations, requiring the **same** setting and event representation throughout. This common apparatus is an additional identification across the four applications. The conclusion below excludes O2 on this interface once the probabilities have a common Born representation. In particular O1 and O2 cannot both hold there. O1 alone does not identify preparations from their weights.

## Four operational inputs

Use [the two contacts](law.py) at 18 and 74. The first nonempty write carries the successor pulse. Reveal the later opening entry only to label preparations. Keep the complete successor word. Assume independent isotropic proposals, fresh replacement, one carried input, the twelve native successor directions, and no opening label, bid or seed available to the detector. Allow random choices independent of the input and later processing based only on the admitted successor readings. The [transition integral](A3.md) gives the ideal conditional probabilities. The bound below concerns that exact law, independently of finite sampling error.

Write $a=1/\sqrt5$. For opening $i=0,1$ and sign $s=\pm1$ let $p_{is}(G)$ be the probability of a native event $G$. Put
$$
c_i(G)=p_{i+}(G)-p_{i-}(G),\qquad
m_i(G)=\tfrac12(p_{i+}(G)+p_{i-}(G)).
$$
For the positive pulse at direction $q$, $c_i=n_i\cdot n_q$ with unit port directions $n_j$ and $m_i=1/2$. The two possible complete words are fixed by the pulse sign at fixed $q$. Once the successor answers, fresh replacement makes every further admitted reading independent of the opening conditional on that answer and question. Thus any event at fixed first question is a stochastic postprocessing of its two answers. Randomization mixes these responses.

This gives three facts.

1. Every native event satisfies $m_0=m_1$.
2. For $b=1+a$, every native event satisfies $c_0+c_1\le b$. Indeed $(n_0+n_1)\cdot n_q$ has absolute value at most $1+a$ on the twelve directions. In the executable axes $n_0+n_1$ points along the second coordinate and its largest projection occurs at 0 and 1. Postprocessing multiplies the contrast by a number in $[-1,1]$.
3. The positive events $P,F$ at ports 0 and 10 have contrasts $(1,a)$ and $(a,-a)$. Hence $P$ attains $b$, with probabilities one and zero on the two signs at 0. The observed combination in the ideal law is
$$
W=c_0(P)+c_0(F)+c_1(P)-c_1(F)=1+3a=2+\alpha,\qquad \alpha>0.
$$

## Probability gap

Suppose densities $\rho_{is}$ and common effects represent all native events. For any effect $G$ extend $p_{is}(G)=\operatorname{tr}(\rho_{is}G)$, whether or not $G$ is implemented. Define the worst best simultaneous error
$$
\eta=\sup_{0\le G\le I}\ \inf_{N\ {\rm native}}\ \max_{i,s}
 |p_{is}(G)-p_{is}(N)|.
$$
By facts 1 and 2, every effect obeys $|m_0(G)-m_1(G)|\le2\eta$ and $c_0(G)+c_1(G)\le b+4\eta$. No equality of the two mixed density matrices is assumed. O2 would give $\eta=0$.

**Projective comparison.** It suffices to take $P$ projective. For its original effect $E$ embed all densities and other effects as upper-left blocks on the doubled space and use
$$
P=\begin{pmatrix}
E&\sqrt{E(I-E)}\\
\sqrt{E(I-E)}&I-E
\end{pmatrix}.
$$
This squares to itself. Every enlarged effect compresses to an original effect and every original effect embeds. Thus the set of attainable four-probability vectors of mathematical effects, and hence $\eta$, is unchanged. This dilation is used only for the estimate.

Write $Q=I-P$, $D_i=\rho_{i+}-\rho_{i-}$ and $H=D_0+D_1$. Perfect response at port 0 forces $\rho_{0+}$ into the range of $P$ and $\rho_{0-}$ into its kernel by positivity. In particular $[P,D_0]=0$.

**A joint table for comparison.** The four positive operators $PFP,P(I-F)P,QFQ,Q(I-F)Q$ sum to $I$. Their marginals are $P$ and $\bar F=PFP+QFQ$. Let $G=PFP+Q(I-F)Q$ be the event of matching signs. Under each equally mixed preparation $i$, form this mathematical joint table with the opening sign $S$ and outcome signs $X,Y$. The pointwise bounds $S(X+Y)\le2\mathbf1_{X=Y}$ and $S(X-Y)\le2\mathbf1_{X\ne Y}$ yield
$$
\bar W=c_0(P)+c_0(\bar F)+c_1(P)-c_1(\bar F)
\le 2+2(m_0(G)-m_1(G))\le 2+4\eta .
$$
This table need not be a native measurement. Dephasing leaves $c_0(F)$ unchanged. Denote the trace norm by $\|\cdot\|_1$. Since $D_1-PD_1P-QD_1Q=(P-Q)[P,D_1]$ is traceless and $P-Q$ is unitary,
$$
|W-\bar W|\le \|F-I/2\|_{\rm op}\,\|[P,D_1]\|_1
\le\tfrac12\|[P,H]\|_1 .
$$

**Loss at the optimum.** Decompose $H=H_+-H_-$ into positive and negative parts. The largest possible $\operatorname{tr}(HG)$ over effects is $\operatorname{tr}H_+$, attained by the positive spectral projection. Put
$$
\epsilon=\operatorname{tr}H_+-\operatorname{tr}(HP)
=\operatorname{tr}(QH_+)+\operatorname{tr}(PH_-).
$$
Thus $0\le\epsilon\le4\eta$. Since $H$ is traceless, $\|H\|_1=2(b+\epsilon)$. The off-diagonal blocks of $[P,H]$ have equal singular values. Factoring each $H_\pm$ through its square root and using the Hilbert–Schmidt product bound followed by scalar Cauchy–Schwarz gives
$$
\begin{aligned}
\tfrac12\|[P,H]\|_1
&=\|PHQ\|_1\\
&\le\sqrt{\operatorname{tr}(PH_+)\operatorname{tr}(QH_+)}
+\sqrt{\operatorname{tr}(PH_-)\operatorname{tr}(QH_-)}\\
&\le\sqrt{\epsilon(\|H\|_1-\epsilon)}
=\sqrt{\epsilon(2b+\epsilon)}.
\end{aligned}
$$

Combining the estimates,
$$
\alpha\le4\eta+\sqrt{4\eta(2b+4\eta)}
\quad\Longrightarrow\quad
\boxed{\displaystyle\eta\ge\frac{\alpha^2}{8(b+\alpha)}
=\frac{(3/\sqrt5-1)^2}{32/\sqrt5}\simeq0.008155948.}
$$
For $4\eta<\alpha$ subtract $4\eta$ before squaring. For $4\eta\ge\alpha$ the lower bound holds directly. Only two nonnative effects entered the estimate, the agreement effect and the positive spectral projection. At least one must have a simultaneous error at least this large. The argument provides a lower bound, with no claim that a representation attains it.

The result is an analytic test of the stated hypotheses. It does not assert that the finite panel measured all possible events. More physical query directions, access to the first record or a persistent pattern, multiple independent copies, or an intervention that can reveal information beyond the first successor sign would require a new analysis of facts 1 and 2. A representation chosen separately for each opening would also fall outside this common-apparatus result.
